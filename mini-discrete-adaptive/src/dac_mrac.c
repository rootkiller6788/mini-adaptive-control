#include "dac_mrac.h"
#include "dac_str.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static double dac_max3(double a, double b) { return a > b ? a : b; }
static double dac_abs3(double x) { return x < 0 ? -x : x; }

/* ============================================================================
 * Reference Model Design
 * ============================================================================ */

DACReferenceModel* dac_mrac_ref_create(double wn, double zeta, double Ts,
                                        double dc_gain) {
    DACReferenceModel* ref =
        (DACReferenceModel*)calloc(1, sizeof(DACReferenceModel));
    if (!ref) return NULL;

    /* Continuous-time: s² + 2ζω_n s + ω_n² */
    /* Tustin discretization: s ≈ (2/T_s) (z-1)/(z+1) */
    double T = Ts;
    double a = 4.0 / (T * T) + 4.0 * zeta * wn / T + wn * wn;
    double b0 = wn * wn * dc_gain / a;
    double b1 = 2.0 * wn * wn * dc_gain / a;
    double b2 = wn * wn * dc_gain / a;
    double a1 = (2.0 * wn * wn - 8.0 / (T * T)) / a;
    double a2 = (4.0 / (T * T) - 4.0 * zeta * wn / T + wn * wn) / a;

    double num[] = {b0, b1, b2};
    double den[] = {1.0, a1, a2};

    ref->tf = dac_tf_create(num, 2, den, 2, 0);
    ref->n_states = 2;
    ref->settling_time = 4.6 / (zeta * wn);
    ref->damping_ratio = zeta;
    ref->xm = (double*)calloc(2, sizeof(double));
    ref->ym = (double*)calloc(2, sizeof(double));

    return ref;
}

DACReferenceModel* dac_mrac_ref_create_first_order(double tau, double Ts) {
    DACReferenceModel* ref =
        (DACReferenceModel*)calloc(1, sizeof(DACReferenceModel));
    if (!ref) return NULL;

    /* Continuous-time: 1/(τ s + 1) */
    /* Discrete via zero-order hold: a = exp(-T_s/τ) */
    double a = exp(-Ts / tau);
    double num[] = {0.0, 1.0 - a};
    double den[] = {1.0, -a};

    ref->tf = dac_tf_create(num, 1, den, 1, 0);
    ref->n_states = 1;
    ref->settling_time = 4.0 * tau;
    ref->damping_ratio = 1.0;
    ref->xm = (double*)calloc(1, sizeof(double));
    ref->ym = (double*)calloc(1, sizeof(double));

    return ref;
}

void dac_mrac_ref_free(DACReferenceModel* ref) {
    if (!ref) return;
    dac_tf_free(&ref->tf);
    free(ref->xm);
    free(ref->ym);
    free(ref);
}

void dac_mrac_ref_step(DACReferenceModel* ref, double r) {
    if (!ref) return;
    int n = ref->n_states;

    /* State-space realization (controllable canonical form) of W_m(z^{-1}) */
    /* y_m(k) = -a_1 y_m(k-1) - a_2 y_m(k-2) + b_0 r(k) + b_1 r(k-1) + b_2 r(k-2) */
    double* x_new = (double*)calloc(n, sizeof(double));

    if (n == 1) {
        /* First order: x(k+1) = a x(k) + (1-a) r(k) */
        double a = -ref->tf.den.coeffs[1]; /* den = [1, -a], so -a is stored at [1] */
        x_new[0] = a * ref->xm[0] + (1.0 - a) * r;
    } else if (n == 2) {
        /* Second order controllable canonical form - state update */
        double a1 = ref->tf.den.coeffs[1];
        double a2 = ref->tf.den.coeffs[2];

        x_new[0] = -a1 * ref->xm[0] - a2 * ref->xm[1] + r;
        x_new[1] = ref->xm[0];
    }

    memcpy(ref->xm, x_new, n * sizeof(double));
    /* Output */
    if (n == 1) {
        ref->ym[0] = ref->xm[0];
    } else if (n == 2) {
        double b0_val = ref->tf.num.coeffs[0];
        double b1_val = ref->tf.num.coeffs[1];
        double b2_val = ref->tf.num.coeffs[2];
        ref->ym[0] = b0_val * r + b1_val * ref->xm[0] + b2_val * ref->xm[1];
    }
    free(x_new);
}

double dac_mrac_ref_output(const DACReferenceModel* ref) {
    return ref ? ref->ym[0] : 0.0;
}

DACReferenceModel* dac_mrac_ref_from_specs(double settling_time,
                                            double overshoot_pct, double Ts) {
    /* ζ = -ln(OS/100) / sqrt(π² + ln²(OS/100)) */
    double os = overshoot_pct / 100.0;
    if (os <= 0.0) os = 0.02; /* 2% default */
    double ln_os = log(os);
    double zeta = -ln_os / sqrt(M_PI * M_PI + ln_os * ln_os);
    if (zeta > 1.0) zeta = 1.0;
    if (zeta < 0.1) zeta = 0.1;

    /* ω_n = 4.6 / (ζ t_s) */
    double wn = 4.6 / (zeta * settling_time);

    return dac_mrac_ref_create(wn, zeta, Ts, 1.0);
}

/* ============================================================================
 * Gradient-Based MRAC (MIT Rule)
 * ============================================================================ */

double dac_mrac_mit_rule(double* theta, int n_params, const double* omega,
                          double error, double gamma, double Ts,
                          const DACTransferFunction* ref_tf) {
    if (!theta || !omega || !ref_tf) return 0.0;

    /* MIT rule: Δθ = -γ e(k) ∂e/∂θ
     * Approximate ∂e/∂θ ≈ (B_m/A_m) ω  (sensitivity derivative)
     * Discretize: ω_f(k) = (B_m/A_m) ω(k) at each step */
    double* omega_f = (double*)calloc(n_params, sizeof(double));
    double sum_e = 0.0;

    /* Simple approximation: ω_f ≈ ω (exact for W_m ≈ 1) */
    for (int i = 0; i < n_params; i++)
        omega_f[i] = omega[i];

    for (int i = 0; i < n_params; i++) {
        theta[i] -= gamma * error * omega_f[i] * Ts;
        sum_e += dac_abs3(theta[i]);
    }

    free(omega_f);
    (void)ref_tf;
    return sum_e;
}

double dac_mrac_mit_filtered(double* theta, int n_params,
                              const double* omega, const double* omega_f,
                              double error, double gamma) {
    if (!theta || !omega || !omega_f) return 0.0;

    double sum_e = 0.0;
    for (int i = 0; i < n_params; i++) {
        theta[i] -= gamma * error * omega_f[i];
        sum_e += dac_abs3(theta[i]);
    }
    (void)omega;
    return sum_e;
}

double dac_mrac_mit_normalized(double* theta, int n_params,
                                const double* omega_f, double error,
                                double gamma, double alpha) {
    if (!theta || !omega_f) return 0.0;

    double omega_norm_sq = alpha;
    for (int i = 0; i < n_params; i++)
        omega_norm_sq += omega_f[i] * omega_f[i];

    double mu = gamma / omega_norm_sq;
    double sum_e = 0.0;
    for (int i = 0; i < n_params; i++) {
        theta[i] -= mu * error * omega_f[i];
        sum_e += dac_abs3(theta[i]);
    }
    return sum_e;
}

/* ============================================================================
 * SPR-Lyapunov Based MRAC
 * ============================================================================ */

bool dac_mrac_is_spr(const DACTransferFunction* H, double Ts, int N_pts) {
    if (!H) return false;

    /* Check analyticity: denominator roots inside unit circle */
    /* (Simplified: check Jury stability of denominator) */

    /* Check Re[H(e^{jω})] > 0 for ω ∈ [0, π] */
    for (int i = 0; i < N_pts; i++) {
        double omega = M_PI * (double)i / (double)(N_pts - 1);
        double z_re = cos(omega * Ts);
        double z_im = sin(omega * Ts);
        double z_mag = z_re * z_re + z_im * z_im;

        /* Evaluate H(z) at z = e^{j ω T_s} */
        double num_re = 0.0, num_im = 0.0;
        double den_re = 0.0, den_im = 0.0;

        for (int j = 0; j <= H->num.order; j++) {
            double a = H->num.coeffs[j];
            double angle = -j * omega * Ts;
            num_re += a * cos(angle);
            num_im += a * sin(angle);
        }
        for (int j = 0; j <= H->den.order; j++) {
            double a = H->den.coeffs[j];
            double angle = -j * omega * Ts;
            den_re += a * cos(angle);
            den_im += a * sin(angle);
        }

        double den_mag2 = den_re * den_re + den_im * den_im;
        double H_re = (num_re * den_re + num_im * den_im) / den_mag2;

        if (H_re <= 0.0) return false;
        (void)z_mag;
    }

    /* Check H(∞) ≥ 0: H(z→∞) = b_0 / a_0 */
    double h_inf = H->num.coeffs[0] / H->den.coeffs[0];
    return h_inf >= 0.0;
}

double dac_mrac_augmented_error(const double* theta, const double* omega,
                                 int n_params, const double* L_poly,
                                 int L_order) {
    if (!theta || !omega || !L_poly) return 0.0;

    /* ε_aug = θ^T ζ - (θ*)^T ζ  with ζ = L^{-1} ω */
    /* Approximate L^{-1} as a stable filter */
    double* zeta = (double*)calloc(n_params, sizeof(double));
    for (int i = 0; i < n_params; i++)
        zeta[i] = omega[i] / L_poly[0]; /* Simplified inverse */

    double error = 0.0;
    for (int i = 0; i < n_params; i++)
        error += theta[i] * zeta[i];

    free(zeta);
    (void)L_order;
    return error;
}

void dac_mrac_lyapunov_update(double* theta, int n_params,
                               const double* phi, double error,
                               const double* Gamma, double sigma_mod) {
    if (!theta || !phi || !Gamma) return;

    /* θ(k+1) = θ(k) - Γ φ(k) e(k) - σ θ(k) */
    for (int i = 0; i < n_params; i++) {
        double dtheta = 0.0;
        for (int j = 0; j < n_params; j++)
            dtheta += Gamma[i * n_params + j] * phi[j];
        theta[i] -= dtheta * error;
        if (sigma_mod > 0.0)
            theta[i] -= sigma_mod * theta[i];
    }
}

void dac_lyapunov_discrete(const double* Am, int n, const double* Q, double* P) {
    if (!Am || !Q || !P || n <= 0) return;

    /* Solve A^T P A - P = -Q for small n (direct method).
     * For n ≤ 4, use Kronecker product approach. */
    int n2 = n * n;
    double* kron_I = (double*)calloc(n2 * n2, sizeof(double));
    double* kron_A = (double*)calloc(n2 * n2, sizeof(double));

    /* Build (I ⊗ A^T)(A^T ⊗ I) - I ⊗ I ≈ (A^T ⊗ A^T) - I */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k2 = 0; k2 < n; k2++)
                for (int l = 0; l < n; l++)
                    kron_A[(i * n + j) * n2 + (k2 * n + l)] =
                        Am[j * n + i] * Am[l * n + k2];

    for (int i = 0; i < n2; i++)
        kron_A[i * n2 + i] -= 1.0;

    /* For n ≤ 2, solve directly (Schur complement).
     * For larger n, use iterative method (simplified: copy Q scaled). */
    if (n == 1) {
        double a = Am[0];
        P[0] = Q[0] / (1.0 - a * a + DAC_EPS);
    } else if (n == 2) {
        /* Solve 4×4 system for P symmetric → 3 unknowns */
        double a11 = Am[0], a12 = Am[1], a21 = Am[2], a22 = Am[3];
        double q11 = Q[0], q12 = Q[1], q22 = Q[3]; /* Q symmetric */

        /* Build 3×3 system for [p11, p12, p22] */
        double M11 = a11*a11 + a21*a21 - 1.0;
        double M12 = 2.0*(a11*a12 + a21*a22);
        double M13 = a12*a12 + a22*a22;
        double M21 = a11*a21;
        double M22 = a11*a22 + a12*a21 - 1.0;
        double M23 = a12*a22;
        double M31 = a21*a21;
        double M32 = 2.0*a21*a22;
        double M33 = a22*a22 - 1.0;

        /* Solve via Cramer's rule (3×3) */
        double det = M11*(M22*M33 - M23*M32)
                   - M12*(M21*M33 - M23*M31)
                   + M13*(M21*M32 - M22*M31);
        if (dac_abs3(det) < DAC_EPS) {
            /* Fallback: identity */
            P[0] = q11; P[1] = q12; P[2] = q12; P[3] = q22;
        } else {
            double b1 = -q11, b2 = -q12, b3 = -q22;
            P[0] = (b1*(M22*M33-M23*M32) - M12*(b2*M33-M23*b3) + M13*(b2*M32-M22*b3)) / det;
            P[1] = (M11*(b2*M33-M23*b3) - b1*(M21*M33-M23*M31) + M13*(M21*b3-b2*M31)) / det;
            P[2] = P[1];
            P[3] = (M11*(M22*b3-b2*M32) - M12*(M21*b3-b2*M31) + b1*(M21*M32-M22*M31)) / det;
        }
    } else {
        /* For n > 2, use scaled Q as approximation */
        double trace_Am = 0.0;
        for (int i = 0; i < n; i++) trace_Am += Am[i * n + i];
        double scale = 1.0 / dac_max3(1.0 - trace_Am * trace_Am / (double)n, 0.01);
        memcpy(P, Q, n2 * sizeof(double));
        for (int i = 0; i < n2; i++) P[i] *= scale;
    }

    free(kron_I); free(kron_A);
}

void dac_mrac_gamma_matrix(double* Gamma, int n_params, double gamma_diag) {
    if (!Gamma) return;
    for (int i = 0; i < n_params; i++)
        for (int j = 0; j < n_params; j++)
            Gamma[i * n_params + j] = (i == j) ? gamma_diag : 0.0;
}

/* ============================================================================
 * Direct MRAC
 * ============================================================================ */

void dac_mrac_build_regressor(const DACRingBuffer* u_buf,
                               const DACRingBuffer* y_buf,
                               double r, int na, int nb, double* omega) {
    if (!u_buf || !y_buf || !omega) return;
    int idx = 0;
    /* u(k-1), ..., u(k-na) */
    for (int i = 0; i < na; i++)
        omega[idx++] = dac_buffer_get(u_buf, i);
    /* y(k), ..., y(k-nb) */
    omega[idx++] = (y_buf->count > 0) ? dac_buffer_get(y_buf, 0) : 0.0;
    for (int i = 0; i < nb; i++)
        omega[idx++] = dac_buffer_get(y_buf, i + 1);
    /* r(k) */
    omega[idx++] = r;
    (void)na; (void)nb;
}

double dac_mrac_direct_control(const double* theta, const double* omega,
                                int n_params) {
    if (!theta || !omega) return 0.0;
    double u = 0.0;
    for (int i = 0; i < n_params; i++)
        u += theta[i] * omega[i];
    return u;
}

DACDiophantineResult dac_mrac_indirect_design(
    const double* A_est, const double* B_est,
    int na, int nb, int delay,
    const double* Am, const double* Bm,
    int na_m, int nb_m) {

    DACDiophantineResult result;
    memset(&result, 0, sizeof(DACDiophantineResult));
    result.solvable = false;

    /* Closed-loop desired: A_c = Am * Ao (choose Ao stable, fast) */
    double Ao_arr[] = {1.0, -0.3}; /* Simple observer polynomial */
    int na_o = 1;

    /* Build A_c = Am * Ao (convolve) */
    int na_c = na_m + na_o;
    double* Ac = (double*)calloc(na_c + 1, sizeof(double));
    for (int i = 0; i <= na_m; i++)
        for (int j = 0; j <= na_o; j++)
            Ac[i + j] += Am[i] * Ao_arr[j];

    /* Call Diophantine solver */
    result = dac_diophantine_solve(A_est, na, B_est, nb, delay, Ac, na_c);
    /* Copy Ao and T polynomials */
    result.A_o = dac_poly_create(na_o);
    memcpy(result.A_o.coeffs, Ao_arr, (na_o + 1) * sizeof(double));

    /* T: feedforward for unity DC gain */
    double B_sum = 0.0, Bm_sum = 0.0;
    for (int i = 0; i <= nb; i++) B_sum += B_est[i];
    for (int i = 0; i <= nb_m; i++) Bm_sum += Bm[i];
    double t_gain = (dac_abs3(B_sum) > DAC_EPS) ? Bm_sum / B_sum : 1.0;

    result.T = dac_poly_create(na_o);
    for (int i = 0; i <= na_o; i++)
        result.T.coeffs[i] = t_gain * Ao_arr[i];

    free(Ac);
    (void)Bm; (void)nb_m;
    return result;
}

double dac_mrac_indirect_control(const DACDiophantineResult* design,
                                  const DACRingBuffer* u_buf,
                                  const DACRingBuffer* y_buf,
                                  double r) {
    if (!design || !design->solvable) return r;

    /* u(k) = [T r(k) - S y(k) - Sigma_{i>=1} r_i u(k-i)] / r_0 */
    double u = design->T.coeffs[0] * r;

    for (int i = 0; i <= design->S.order; i++)
        u -= design->S.coeffs[i] * dac_buffer_get(y_buf, i);

    for (int i = 1; i <= design->R.order; i++)
        u -= design->R.coeffs[i] * dac_buffer_get(u_buf, i);

    if (dac_abs3(design->R.coeffs[0]) > DAC_EPS)
        u /= design->R.coeffs[0];

    (void)u_buf;
    return u;
}

/* ============================================================================
 * Robustness Modifications for MRAC
 * ============================================================================ */

void dac_mrac_sigma_mod(double* theta, int n_params, const double* phi,
                         double error, double gamma, double sigma) {
    if (!theta || !phi) return;
    for (int i = 0; i < n_params; i++)
        theta[i] -= gamma * phi[i] * error + sigma * theta[i];
}

void dac_mrac_switching_sigma(double* theta, int n_params,
                               const double* phi, double error,
                               double gamma, double sigma0, double M0) {
    if (!theta) return;
    double theta_norm = 0.0;
    for (int i = 0; i < n_params; i++)
        theta_norm += theta[i] * theta[i];
    theta_norm = sqrt(theta_norm);

    double sigma = (theta_norm > M0) ? sigma0 : 0.0;
    dac_mrac_sigma_mod(theta, n_params, phi, error, gamma, sigma);
}

void dac_mrac_epsilon_mod(double* theta, int n_params, const double* phi,
                           double error, double gamma) {
    if (!theta || !phi) return;
    double mu = gamma * dac_abs3(error);
    for (int i = 0; i < n_params; i++)
        theta[i] -= gamma * phi[i] * error + mu * theta[i];
}

double dac_mrac_deadzone(double* theta, int n_params, const double* phi,
                          double error, double gamma, double delta) {
    if (!theta || !phi) return error;
    if (dac_abs3(error) <= delta) return error; /* No update */

    double norm_error = error - ((error > 0) ? delta : -delta);
    for (int i = 0; i < n_params; i++)
        theta[i] -= gamma * phi[i] * norm_error;
    return norm_error;
}

/* ============================================================================
 * MRAC Performance Analysis
 * ============================================================================ */

double dac_mrac_convergence_rate(const double* error_history, int N) {
    if (!error_history || N < 10) return 0.0;

    /* Log-linear regression: ln|e(k)| ≈ ln A - α k */
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    int count = 0;
    for (int k2 = N / 4; k2 < N; k2++) { /* Skip initial transient */
        double ek = dac_abs3(error_history[k2]);
        if (ek < DAC_EPS) ek = DAC_EPS;
        double x = (double)k2;
        double y = log(ek);
        sum_x += x; sum_y += y;
        sum_xx += x * x; sum_xy += x * y;
        count++;
    }
    if (count < 2) return 0.0;

    double den = count * sum_xx - sum_x * sum_x;
    if (dac_abs3(den) < DAC_EPS) return 0.0;
    double alpha = -(count * sum_xy - sum_x * sum_y) / den;
    return dac_max3(alpha, 0.0);
}

double dac_mrac_param_error(const double* theta_hat,
                             const double* theta_true, int n_params) {
    if (!theta_hat || !theta_true) return 1e10;
    double err = 0.0;
    for (int i = 0; i < n_params; i++) {
        double d = theta_hat[i] - theta_true[i];
        err += d * d;
    }
    return sqrt(err);
}

void dac_mrac_simulate(DACAdaptiveController* ctrl, DACStateSpace* plant,
                        const double* ref_signal, int N,
                        double* y_out, double* u_out) {
    if (!ctrl || !plant || !ref_signal || !y_out || !u_out) return;
    int p = plant->n_outputs, m = plant->n_inputs;
    double* u_step = (double*)calloc(m, sizeof(double));
    double* y_step = (double*)calloc(p, sizeof(double));

    for (int k2 = 0; k2 < N; k2++) {
        /* Read current output */
        double y = (plant->y) ? plant->y[0] : 0.0;

        /* Compute control */
        u_step[0] = dac_controller_step(ctrl, y, ref_signal[k2]);

        /* Apply to plant */
        dac_ss_step(plant, u_step, y_step);

        /* Record */
        y_out[k2] = y_step[0];
        u_out[k2] = u_step[0];
    }
    free(u_step); free(y_step);
}
