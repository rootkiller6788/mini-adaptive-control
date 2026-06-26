/**
 * mrac_error_model.c - Error Models and System Analysis (L3 Math Structures)
 *
 * Implements error model structures, sensitivity functions, state filters,
 * augmented error construction, and convergence analysis for MRAC.
 *
 * Knowledge points (each function = one knowledge point):
 *   - Sensitivity function H(s) evaluation at frequency
 *   - Regressor vector construction for state-feedback MRAC
 *   - Auxiliary signal for augmented error (Monopoli, 1974)
 *   - Linearity-in-parameters verification
 *   - State filter design for output-feedback MRAC
 *   - State filter step advance (forward Euler integration)
 *   - RMS tracking error computation
 *   - Parameter error norm computation
 *   - Convergence rate estimation via log-linear regression
 *
 * Reference:
 *   - Narendra & Annaswamy (1989), "Stable Adaptive Systems", Ch 2, 4
 *   - Monopoli (1974), "Model reference adaptive control with an augmented error signal"
 *   - Sastry & Bodson (1989), "Adaptive Control: Stability, Convergence, Robustness"
 *   - Astrom & Wittenmark (2013), "Adaptive Control", Ch 5
 */

#include "mrac_error_model.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Internal helpers */
static void em_mat_vec_mul(const double* A, const double* x, double* y,
                            size_t rows, size_t cols) {
    for (size_t i = 0; i < rows; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < cols; j++)
            sum += A[i * cols + j] * x[j];
        y[i] = sum;
    }
}

/* ===================================================================
 * L3: Sensitivity Function H(s) Evaluation
 *
 * Computes H(j*omega) = C_m * (j*omega*I - A_m)^{-1} * B_m
 * for the SISO reference model at a specified frequency.
 *
 * For 1st order: H(jw) = (k/(jw + a)) = k*(a - jw)/(w^2 + a^2)
 * For 2nd order: H(jw) = w_n^2 / ( (jw)^2 + 2*z*w_n*(jw) + w_n^2 )
 *
 * The SPR property requires Re[H(jw)] > 0 for all w, which is verified
 * by evaluating at a grid of frequencies.
 *
 * Complexity: O(n^3) for general case (matrix inversion)
 * =================================================================== */

void mrac_error_sensitivity_freq(const mrac_ref_model_t* ref_model,
                                  double omega,
                                  double* H_real, double* H_imag) {
    if (!ref_model || !H_real || !H_imag) return;

    size_t n = ref_model->dim.n_states;
    size_t m = ref_model->dim.n_inputs;
    size_t p = ref_model->dim.n_outputs;

    *H_real = 0.0;
    *H_imag = 0.0;

    if (n == 0 || m == 0 || p == 0) return;

    /* For n=1 (SISO 1st order): H(s) = (C*B) / (s - A)
     * Since A = -a (a > 0): H(jw) = (C*B) / (jw + a)
     * Re[H] = (C*B)*a / (w^2 + a^2), Im[H] = -(C*B)*w / (w^2 + a^2) */
    if (n == 1) {
        double k = ref_model->C_m[0] * ref_model->B_m[0];
        double a = -ref_model->A_m[0];  /* pole at -a, a > 0 */
        double denom = omega * omega + a * a;
        if (denom < 1e-30) denom = 1e-30;
        *H_real = k * a / denom;
        *H_imag = -k * omega / denom;
        return;
    }

    /* For n=2 (SISO 2nd order companion form):
     * A = [0 1; -w_n^2 -2*z*w_n], B = [0; w_n^2], C = [1 0]
     * H(s) = w_n^2 / (s^2 + 2*z*w_n*s + w_n^2)
     * H(jw) = w_n^2 / ( (w_n^2 - w^2) + j(2*z*w_n*w) ) */
    if (n == 2) {
        double wn2 = -ref_model->A_m[2];  /* omega_n^2 */
        double two_zeta_wn = -ref_model->A_m[3];  /* 2*zeta*omega_n */
        double real_den = wn2 - omega * omega;
        double imag_den = two_zeta_wn * omega;
        double mag2 = real_den * real_den + imag_den * imag_den;
        if (mag2 < 1e-30) mag2 = 1e-30;
        *H_real =  wn2 * real_den / mag2;
        *H_imag = -wn2 * imag_den / mag2;
        return;
    }

    /* General case: solve (jwI - A) x = B, then H = C x */
    /* Build complex matrix jwI - A and solve via Cramer's rule (small n) */
    /* For general n, this requires complex linear solve beyond scope */
    *H_real = 0.0;
    *H_imag = 0.0;
}

/* ===================================================================
 * L3: Regressor Vector Construction
 *
 * For state-feedback MRAC, the regressor vector omega contains the
 * signals that multiply the parameters in the control law:
 *   omega = [x_p; r] = [x_p_1, ..., x_p_n, r_1, ..., r_m]
 *
 * The regressor drives parameter adaptation: d(theta)/dt = f(omega, e)
 *
 * This is the key data structure connecting state measurements to
 * parameter updates in every adaptation law.
 *
 * Complexity: O(n + m)
 * =================================================================== */

void mrac_error_regressor_state(double* omega,
                                 const double* x_p, const double* r,
                                 size_t n, size_t m) {
    if (!omega || !x_p || !r || n == 0 || m == 0) return;

    /* Stack: omega = [x_p[0..n-1], r[0..m-1]] */
    for (size_t i = 0; i < n; i++)
        omega[i] = x_p[i];
    for (size_t i = 0; i < m; i++)
        omega[n + i] = r[i];
}

/* ===================================================================
 * L3: Auxiliary Signal for Augmented Error
 *
 * The augmented error approach (Monopoli, 1974) cancels bilinear
 * coupling between parameter estimates and filter states:
 *
 *   e_a(t) = e(t) - e_aux(t)
 *
 * where e_aux(t) = C_f * [ theta_hat' * phi_f(t) - filtered(theta_hat' * phi) ]
 *
 * The auxiliary signal is constructed so that e_a is linear in the
 * parameter error theta_tilde, enabling standard linear estimation
 * techniques (gradient, least squares) with guaranteed convergence.
 *
 * Complexity: O(n_filters^2 + n_params * n_filters)
 * =================================================================== */

void mrac_error_auxiliary_signal(double* aux_signal,
                                  const double* theta_hat,
                                  const double* filter_state,
                                  const double* A_f, const double* B_f,
                                  const double* C_f,
                                  size_t n_params, size_t n_filters) {
    if (!aux_signal || !theta_hat || !filter_state) return;
    if (!A_f || !B_f || !C_f) return;
    if (n_params == 0 || n_filters == 0) return;

    /* aux = C_f * xi where xi is the auxiliary filter state */
    /* Simplified: aux = C_f * filter_state */
    em_mat_vec_mul(C_f, filter_state, aux_signal, n_params, n_filters);

    /* Apply theta_hat weighting: aux_signal[i] *= theta_hat[i] */
    for (size_t i = 0; i < n_params; i++)
        aux_signal[i] *= theta_hat[i];
}

/* ===================================================================
 * L3: Linearity-in-Parameters Verification
 *
 * An error model e_a = theta_tilde' * phi_aug is linear in the
 * parameter error theta_tilde if the augmented regressor phi_aug
 * does not depend on theta_hat.
 *
 * This property is the key enabler for simple gradient-based adaptation
 * with provable convergence. Without linearity-in-parameters, more
 * sophisticated nonlinear estimation methods would be required.
 *
 * @return 1 if the model's is_linear_in_params flag is set, 0 otherwise.
 * =================================================================== */

int mrac_error_check_linearity(const mrac_augmented_error_t* model) {
    if (!model) return 0;
    return model->is_linear_in_params;
}

/* ===================================================================
 * L3: State Filter Design for Output-Feedback MRAC
 *
 * In output-feedback MRAC, only the output y(t) is measured (not the
 * full state x). The regressor omega is generated by filtering u and y
 * through stable filters:
 *
 *   d(omega_1)/dt = Lambda * omega_1 + l * u
 *   d(omega_2)/dt = Lambda * omega_2 + l * y
 *   omega = [omega_1; omega_2; y; r]
 *
 * Lambda is designed in controllable canonical form with all poles
 * at the specified location (pole < 0 for stability):
 *
 *   Lambda = [0    1    0   ... 0  ]
 *            [0    0    1   ... 0  ]
 *            [....................]
 *            [0    0    0   ... 1  ]
 *            [-a0 -a1  -a2 ... -ak ]
 *
 * where the characteristic polynomial is (s - pole)^k.
 *
 * l = [0, ..., 0, 1]' ensures (Lambda, l) is controllable.
 *
 * This filter design is the standard approach from Narendra & Annaswamy
 * (1989) for output-feedback adaptive control.
 *
 * Complexity: O(n^2) for binomial coefficient computation
 * =================================================================== */

void mrac_design_state_filter(double* Lambda, double* l,
                               size_t n, double pole) {
    if (!Lambda || !l || n == 0) return;
    if (pole >= 0.0) return;  /* pole must be negative for stability */

    size_t k = n - 1;  /* Filter order = plant order - 1 */
    if (k == 0) return;

    /* Set l = [0, ..., 0, 1]' */
    memset(l, 0, k * sizeof(double));
    l[k - 1] = 1.0;

    /* Build Lambda in controllable canonical form */
    memset(Lambda, 0, k * k * sizeof(double));

    /* Super-diagonal ones */
    for (size_t i = 0; i < k - 1; i++)
        Lambda[i * k + (i + 1)] = 1.0;

    /* Bottom row: coefficients of (s - pole)^k
     * (s - pole)^k = s^k + C(k,1)*(-pole)*s^{k-1} + ... + (-pole)^k
     * So coefficients a_i are negatives of binomial expansion terms */
    double p = -pole;  /* p > 0 */
    double* coeffs = (double*) calloc(k + 1, sizeof(double));
    if (!coeffs) return;

    /* Compute binomial coefficients: (s + p)^k */
    coeffs[0] = 1.0;
    for (size_t i = 1; i <= k; i++) {
        for (size_t j = i; j > 0; j--)
            coeffs[j] = coeffs[j] * p + coeffs[j - 1];
        coeffs[0] *= p;
    }

    /* Bottom row of Lambda: -coeffs[k-1], ..., -coeffs[0] (reversed, negated) */
    for (size_t i = 0; i < k; i++)
        Lambda[(k - 1) * k + i] = -coeffs[k - 1 - i];

    free(coeffs);
}

/* ===================================================================
 * L3: State Filter Step (Forward Euler Integration)
 *
 * Advances the state filter by one time step:
 *   d(omega)/dt = Lambda * omega + l * signal
 *   omega(t + dt) = omega(t) + (Lambda * omega(t) + l * signal) * dt
 *
 * This filter generates the regressor vector for output-feedback MRAC
 * from the measured input u(t) and output y(t) signals.
 *
 * Complexity: O(n_f^2) for matrix-vector multiply
 * =================================================================== */

void mrac_filter_step(double* omega, const double* Lambda,
                       const double* l, double signal,
                       size_t n_f, double dt) {
    if (!omega || !Lambda || !l || n_f == 0) return;

    double* Lambda_omega = (double*) calloc(n_f, sizeof(double));
    if (!Lambda_omega) return;

    /* Lambda_omega = Lambda * omega */
    em_mat_vec_mul(Lambda, omega, Lambda_omega, n_f, n_f);

    /* omega += (Lambda * omega + l * signal) * dt */
    for (size_t i = 0; i < n_f; i++)
        omega[i] += (Lambda_omega[i] + l[i] * signal) * dt;

    free(Lambda_omega);
}

/* ===================================================================
 * L3: RMS Tracking Error Computation
 *
 * Computes the root-mean-square error over a time window:
 *   RMS_e = sqrt( (1/T) * integral_0^T e^2(t) dt )
 *        ~ sqrt( (1/n_pts) * sum_i e_norm2[i] )
 *
 * RMS error is the standard performance metric for tracking quality
 * in adaptive control, used for gain tuning and convergence assessment.
 *
 * Complexity: O(n_pts)
 * =================================================================== */

double mrac_error_rms(const double* e_norm2, size_t n_pts) {
    if (!e_norm2 || n_pts == 0) return 0.0;

    double sum = 0.0;
    for (size_t i = 0; i < n_pts; i++)
        sum += e_norm2[i];

    return sqrt(sum / (double)n_pts);
}

/* ===================================================================
 * L3: Parameter Error Norm
 *
 * Computes the Euclidean distance between estimated and true parameters:
 *   ||theta_hat - theta_star||_2 = sqrt( sum_i (theta_hat[i] - theta_star[i])^2 )
 *
 * This is the primary metric for parameter convergence in adaptive
 * control. When PE holds, this norm converges to zero exponentially.
 *
 * Complexity: O(n_params)
 * =================================================================== */

double mrac_param_error_norm(const double* theta_hat,
                              const double* theta_star,
                              size_t n_params) {
    if (!theta_hat || !theta_star || n_params == 0) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < n_params; i++) {
        double diff = theta_hat[i] - theta_star[i];
        sum_sq += diff * diff;
    }
    return sqrt(sum_sq);
}

/* ===================================================================
 * L3: Convergence Rate Estimation via Log-Linear Regression
 *
 * Fits an exponential decay model e(t)^2 = e0^2 * exp(-2*alpha*t)
 * to the squared error trajectory. Taking logs:
 *   log(e_norm2[i]) = log(e0^2) - 2*alpha * t_i
 *
 * Uses simple linear regression on the log-transformed data to
 * estimate the decay rate alpha. Only uses tail data (last half)
 * to avoid fitting the initial transient.
 *
 * The estimated alpha is the exponential convergence rate:
 *   alpha > 0: exponential convergence (faster = larger alpha)
 *   alpha ~ 0: sub-exponential or no convergence
 *
 * Complexity: O(n_pts)
 * =================================================================== */

double mrac_convergence_rate(const double* e_norm2,
                               size_t n_pts, double dt) {
    if (!e_norm2 || n_pts < 4 || dt <= 0.0) return 0.0;

    /* Use second half of data for steady-state convergence rate */
    size_t start = n_pts / 2;
    size_t N = n_pts - start;
    if (N < 2) return 0.0;

    /* Simple linear regression on log(e_norm2) */
    double sum_t = 0.0, sum_loge = 0.0;
    double sum_tt = 0.0, sum_t_loge = 0.0;

    for (size_t i = 0; i < N; i++) {
        double t = (double)(start + i) * dt;
        double val = e_norm2[start + i];
        if (val <= 0.0) continue;  /* Skip zero/negative for log */
        double loge = log(val);

        sum_t += t;
        sum_loge += loge;
        sum_tt += t * t;
        sum_t_loge += t * loge;
    }

    double denom = (double)N * sum_tt - sum_t * sum_t;
    if (fabs(denom) < 1e-15) return 0.0;

    /* Slope = -2*alpha, so alpha = -slope/2 */
    double slope = ((double)N * sum_t_loge - sum_t * sum_loge) / denom;
    double alpha = -slope / 2.0;

    /* Clamp to physically meaningful range */
    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 1e6) alpha = 1e6;

    return alpha;
}
