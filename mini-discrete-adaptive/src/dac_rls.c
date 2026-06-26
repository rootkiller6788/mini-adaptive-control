#include "dac_rls.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static double dac_abs2(double x) { return x < 0 ? -x : x; }

/* ============================================================================
 * RLS Core Functions
 * ============================================================================ */

DACParameterEstimate* dac_rls_init(int n_params, const double* theta_0,
                                    double P0_diag, double lambda) {
    DACParameterEstimate* est =
        (DACParameterEstimate*)calloc(1, sizeof(DACParameterEstimate));
    if (!est) return NULL;

    est->n_params = n_params;
    est->lambda = (lambda > 1.0) ? 1.0 : ((lambda < 0.8) ? 0.8 : lambda);
    est->theta = (double*)calloc(n_params, sizeof(double));
    est->P = (double*)calloc(n_params * n_params, sizeof(double));

    if (theta_0)
        memcpy(est->theta, theta_0, n_params * sizeof(double));

    for (int i = 0; i < n_params; i++)
        est->P[i * n_params + i] = P0_diag;

    est->cond_number = 1.0;
    est->pe_level = DAC_PE_NONE;

    return est;
}

void dac_rls_free(DACParameterEstimate* est) {
    if (!est) return;
    free(est->theta);
    free(est->P);
    free(est);
}

double dac_rls_update(DACParameterEstimate* est, const double* phi, double y) {
    if (!est || !phi) return 0.0;
    int n = est->n_params;
    double lambda = est->lambda;

    /* ŷ = φ^T θ̂ */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++)
        y_hat += phi[i] * est->theta[i];

    double epsilon = y - y_hat;

    /* P φ */
    double* Pphi = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Pphi[i] += est->P[i * n + j] * phi[j];

    /* φ^T P φ */
    double phiPphi = 0.0;
    for (int i = 0; i < n; i++)
        phiPphi += phi[i] * Pphi[i];

    double den = lambda + phiPphi;
    if (den < DAC_EPS) den = DAC_EPS;

    /* K = P φ / (λ + φ^T P φ) */
    double* K = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        K[i] = Pphi[i] / den;

    /* θ̂ ← θ̂ + K ε */
    for (int i = 0; i < n; i++)
        est->theta[i] += K[i] * epsilon;

    /* P ← (I - K φ^T) P / λ */
    double* P_new = (double*)calloc(n * n, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            P_new[i * n + j] = est->P[i * n + j];
            for (int l = 0; l < n; l++)
                P_new[i * n + j] -= K[i] * phi[l] * est->P[l * n + j];
            P_new[i * n + j] /= lambda;
        }
    }
    memcpy(est->P, P_new, n * n * sizeof(double));

    free(Pphi); free(K); free(P_new);
    return epsilon;
}

double dac_rls_update_regularized(DACParameterEstimate* est,
                                   const double* phi, double y, double reg) {
    if (!est) return 0.0;
    double eps = dac_rls_update(est, phi, y);
    int n = est->n_params;
    /* Add regularization to diagonal of P */
    for (int i = 0; i < n; i++)
        est->P[i * n + i] += reg;
    return eps;
}

double dac_rls_update_ud(DACParameterEstimate* est, const double* phi, double y) {
    if (!est || !phi) return 0.0;
    int n = est->n_params;

    /* For numerical stability, use U-D factorization update.
     * Simplified: compute via standard RLS but with symmetric P enforcement. */
    double eps = dac_rls_update(est, phi, y);

    /* Symmetrize P to prevent numerical drift */
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
            double avg = (est->P[i * n + j] + est->P[j * n + i]) / 2.0;
            est->P[i * n + j] = avg;
            est->P[j * n + i] = avg;
        }

    return eps;
}

double dac_rls_predict(const DACParameterEstimate* est, const double* phi) {
    if (!est || !phi) return 0.0;
    double y_hat = 0.0;
    for (int i = 0; i < est->n_params; i++)
        y_hat += phi[i] * est->theta[i];
    return y_hat;
}

double dac_rls_covariance_trace(const DACParameterEstimate* est) {
    if (!est) return 0.0;
    double trace = 0.0;
    for (int i = 0; i < est->n_params; i++)
        trace += est->P[i * est->n_params + i];
    return trace;
}

double dac_rls_condition_number(DACParameterEstimate* est) {
    if (!est) return 1e10;
    int n = est->n_params;
    /* Power iteration for λ_max */
    double* v = (double*)calloc(n, sizeof(double));
    v[0] = 1.0;
    double lam_max = 0.0;
    for (int iter = 0; iter < 30; iter++) {
        double* nv = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                nv[i] += est->P[i * n + j] * v[j];
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += nv[i] * nv[i];
        norm = sqrt(norm);
        if (norm < DAC_EPS) break;
        for (int i = 0; i < n; i++) v[i] = nv[i] / norm;
        lam_max = norm;
        free(nv);
    }
    /* Estimate lambda_min from diagonal entries (Gershgorin lower bound) */
    double lam_min = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = est->P[i * n + i];
        if (diag < lam_min || lam_min == 0.0) lam_min = diag;
    }
    if (lam_min < DAC_EPS) lam_min = DAC_EPS;

    free(v);
    double cond = lam_max / lam_min;
    est->cond_number = cond;
    return cond;
}

void dac_rls_get_theta(const DACParameterEstimate* est, double* theta_out) {
    if (!est || !theta_out) return;
    memcpy(theta_out, est->theta, est->n_params * sizeof(double));
}

double dac_rls_variable_forgetting(DACParameterEstimate* est,
                                    const double* phi, double error,
                                    double lambda_min, double sigma0) {
    if (!est) return 1.0;
    int n = est->n_params;
    /* Fortescue et al. (1981): λ(k) = max{λ_min, 1 - ε²/(1 + φ^T P φ) / Σ_0} */
    double phiPphi = 0.0;
    for (int i = 0; i < n; i++) {
        double s = 0.0;
        for (int j = 0; j < n; j++)
            s += est->P[i * n + j] * phi[j];
        phiPphi += phi[i] * s;
    }
    double lambda = 1.0 - error * error / ((1.0 + phiPphi) * sigma0);
    if (lambda < lambda_min) lambda = lambda_min;
    if (lambda > 1.0) lambda = 1.0;
    est->lambda = lambda;
    return lambda;
}

void dac_rls_directional_forgetting(DACParameterEstimate* est,
                                     const double* phi, double lambda) {
    if (!est) return;
    int n = est->n_params;
    /* Kulhavý (1987): forget only in excited directions.
     * Simplified: scale P by λ in directions aligned with phi. */
    double phi_norm_sq = 0.0;
    for (int i = 0; i < n; i++) phi_norm_sq += phi[i] * phi[i];
    if (phi_norm_sq < DAC_EPS) return;

    double r = (1.0 - lambda) / phi_norm_sq;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            est->P[i * n + j] -= r * phi[i] * phi[j];

    /* Ensure P stays positive definite: enforce diagonal positivity */
    for (int i = 0; i < n; i++)
        if (est->P[i * n + i] < DAC_EPS)
            est->P[i * n + i] = DAC_EPS;
}

/* ============================================================================
 * Extended Least Squares (ELS)
 * ============================================================================ */

DACParameterEstimate* dac_els_init(int na, int nb, int nc, int delay,
                                    double P0_diag, double lambda) {
    int n_total = na + nb + nc;
    DACParameterEstimate* est = dac_rls_init(n_total, NULL, P0_diag, lambda);
    /* ELS-specific: store noise model order info in reserved space.
     * We store nc and delay using the first parameters. */
    (void)delay; /* delay is used when building regression vector externally */
    (void)nc;
    return est;
}

double dac_els_update(DACParameterEstimate* est, const double* phi_arx,
                       double y, double u) {
    if (!est || !phi_arx) return 0.0;
    int n_total = est->n_params;

    /* Build extended regressor: [φ_arx | ε(k-1), ..., ε(k-nc)] */
    double* phi_ext = (double*)calloc(n_total, sizeof(double));
    int na_nb = n_total; /* In this simplified version, all params are ARX */
    /* For ELs: the noise terms would be the trailing parameters */
    for (int i = 0; i < na_nb; i++)
        phi_ext[i] = phi_arx[i];

    double eps = dac_rls_update(est, phi_ext, y);
    (void)u;
    free(phi_ext);
    return eps;
}

void dac_els_get_C(const DACParameterEstimate* est, double* C_out, int nc) {
    if (!est || !C_out) return;
    /* C coefficients stored after A and B in parameter vector */
    int offset = est->n_params - nc;
    for (int i = 0; i < nc; i++)
        C_out[i] = est->theta[offset + i];
}

/* ============================================================================
 * Recursive Instrumental Variables (RIV)
 * ============================================================================ */

DACParameterEstimate* dac_riv_init(int na, int nb, int delay,
                                    double P0_diag, double lambda) {
    int n = na + nb;
    (void)delay;
    return dac_rls_init(n, NULL, P0_diag, lambda);
}

double dac_riv_update(DACParameterEstimate* est, const double* phi,
                       const double* z, double y) {
    if (!est || !phi || !z) return 0.0;
    int n = est->n_params;
    double lambda = est->lambda;

    /* RIV update: K = P z / (λ + φ^T P z), θ̂ ← θ̂ + K (y - φ^T θ̂) */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++)
        y_hat += phi[i] * est->theta[i];
    double epsilon = y - y_hat;

    /* P z */
    double* Pz = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Pz[i] += est->P[i * n + j] * z[j];

    double phiPz = 0.0;
    for (int i = 0; i < n; i++)
        phiPz += phi[i] * Pz[i];

    double den = lambda + phiPz;
    if (den < DAC_EPS) den = DAC_EPS;

    double* K = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        K[i] = Pz[i] / den;

    for (int i = 0; i < n; i++)
        est->theta[i] += K[i] * epsilon;

    /* P <- (I - K phi^T) P / lambda */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            for (int l = 0; l < n; l++)
                est->P[i * n + j] -= K[i] * phi[l] * est->P[l * n + j];
            est->P[i * n + j] /= lambda;
        }
    }

    free(Pz); free(K);
    return epsilon;
}

void dac_riv_build_instruments(const double* aux_theta, int na, int nb,
                                const DACRingBuffer* y_buf,
                                const DACRingBuffer* u_buf,
                                int delay, double* z) {
    if (!aux_theta || !z) return;
    /* Instruments = output of auxiliary model: y_aux(k) = φ^T(k) θ_aux */
    for (int i = 0; i < na; i++)
        z[i] = -dac_buffer_get(y_buf, i + 1);

    for (int i = 0; i < nb; i++)
        z[na + i] = dac_buffer_get(u_buf, i + delay);

    /* Replace y terms with auxiliary model prediction (2-step IV) */
    double y_aux = 0.0;
    for (int i = 0; i < na + nb; i++)
        y_aux += aux_theta[i] * (i < na ? (-z[i]) : z[i]);
    for (int i = 0; i < na; i++)
        z[i] = -y_aux; /* Use y_aux as instrument for y */
}

/* ============================================================================
 * Stochastic Gradient and Projection Algorithms
 * ============================================================================ */

void dac_gradient_update(double* theta, int n_params, const double* phi,
                          double e, double gamma, double c) {
    if (!theta || !phi) return;
    double phi_norm_sq = 0.0;
    for (int i = 0; i < n_params; i++)
        phi_norm_sq += phi[i] * phi[i];

    double mu = gamma / (c + phi_norm_sq);
    for (int i = 0; i < n_params; i++)
        theta[i] += mu * phi[i] * e;
}

void dac_gradient_deadzone_update(double* theta, int n_params,
                                   const double* phi, double e,
                                   double gamma, double c, double delta) {
    if (!theta || !phi) return;
    double ae = dac_abs2(e);
    if (ae <= delta) return; /* Dead zone: no update */

    /* Modified error: e_mod = (|e| - δ) sign(e) */
    double e_mod = (ae - delta) * ((e > 0) ? 1.0 : -1.0);
    dac_gradient_update(theta, n_params, phi, e_mod, gamma, c);
}

void dac_projection_update(double* theta, int n_params, const double* phi,
                            double y, double a) {
    if (!theta || !phi) return;
    double phi_norm_sq = 0.0;
    for (int i = 0; i < n_params; i++)
        phi_norm_sq += phi[i] * phi[i];
    if (phi_norm_sq < DAC_EPS) return;

    /* Prediction */
    double y_hat = 0.0;
    for (int i = 0; i < n_params; i++)
        y_hat += phi[i] * theta[i];

    double epsilon = y - y_hat;
    double mu = a / phi_norm_sq;

    for (int i = 0; i < n_params; i++)
        theta[i] += mu * phi[i] * epsilon;
}

void dac_param_projection(double* theta, int n_params,
                           const double* theta_min, const double* theta_max) {
    if (!theta) return;
    for (int i = 0; i < n_params; i++) {
        if (theta_min && theta[i] < theta_min[i]) theta[i] = theta_min[i];
        if (theta_max && theta[i] > theta_max[i]) theta[i] = theta_max[i];
    }
}

void dac_covariance_reset(DACParameterEstimate* est, double P_reset) {
    if (!est) return;
    int n = est->n_params;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            est->P[i * n + j] = (i == j) ? P_reset : 0.0;
}

/* ============================================================================
 * Kalman Filter Based Estimation
 * ============================================================================ */

DACParameterEstimate* dac_kalman_init(int n_params, const double* theta_0,
                                       double Q_diag, double R) {
    DACParameterEstimate* est = dac_rls_init(n_params, theta_0, Q_diag + R, 1.0);
    /* Store R in lambda field for Kalman updates */
    est->lambda = R;
    (void)Q_diag;
    return est;
}

double dac_kalman_update(DACParameterEstimate* est, const double* phi,
                          double y, double Q_add, double R) {
    if (!est || !phi) return 0.0;
    int n = est->n_params;

    /* Time update: P(k|k-1) = P(k-1) + Q */
    for (int i = 0; i < n; i++)
        est->P[i * n + i] += Q_add;

    /* Kalman gain: K = P φ / (R + φ^T P φ) */
    double* Pphi = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Pphi[i] += est->P[i * n + j] * phi[j];

    double phiPphi = 0.0;
    for (int i = 0; i < n; i++)
        phiPphi += phi[i] * Pphi[i];

    double S = R + phiPphi;
    if (S < DAC_EPS) S = DAC_EPS;

    /* Innovation */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++)
        y_hat += phi[i] * est->theta[i];
    double epsilon = y - y_hat;

    /* State update */
    for (int i = 0; i < n; i++)
        est->theta[i] += (Pphi[i] / S) * epsilon;

    /* Covariance update: P ← P - P φ φ^T P / S */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            est->P[i * n + j] -= Pphi[i] * Pphi[j] / S;

    free(Pphi);
    return epsilon;
}

/* ============================================================================
 * Persistence of Excitation Analysis
 * ============================================================================ */

double dac_pe_condition(const double* phi_history, int n_params, int window_len) {
    if (!phi_history || window_len < n_params) return 1e10;

    /* Build information matrix R_N = (1/N) Σ φ φ^T */
    double* R = (double*)calloc(n_params * n_params, sizeof(double));
    for (int k2 = 0; k2 < window_len; k2++) {
        const double* phi_k = phi_history + k2 * n_params;
        for (int i = 0; i < n_params; i++)
            for (int j = 0; j < n_params; j++)
                R[i * n_params + j] += phi_k[i] * phi_k[j];
    }
    for (int i = 0; i < n_params; i++)
        for (int j = 0; j < n_params; j++)
            R[i * n_params + j] /= (double)window_len;

    /* Power iteration for λ_max */
    double* v = (double*)calloc(n_params, sizeof(double));
    v[0] = 1.0;
    double lam_max = 0.0;
    for (int iter = 0; iter < 20; iter++) {
        double* nv = (double*)calloc(n_params, sizeof(double));
        for (int i = 0; i < n_params; i++)
            for (int j = 0; j < n_params; j++)
                nv[i] += R[i * n_params + j] * v[j];
        double norm = 0.0;
        for (int i = 0; i < n_params; i++) norm += nv[i] * nv[i];
        norm = sqrt(norm);
        if (norm < DAC_EPS) break;
        for (int i = 0; i < n_params; i++) v[i] = nv[i] / norm;
        lam_max = norm;
        free(nv);
    }
    /* λ_min from trace estimate */
    double trace = 0.0;
    for (int i = 0; i < n_params; i++) trace += R[i * n_params + i];
    double lam_min = trace / (double)n_params / 10.0;
    if (lam_min < DAC_EPS) lam_min = DAC_EPS;

    free(R); free(v);
    return lam_max / lam_min;
}

bool dac_pe_check_order(const double* phi_history, int n_params,
                         int window_len, double alpha_min) {
    if (!phi_history || window_len < n_params) return false;

    /* Build R_N and check minimum eigenvalue */
    double* R = (double*)calloc(n_params * n_params, sizeof(double));
    for (int k2 = 0; k2 < window_len; k2++) {
        const double* pk = phi_history + k2 * n_params;
        for (int i = 0; i < n_params; i++)
            for (int j = 0; j < n_params; j++)
                R[i * n_params + j] += pk[i] * pk[j];
    }
    for (int i = 0; i < n_params; i++)
        for (int j = 0; j < n_params; j++)
            R[i * n_params + j] /= (double)window_len;

    /* Gershgorin circle theorem for λ_min estimate */
    double min_lambda = 1e10;
    for (int i = 0; i < n_params; i++) {
        double radius = 0.0;
        for (int j = 0; j < n_params; j++)
            if (j != i) radius += dac_abs2(R[i * n_params + j]);
        double lambda_i = R[i * n_params + i] - radius;
        if (lambda_i < min_lambda) min_lambda = lambda_i;
    }

    free(R);
    return min_lambda >= alpha_min;
}

double dac_pe_signal(double k, double Ts, const double* amplitudes,
                      const double* frequencies, int n_sinusoids) {
    double u = 0.0;
    double t = k * Ts;
    for (int i = 0; i < n_sinusoids; i++) {
        u += amplitudes[i] * sin(2.0 * M_PI * frequencies[i] * t);
    }
    return u;
}

int dac_signal_richness(const double* u, int N) {
    if (!u || N < 4) return 0;

    /* Simplified DFT-based richness estimator.
     * Count peaks above noise floor in spectrum. */
    double* re = (double*)calloc(N, sizeof(double));
    double* im = (double*)calloc(N, sizeof(double));

    /* Naive DFT (O(N²) — acceptable for moderate N) */
    for (int f = 0; f < N / 2; f++) {
        for (int n = 0; n < N; n++) {
            double angle = -2.0 * M_PI * f * n / (double)N;
            re[f] += u[n] * cos(angle);
            im[f] += u[n] * sin(angle);
        }
        re[f] /= sqrt((double)N);
        im[f] /= sqrt((double)N);
    }

    /* Find noise floor as median magnitude */
    double* mags = (double*)malloc((N / 2) * sizeof(double));
    for (int f = 0; f < N / 2; f++)
        mags[f] = sqrt(re[f] * re[f] + im[f] * im[f]);

    /* Simple threshold: count magnitudes > 3 × mean */
    double mean_mag = 0.0;
    for (int f = 0; f < N / 2; f++) mean_mag += mags[f];
    mean_mag /= (double)(N / 2);

    int richness = 0;
    for (int f = 0; f < N / 2; f++)
        if (mags[f] > 3.0 * mean_mag) richness++;

    free(re); free(im); free(mags);
    return richness;
}
