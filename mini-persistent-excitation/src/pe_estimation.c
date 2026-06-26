/**
 * @file pe_estimation.c
 * @brief PE in Parameter Estimation — RLS, LMS, Gradient, ARX, FIR
 *
 * Knowledge Level: L5 (Algorithms) + L6 (Canonical Problems)
 *
 * Implements five estimation architectures where PE plays a crucial role:
 * 1. RLS (Recursive Least Squares) — Optimal for Gaussian noise
 * 2. LMS (Least Mean Squares) — Simple, robust, widely used
 * 3. Gradient Estimator — General adaptive law framework
 * 4. ARX Model — AutoRegressive with eXogenous input
 * 5. FIR Model — Finite Impulse Response filter
 *
 * Each estimator demonstrates a different aspect of PE:
 * RLS: P(t) -> 0 iff PE holds (covariance matrix decay)
 * LMS: Convergence rate proportional to PE level
 * Gradient: Exponential stability under PE
 * ARX: Input must be PE to identify all parameters
 * FIR: White noise input provides PE for all taps
 *
 * Reference: Ljung (1999), Astrom & Wittenmark (2013)
 */

#include "pe_estimation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PE_EPS 1e-14

/* ================================================================
 * RLS (Recursive Least Squares) Estimator
 *
 * Algorithm:
 *   K(k) = P(k-1)*phi(k) / (lambda + phi^T(k)*P(k-1)*phi(k))
 *   theta(k) = theta(k-1) + K(k)*(y(k) - phi^T(k)*theta(k-1))
 *   P(k) = (I - K(k)*phi^T(k))*P(k-1)/lambda
 *
 * Key PE insight: tr(P(k)) -> 0 as k -> infinity iff phi is PE.
 * The covariance matrix P decays as 1/k under PE excitation.
 * Without PE, some eigenvalues of P do not decay.
 * ================================================================ */

void pe_rls_init(pe_rls_estimator_t *rls, int dim, double lambda, double p0_diag)
{
    if (!rls || dim <= 0) return;
    rls->dim = dim;
    rls->lambda = lambda;
    rls->prediction_error = 0.0;
    rls->sample_count = 0;
    rls->theta = (double *)calloc((size_t)dim, sizeof(double));
    rls->P = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (rls->P)
        for (int i = 0; i < dim; i++) rls->P[i * dim + i] = p0_diag;
}

void pe_rls_update_pe(pe_rls_estimator_t *rls, const pe_regressor_t *regressor,
                       double output, double *pe_level)
{
    if (!rls || !rls->theta || !rls->P || !regressor || !regressor->components)
        return;
    int d = rls->dim;
    if (regressor->dim != d) return;
    double lam = rls->lambda;

    /* Prediction: y_hat = phi^T * theta */
    double y_hat = 0.0;
    for (int i = 0; i < d; i++)
        y_hat += regressor->components[i] * rls->theta[i];
    rls->prediction_error = output - y_hat;
    double e = rls->prediction_error;

    /* Compute P*phi */
    double *Pphi = (double *)malloc((size_t)d * sizeof(double));
    if (!Pphi) return;
    for (int i = 0; i < d; i++) {
        Pphi[i] = 0.0;
        for (int j = 0; j < d; j++)
            Pphi[i] += rls->P[i * d + j] * regressor->components[j];
    }

    /* Denominator: S = lambda + phi^T * P * phi */
    double S = lam;
    for (int i = 0; i < d; i++)
        S += regressor->components[i] * Pphi[i];

    if (fabs(S) < PE_EPS) { free(Pphi); return; }
    double invS = 1.0 / S;

    /* Kalman gain: K = P * phi / S */
    double *K = (double *)malloc((size_t)d * sizeof(double));
    if (!K) { free(Pphi); return; }
    for (int i = 0; i < d; i++) K[i] = Pphi[i] * invS;

    /* Update theta: theta += K * e */
    for (int i = 0; i < d; i++)
        rls->theta[i] += K[i] * e;

    /* Update P: P = (I - K*phi^T) * P / lambda */
    double *P_new = (double *)malloc((size_t)d * d * sizeof(double));
    if (!P_new) { free(Pphi); free(K); return; }
    for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
            double delta_ij = (i == j) ? 1.0 : 0.0;
            P_new[i * d + j] = 0.0;
            for (int l = 0; l < d; l++)
                P_new[i * d + j] += (delta_ij - K[i] * regressor->components[l]) * rls->P[l * d + j];
            P_new[i * d + j] /= lam;
        }
    }
    memcpy(rls->P, P_new, (size_t)d * d * sizeof(double));

    /* PE level: trace of P (smaller trace = more excitation) */
    if (pe_level) {
        double trP = 0.0;
        for (int i = 0; i < d; i++) trP += rls->P[i * d + i];
        *pe_level = (trP > PE_EPS) ? 1.0 / trP : 1e10;
    }

    rls->sample_count++;
    free(Pphi); free(K); free(P_new);
}

int pe_rls_verify_covariance_decay(const pe_rls_estimator_t *rls, double alpha_pe)
{
    if (!rls || !rls->P) return 0;
    int d = rls->dim;
    /* PE holds if trace(P) < 1/alpha_pe (covariance decays) */
    double trP = 0.0;
    for (int i = 0; i < d; i++) trP += rls->P[i * d + i];
    return (trP < (1.0 / (alpha_pe + PE_EPS))) ? 1 : 0;
}

/* ================================================================
 * LMS (Least Mean Squares) Filter
 *
 * Algorithm: theta(k+1) = theta(k) + mu * phi(k) * e(k)
 * where e(k) = d(k) - phi^T(k)*theta(k)
 *
 * PE role: convergence rate proportional to mu * alpha_PE.
 * Steady-state MSE = mu * sigma^2 * tr(R) / (2 - mu*tr(R))
 *
 * The LMS filter is the simplest adaptive algorithm. Under PE,
 * it converges in mean to the Wiener solution exponentially.
 * ================================================================ */
void pe_lms_init(pe_lms_filter_t *lms, int dim, double mu)
{
    if (!lms || dim <= 0) return;
    lms->dim = dim;
    lms->mu = mu;
    lms->error = 0.0;
    lms->mse_estimate = 0.0;
    lms->iteration = 0;
    lms->theta = (double *)calloc((size_t)dim, sizeof(double));
}

double pe_lms_update_pe(pe_lms_filter_t *lms, const pe_regressor_t *regressor,
                         double desired, double *pe_indicator)
{
    if (!lms || !lms->theta || !regressor || !regressor->components) return 0.0;
    int d = lms->dim;
    if (regressor->dim != d) return 0.0;

    /* Prediction */
    double y_hat = 0.0;
    for (int i = 0; i < d; i++)
        y_hat += regressor->components[i] * lms->theta[i];

    /* Error */
    double e = desired - y_hat;
    lms->error = e;

    /* Update: theta += mu * phi * e */
    for (int i = 0; i < d; i++)
        lms->theta[i] += lms->mu * regressor->components[i] * e;

    /* MSE estimate: exponentially weighted */
    lms->mse_estimate = 0.95 * lms->mse_estimate + 0.05 * e * e;

    /* PE indicator: signal power = ||phi||^2 */
    double phi_power = 0.0;
    for (int i = 0; i < d; i++)
        phi_power += regressor->components[i] * regressor->components[i];
    if (pe_indicator) *pe_indicator = phi_power;

    lms->iteration++;
    return y_hat;
}

/* ================================================================
 * Gradient-Based Adaptive Estimator
 *
 * General continuous-time adaptive law:
 *   d(theta)/dt = -Gamma * phi(t) * e(t)
 *
 * Discrete-time approximation (Euler):
 *   theta(k+1) = theta(k) - dt * Gamma * phi(k) * e(k)
 *
 * PE ensures exponential convergence of theta to theta_true.
 * The convergence rate is bounded by alpha * lambda_min(Gamma).
 * ================================================================ */
void pe_gradient_init(pe_gradient_estimator_t *est, int dim, double gamma_diag)
{
    if (!est || dim <= 0) return;
    est->dim = dim;
    est->error = 0.0;
    est->theta = (double *)calloc((size_t)dim, sizeof(double));
    est->gamma = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (est->gamma)
        for (int i = 0; i < dim; i++) est->gamma[i * dim + i] = gamma_diag;
}

double pe_gradient_step(pe_gradient_estimator_t *est,
                         const pe_regressor_t *regressor,
                         double output, double dt)
{
    if (!est || !est->theta || !est->gamma || !regressor || !regressor->components)
        return 0.0;
    int d = est->dim;
    if (regressor->dim != d) return 0.0;

    /* Prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < d; i++)
        y_hat += regressor->components[i] * est->theta[i];
    est->error = y_hat - output;
    double e = est->error;

    /* Gradient: g = Gamma * phi * e */
    double *g = (double *)malloc((size_t)d * sizeof(double));
    if (!g) return y_hat;
    for (int i = 0; i < d; i++) {
        g[i] = 0.0;
        for (int j = 0; j < d; j++)
            g[i] += est->gamma[i * d + j] * regressor->components[j];
        g[i] *= e;
    }

    /* Update: theta = theta - dt * g */
    for (int i = 0; i < d; i++)
        est->theta[i] -= dt * g[i];

    free(g);
    return y_hat;
}

/* ================================================================
 * ARX Model (AutoRegressive with eXogenous input)
 *
 * Model: A(q)*y(t) = B(q)*u(t-nk) + e(t)
 *   A(q) = 1 + a1*q^{-1} + ... + a_na*q^{-na}
 *   B(q) = b1*q^{-1} + ... + b_nb*q^{-nb}
 *
 * Regressor: phi(t) = [-y(t-1),..., -y(t-na), u(t-nk),..., u(t-nk-nb+1)]
 * Parameters: theta = [a1,..., a_na, b1,..., b_nb]
 *
 * PE condition: The input u(t) must be PE of order >= nb for
 * all parameters to be identifiable (identifiability condition).
 * ================================================================ */
void pe_arx_init(pe_arx_model_t *arx, int na, int nb, int nk)
{
    if (!arx) return;
    arx->na = na;
    arx->nb = nb;
    arx->nk = nk;
    int hist_size = (na > nb + nk) ? na : (nb + nk);
    arx->y_history = (double *)calloc((size_t)hist_size, sizeof(double));
    arx->u_history = (double *)calloc((size_t)hist_size, sizeof(double));
    arx->history_idx = 0;
}

void pe_arx_build_regressor(pe_arx_model_t *arx, pe_regressor_t *regressor,
                             double y_new, double u_new)
{
    if (!arx || !regressor) return;
    int na = arx->na, nb = arx->nb, nk = arx->nk;
    int dim = na + nb;
    if (regressor->dim != dim || !regressor->components) return;

    int hist_size = (na > nb + nk) ? na : (nb + nk);

    /* Shift history */
    for (int i = hist_size - 1; i > 0; i--) {
        arx->y_history[i] = arx->y_history[i-1];
        arx->u_history[i] = arx->u_history[i-1];
    }
    arx->y_history[0] = y_new;
    arx->u_history[0] = u_new;

    /* Build regressor */
    for (int i = 0; i < na; i++)
        regressor->components[i] = -arx->y_history[i];
    for (int i = 0; i < nb; i++)
        regressor->components[na + i] = arx->u_history[nk + i];
}

int pe_arx_check_input_pe(const pe_arx_model_t *arx,
                           const double *input_signal, int num_samples,
                           pe_verification_result_t *result)
{
    if (!arx || !input_signal || num_samples < 4 || !result) return 0;

    /* Build regressor vectors from input signal assuming zero output
     * (for PE check, input is the primary concern) */
    int dim = arx->na + arx->nb;
    int n = (num_samples < 100) ? num_samples : 100;

    pe_regressor_t *regs = (pe_regressor_t *)malloc((size_t)n * sizeof(pe_regressor_t));
    if (!regs) return 0;

    for (int k = 0; k < n; k++) {
        regs[k].dim = dim;
        regs[k].components = (double *)calloc((size_t)dim, sizeof(double));
        regs[k].timestamp = (double)k;
        if (!regs[k].components) {
            for (int j = 0; j < k; j++) free(regs[j].components);
            free(regs);
            return 0;
        }

        /* Fill with delayed inputs */
        for (int i = 0; i < arx->nb && i < dim; i++) {
            int idx = k - arx->nk - i;
            if (idx >= 0 && idx < num_samples)
                regs[k].components[arx->na + i] = input_signal[idx];
        }
    }

    /* Use eigenvalue method via detection module */
    extern int pe_detect_eigenvalue_method(const pe_regressor_t *, int, pe_verification_result_t *);
    int pe_holds = pe_detect_eigenvalue_method(regs, n, result);

    for (int k = 0; k < n; k++) free(regs[k].components);
    free(regs);
    return pe_holds;
}

/* ================================================================
 * FIR (Finite Impulse Response) Filter
 *
 * Model: y(t) = b0*u(t) + b1*u(t-1) + ... + b_{n-1}*u(t-n+1)
 *
 * Regressor: phi(t) = [u(t), u(t-1), ..., u(t-n+1)]
 *
 * PE condition: The input u(t) must be PE of order >= n.
 * White noise input provides PE of infinite order (ideal).
 * PRBS of length >= 2^n provides PE of order n.
 * ================================================================ */
void pe_fir_init(pe_fir_model_t *fir, int order)
{
    if (!fir || order <= 0) return;
    fir->order = order;
    fir->coeffs = (double *)calloc((size_t)order, sizeof(double));
    fir->input_history = (double *)calloc((size_t)order, sizeof(double));
}

int pe_fir_check_pe(const pe_fir_model_t *fir, const double *input_signal,
                     int num_samples)
{
    if (!fir || !input_signal || num_samples < fir->order) return 0;

    int n = fir->order;
    int num_reg = num_samples - n + 1;
    if (num_reg < n) return 0;

    /* Build regressor matrix from delayed inputs */
    pe_regressor_t *regs = (pe_regressor_t *)malloc((size_t)num_reg * sizeof(pe_regressor_t));
    if (!regs) return 0;

    for (int k = 0; k < num_reg; k++) {
        regs[k].dim = n;
        regs[k].components = (double *)malloc((size_t)n * sizeof(double));
        regs[k].timestamp = (double)k;
        if (!regs[k].components) {
            for (int j = 0; j < k; j++) free(regs[j].components);
            free(regs);
            return 0;
        }
        for (int i = 0; i < n; i++)
            regs[k].components[i] = input_signal[k + n - 1 - i];
    }

    /* Compute information matrix and check rank via det */
    double *R = (double *)calloc((size_t)n * n, sizeof(double));
    if (!R) {
        for (int k = 0; k < num_reg; k++) free(regs[k].components);
        free(regs);
        return 0;
    }

    for (int k = 0; k < num_reg; k++)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                R[i * n + j] += regs[k].components[i] * regs[k].components[j];

    /* Compute determinant (simplified) */
    double det = 1.0;
    double *LU = (double *)malloc((size_t)n * n * sizeof(double));
    if (LU) {
        memcpy(LU, R, (size_t)n * n * sizeof(double));
        int sign = 1;
        for (int k = 0; k < n; k++) {
            int piv = k;
            double pv = fabs(LU[k * n + k]);
            for (int i = k+1; i < n; i++)
                if (fabs(LU[i * n + k]) > pv) { pv = fabs(LU[i * n + k]); piv = i; }
            if (pv < PE_EPS) { det = 0.0; break; }
            if (piv != k) {
                for (int j = 0; j < n; j++) {
                    double t = LU[k * n + j]; LU[k * n + j] = LU[piv * n + j]; LU[piv * n + j] = t;
                }
                sign = -sign;
            }
            det *= LU[k * n + k];
            for (int i = k+1; i < n; i++) {
                double f = LU[i * n + k] / LU[k * n + k];
                for (int j = k; j < n; j++) LU[i * n + j] -= f * LU[k * n + j];
            }
        }
        det *= sign;
        free(LU);
    }

    free(R);
    for (int k = 0; k < num_reg; k++) free(regs[k].components);
    free(regs);

    /* PE holds if information matrix is non-singular */
    return (fabs(det) > PE_EPS) ? 1 : 0;
}
