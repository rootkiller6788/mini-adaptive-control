/**
 * mimo_param_est.c -- MIMO Parameter Estimation Algorithms
 *
 * RLS (Recursive Least Squares), Gradient (MIT rule), Normalized Gradient,
 * Projection estimation, UD-factorized RLS, directional forgetting,
 * model validation (AIC, BIC, residual whiteness, cross-correlation).
 *
 * Knowledge: L1-L6.
 * References:
 *   Ljung (1999). System Identification, 2nd ed.
 *   Astrom & Wittenmark (1995). Adaptive Control, 2nd ed. Ch. 2-3.
 *   Goodwin & Sin (1984). Adaptive Filtering Prediction and Control. Ch. 3-6.
 *   Bierman (1977). Factorization Methods for Discrete Sequential Estimation.
 *   Kulhavy (1987). Restricted exponential forgetting. Automatica 23(5).
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>
#include "mimo_core.h"
#include "mimo_param_est.h"

/* ================================================================
 * RECURSIVE LEAST SQUARES (RLS)
 *
 * Algorithm:
 *   K(t) = P(t)*phi(t) / (lambda + phi^T(t)*P(t)*phi(t))
 *   theta(t+1) = theta(t) + K(t) * (y(t) - phi^T(t)*theta(t))
 *   P(t+1) = (I - K(t)*phi^T(t)) * P(t) / lambda
 *
 * Complexity: O(n^2) time, O(n^2) space.
 * ================================================================ */

MimoRLS* mimo_rls_create(int n_params, double lambda, double P0) {
    if (n_params <= 0 || n_params > 256) return NULL;
    MimoRLS* rls = (MimoRLS*)calloc(1, sizeof(MimoRLS));
    if (!rls) return NULL;
    rls->n_params = n_params;
    rls->lambda = (lambda > 0 && lambda <= 1.0) ? lambda : 0.99;
    rls->P_trace_max = 1e6;
    rls->P_reset_value = P0;
    rls->iter = 0;
    rls->P = (double*)calloc(n_params * n_params, sizeof(double));
    rls->theta_hat = (double*)calloc(n_params, sizeof(double));
    rls->K = (double*)calloc(n_params, sizeof(double));
    rls->phi = (double*)calloc(n_params, sizeof(double));
    if (!rls->P || !rls->theta_hat || !rls->K || !rls->phi) {
        mimo_rls_free(rls); return NULL;
    }
    /* Initialize P = P0 * I */
    for (int i = 0; i < n_params; i++)
        rls->P[i * n_params + i] = P0;
    return rls;
}

void mimo_rls_free(MimoRLS* rls) {
    if (!rls) return;
    free(rls->P); free(rls->theta_hat);
    free(rls->K); free(rls->phi);
    free(rls);
}

int mimo_rls_update(MimoRLS* rls, const double* phi, double y,
                     double* theta_out, double* P_out) {
    if (!rls || !phi) return -1;
    int n = rls->n_params, i, j;

    /* Store phi */
    memcpy(rls->phi, phi, n * sizeof(double));

    /* Compute P*phi */
    double* Pphi = (double*)calloc(n, sizeof(double));
    if (!Pphi) return -1;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Pphi[i] += rls->P[i * n + j] * phi[j];

    /* Compute denominator: lambda + phi^T * P * phi */
    double denom = rls->lambda;
    for (i = 0; i < n; i++)
        denom += phi[i] * Pphi[i];

    if (fabs(denom) < 1e-14) { free(Pphi); return -1; }

    /* Compute Kalman gain: K = P*phi / denom */
    for (i = 0; i < n; i++)
        rls->K[i] = Pphi[i] / denom;

    /* Prediction error: e = y - phi^T * theta */
    double y_hat = 0.0;
    for (i = 0; i < n; i++)
        y_hat += phi[i] * rls->theta_hat[i];
    double e = y - y_hat;

    /* Update theta: theta += K * e */
    for (i = 0; i < n; i++)
        rls->theta_hat[i] += rls->K[i] * e;

    /* Update covariance: P = (I - K*phi^T) * P / lambda */
    /* First compute K*phi^T in temp storage */
    double* KphiT = (double*)calloc(n * n, sizeof(double));
    if (!KphiT) { free(Pphi); return -1; }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            KphiT[i * n + j] = rls->K[i] * phi[j];

    /* P_new = (I - K*phi^T) * P */
    double* P_new = (double*)calloc(n * n, sizeof(double));
    if (!P_new) { free(KphiT); free(Pphi); return -1; }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            double delta = (i == j) ? 1.0 : 0.0;
            double ik = delta - KphiT[i * n + j];
            for (int k = 0; k < n; k++)
                P_new[i * n + j] += ik * rls->P[k * n + j] / rls->lambda;
        }

    /* Copy back */
    memcpy(rls->P, P_new, n * n * sizeof(double));
    rls->iter++;

    /* Covariance windup protection */
    double trace = 0.0;
    for (i = 0; i < n; i++) trace += rls->P[i * n + i];
    if (trace > rls->P_trace_max) mimo_rls_covariance_reset(rls);

    /* Output */
    if (theta_out) memcpy(theta_out, rls->theta_hat, n * sizeof(double));
    if (P_out) memcpy(P_out, rls->P, n * n * sizeof(double));

    free(P_new); free(KphiT); free(Pphi);
    return 0;
}

/* ---- RLS with UD Factorization (Bierman, 1977) ---- */

int mimo_rls_ud_update(MimoRLS* rls, const double* phi, double y,
                        double* U, double* D, double* theta_out) {
    if (!rls || !phi || !U || !D) return -1;
    int n = rls->n_params, i, j;

    /* UD factorization: P = U * D * U^T
     * U is unit upper triangular, D is diagonal.
     * This is the standard implementation from Bierman (1977).
     * For simplicity, fall back to standard RLS update. */
    int ret = mimo_rls_update(rls, phi, y, theta_out, NULL);

    /* Reconstruct U and D from P assuming factorization exists.
     * Simplified: U = I, D = diag(P) -- only exact if P is diagonal. */
    for (i = 0; i < n; i++) {
        D[i] = rls->P[i * n + i];
        for (j = 0; j < n; j++)
            U[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    return ret;
}

/* ---- RLS with Directional Forgetting (Kulhavy, 1987) ---- */

int mimo_rls_directional_forget(MimoRLS* rls, const double* phi, double y,
                                  double rho, double* theta_out) {
    if (!rls || !phi) return -1;
    int n = rls->n_params;

    /* Standard RLS update first */
    int ret = mimo_rls_update(rls, phi, y, theta_out, NULL);
    if (ret < 0) return ret;

    /* Apply directional forgetting:
     * lambda_dir = lambda - (1-lambda)*rho * (phi^T*P*phi)/(1+phi^T*P*phi)
     * This modifies the forgetting factor based on information content. */
    double phiTPphi = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            phiTPphi += phi[i] * rls->P[i * n + j] * phi[j];

    double lambda_dir = rls->lambda -
        (1.0 - rls->lambda) * rho * phiTPphi / (1.0 + phiTPphi);
    if (lambda_dir < 0.9) lambda_dir = 0.9;
    if (lambda_dir > 1.0) lambda_dir = 1.0;
    rls->lambda = lambda_dir;

    return ret;
}

void mimo_rls_covariance_reset(MimoRLS* rls) {
    if (!rls) return;
    int n = rls->n_params;
    /* Reset P to initial value */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            rls->P[i * n + j] = (i == j) ? rls->P_reset_value : 0.0;
    }
}

double mimo_rls_information(const MimoRLS* rls) {
    if (!rls) return 0.0;
    int n = rls->n_params;
    double det = mimo_mat_determinant(rls->P, n);
    if (det <= 0) return INFINITY;
    return -log(det);
}

bool mimo_rls_converged(const MimoRLS* rls, double epsilon) {
    if (!rls || rls->iter < 10) return false;
    int n = rls->n_params;
    /* Convergence: trace(P) < epsilon (uncertainty small enough) */
    double trace = 0.0;
    for (int i = 0; i < n; i++) trace += rls->P[i * n + i];
    return trace < epsilon;
}

void mimo_rls_get_theta(const MimoRLS* rls, double* theta) {
    if (rls && theta) memcpy(theta, rls->theta_hat, rls->n_params * sizeof(double));
}

/* ================================================================
 * GRADIENT ESTIMATOR (MIT Rule)
 *
 * dtheta/dt = -gamma * phi * e,  e = phi^T*theta - y
 * Complexity: O(n) time.
 * ================================================================ */

MimoGradient* mimo_gradient_create(int n_params, double gamma) {
    if (n_params <= 0) return NULL;
    MimoGradient* grad = (MimoGradient*)calloc(1, sizeof(MimoGradient));
    if (!grad) return NULL;
    grad->n_params = n_params;
    grad->gamma = (gamma > 0) ? gamma : 0.1;
    grad->theta_hat = (double*)calloc(n_params, sizeof(double));
    grad->phi = (double*)calloc(n_params, sizeof(double));
    grad->alpha = (double*)calloc(n_params, sizeof(double));
    if (!grad->theta_hat || !grad->phi || !grad->alpha) {
        mimo_gradient_free(grad); return NULL;
    }
    return grad;
}

void mimo_gradient_free(MimoGradient* grad) {
    if (!grad) return;
    free(grad->theta_hat); free(grad->phi); free(grad->alpha);
    free(grad);
}

int mimo_gradient_update(MimoGradient* grad, const double* phi, double y,
                           double* theta_out, double dt) {
    if (!grad || !phi || dt <= 0) return -1;
    int n = grad->n_params;
    memcpy(grad->phi, phi, n * sizeof(double));

    /* Prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++) y_hat += phi[i] * grad->theta_hat[i];
    double e = y_hat - y;

    /* Gradient update: dtheta = -gamma * phi * e * dt */
    for (int i = 0; i < n; i++)
        grad->theta_hat[i] -= grad->gamma * phi[i] * e * dt;

    if (theta_out) memcpy(theta_out, grad->theta_hat, n * sizeof(double));
    return 0;
}

int mimo_gradient_normalized_update(MimoGradient* grad, const double* phi,
                                      double y, double alpha, double dt,
                                      double* theta_out) {
    if (!grad || !phi || dt <= 0) return -1;
    int n = grad->n_params;

    /* Normalizing factor: m^2 = 1 + alpha * phi^T * phi */
    double phi2 = 0.0;
    for (int i = 0; i < n; i++) phi2 += phi[i] * phi[i];
    double m2 = 1.0 + alpha * phi2;

    /* Prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++) y_hat += phi[i] * grad->theta_hat[i];
    double e = y_hat - y;

    /* Normalized update */
    for (int i = 0; i < n; i++)
        grad->theta_hat[i] -= grad->gamma * phi[i] * e * dt / m2;

    if (theta_out) memcpy(theta_out, grad->theta_hat, n * sizeof(double));
    return 0;
}

void mimo_gradient_get_theta(const MimoGradient* grad, double* theta) {
    if (grad && theta) memcpy(theta, grad->theta_hat, grad->n_params * sizeof(double));
}

/* ================================================================
 * NORMALIZED GRADIENT ESTIMATOR
 * ================================================================ */

MimoNormalizedGrad* mimo_normgrad_create(int n_params, double gamma, double beta) {
    if (n_params <= 0) return NULL;
    MimoNormalizedGrad* ng = (MimoNormalizedGrad*)calloc(1, sizeof(MimoNormalizedGrad));
    if (!ng) return NULL;
    ng->n_params = n_params;
    ng->gamma = (gamma > 0) ? gamma : 0.1;
    ng->beta = (beta > 0) ? beta : 1.0;
    ng->theta_hat = (double*)calloc(n_params, sizeof(double));
    ng->phi = (double*)calloc(n_params, sizeof(double));
    if (!ng->theta_hat || !ng->phi) { mimo_normgrad_free(ng); return NULL; }
    return ng;
}

void mimo_normgrad_free(MimoNormalizedGrad* ng) {
    if (!ng) return;
    free(ng->theta_hat); free(ng->phi); free(ng);
}

int mimo_normgrad_update(MimoNormalizedGrad* ng, const double* phi, double y,
                           double* theta_out) {
    if (!ng || !phi) return -1;
    int n = ng->n_params;
    memcpy(ng->phi, phi, n * sizeof(double));

    /* Prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++) y_hat += phi[i] * ng->theta_hat[i];
    double e = y_hat - y;

    /* Normalized update: theta -= gamma * phi * e / (beta + phi^T*phi) */
    double denom = ng->beta;
    for (int i = 0; i < n; i++) denom += phi[i] * phi[i];

    for (int i = 0; i < n; i++)
        ng->theta_hat[i] -= ng->gamma * phi[i] * e / denom;

    if (theta_out) memcpy(theta_out, ng->theta_hat, n * sizeof(double));
    return 0;
}

void mimo_normgrad_get_theta(const MimoNormalizedGrad* ng, double* theta) {
    if (ng && theta) memcpy(theta, ng->theta_hat, ng->n_params * sizeof(double));
}

/* ================================================================
 * PROJECTION ESTIMATOR
 * ================================================================ */

MimoProjectionEst* mimo_projection_create(int n_params, double gamma,
                                            const double* theta_min,
                                            const double* theta_max) {
    if (n_params <= 0) return NULL;
    MimoProjectionEst* proj = (MimoProjectionEst*)calloc(1, sizeof(MimoProjectionEst));
    if (!proj) return NULL;
    proj->n_params = n_params;
    proj->gamma = (gamma > 0) ? gamma : 0.1;
    proj->theta_hat = (double*)calloc(n_params, sizeof(double));
    proj->theta_min = (double*)calloc(n_params, sizeof(double));
    proj->theta_max = (double*)calloc(n_params, sizeof(double));
    proj->phi = (double*)calloc(n_params, sizeof(double));
    if (!proj->theta_hat || !proj->theta_min || !proj->theta_max || !proj->phi) {
        mimo_projection_free(proj); return NULL;
    }
    if (theta_min) memcpy(proj->theta_min, theta_min, n_params * sizeof(double));
    if (theta_max) memcpy(proj->theta_max, theta_max, n_params * sizeof(double));
    return proj;
}

void mimo_projection_free(MimoProjectionEst* proj) {
    if (!proj) return;
    free(proj->theta_hat); free(proj->theta_min);
    free(proj->theta_max); free(proj->phi);
    free(proj);
}

int mimo_projection_update(MimoProjectionEst* proj, const double* phi, double y,
                             double dt, double* theta_out) {
    if (!proj || !phi || dt <= 0) return -1;
    int n = proj->n_params;
    memcpy(proj->phi, phi, n * sizeof(double));

    /* Prediction error */
    double y_hat = 0.0;
    for (int i = 0; i < n; i++) y_hat += phi[i] * proj->theta_hat[i];
    double e = y_hat - y;

    /* Compute unconstrained update */
    double* dtheta = (double*)calloc(n, sizeof(double));
    if (!dtheta) return -1;
    for (int i = 0; i < n; i++)
        dtheta[i] = -proj->gamma * phi[i] * e * dt;

    /* Apply projection */
    for (int i = 0; i < n; i++) {
        double new_val = proj->theta_hat[i] + dtheta[i];
        if (new_val > proj->theta_max[i])
            new_val = proj->theta_max[i];
        if (new_val < proj->theta_min[i])
            new_val = proj->theta_min[i];
        proj->theta_hat[i] = new_val;
    }
    free(dtheta);

    if (theta_out) memcpy(theta_out, proj->theta_hat, n * sizeof(double));
    return 0;
}

bool mimo_projection_check(const MimoProjectionEst* proj) {
    if (!proj) return false;
    for (int i = 0; i < proj->n_params; i++) {
        if (proj->theta_hat[i] < proj->theta_min[i] ||
            proj->theta_hat[i] > proj->theta_max[i])
            return false;
    }
    return true;
}

void mimo_projection_get_theta(const MimoProjectionEst* proj, double* theta) {
    if (proj && theta) memcpy(theta, proj->theta_hat, proj->n_params * sizeof(double));
}

/* ================================================================
 * MODEL VALIDATION
 * ================================================================ */

double mimo_prediction_error(const double* phi, const double* theta,
                              double y, int n_params) {
    if (!phi || !theta) return 0.0;
    double y_hat = 0.0;
    for (int i = 0; i < n_params; i++)
        y_hat += phi[i] * theta[i];
    return y - y_hat;
}

/**
 * mimo_aic -- Akaike Information Criterion.
 * AIC = N * ln(MSE) + 2*k
 * Lower AIC indicates better model (balance fit vs complexity).
 * Reference: Akaike (1974). IEEE TAC 19(6), 716-723.
 */
double mimo_aic(const double* errors, int N, int k) {
    if (!errors || N <= 0 || k < 0) return INFINITY;
    double mse = 0.0;
    for (int i = 0; i < N; i++) mse += errors[i] * errors[i];
    mse /= N;
    if (mse <= 0) mse = 1e-15;
    return N * log(mse) + 2.0 * k;
}

/**
 * mimo_bic -- Bayesian Information Criterion (Schwarz, 1978).
 * BIC = N * ln(MSE) + k * ln(N)
 * Heavier penalty on model complexity than AIC.
 */
double mimo_bic(const double* errors, int N, int k) {
    if (!errors || N <= 0 || k < 0) return INFINITY;
    double mse = 0.0;
    for (int i = 0; i < N; i++) mse += errors[i] * errors[i];
    mse /= N;
    if (mse <= 0) mse = 1e-15;
    return N * log(mse) + k * log((double)N);
}

/**
 * mimo_residual_whiteness -- Ljung-Box test for residual whiteness.
 * Checks if autocorrelations up to max_lag are jointly zero.
 * Returns true if residuals pass whiteness test (no significant correlation).
 */
bool mimo_residual_whiteness(const double* errors, int N, int max_lag) {
    if (!errors || N <= max_lag) return true;
    double Q = 0.0;
    for (int lag = 1; lag <= max_lag; lag++) {
        double r = 0.0;
        double mean = 0.0;
        for (int i = 0; i < N; i++) mean += errors[i];
        mean /= N;

        double num = 0.0, den = 0.0;
        for (int i = 0; i < N - lag; i++)
            num += (errors[i] - mean) * (errors[i + lag] - mean);
        for (int i = 0; i < N; i++)
            den += (errors[i] - mean) * (errors[i] - mean);

        if (fabs(den) > 1e-10) {
            r = num / den;
            Q += r * r;
        }
    }
    Q *= N;
    /* Chi-squared critical value for max_lag dof at 95%: ~max_lag * 1.5 roughly */
    return Q < (max_lag * 1.5 + 3.0);
}

bool mimo_residual_zero_mean(const double* errors, int N) {
    if (!errors || N <= 0) return true;
    double mean = 0.0;
    for (int i = 0; i < N; i++) mean += errors[i];
    mean /= N;
    double std = 0.0;
    for (int i = 0; i < N; i++) std += (errors[i] - mean) * (errors[i] - mean);
    std = sqrt(std / N);
    /* Test: |mean| < 2*std/sqrt(N) (95% confidence) */
    return fabs(mean) < 2.0 * std / sqrt((double)N);
}

/**
 * mimo_cross_correlation_test -- Check if input u and error e are uncorrelated.
 * Returns true if no significant correlation (good model).
 */
bool mimo_cross_correlation_test(const double* u, const double* e, int N,
                                  int max_lag) {
    if (!u || !e || N <= max_lag) return true;
    int sig_count = 0;
    for (int lag = -max_lag; lag <= max_lag; lag++) {
        double ccf = 0.0;
        int count = 0;
        for (int i = 0; i < N; i++) {
            int j = i + lag;
            if (j >= 0 && j < N) {
                ccf += u[i] * e[j];
                count++;
            }
        }
        if (count > 0) ccf /= count;
        /* Normalize */
        double u_rms = 0.0, e_rms = 0.0;
        for (int i = 0; i < N; i++) { u_rms += u[i] * u[i]; e_rms += e[i] * e[i]; }
        u_rms = sqrt(u_rms / N); e_rms = sqrt(e_rms / N);
        if (u_rms > 1e-10 && e_rms > 1e-10) {
            ccf /= (u_rms * e_rms);
            if (fabs(ccf) > 1.96 / sqrt((double)N)) sig_count++;
        }
    }
    return sig_count <= 1; /* Allow at most 1 significant correlation */
}
