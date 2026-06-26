/**
 * mrac_adaptation_laws.c — Parameter Adaptation Law Implementations (L5 Algorithms)
 *
 * Each function in this file implements a distinct parameter adaptation
 * mechanism, from the classical MIT rule to advanced composite adaptation.
 * Every function embodies a unique design principle in adaptive control.
 *
 * Knowledge points (each function = one knowledge point):
 *   - mrac_mit_sensitivity: Sensitivity function filtering (MIT, 1960)
 *   - mrac_mit_update_scalar/vector: Gradient descent on tracking error
 *   - mrac_lyapunov_solve_p: Lyapunov equation via iterative solver
 *   - mrac_lyapunov_update_state: Lyapunov-based state-feedback MRAC
 *   - mrac_lyapunov_update_spr: SPR output-feedback Lyapunov MRAC
 *   - mrac_gradient_update_normalized: Normalized gradient (Ioannou & Sun)
 *   - mrac_rls_update: Recursive least squares with forgetting factor
 *   - mrac_composite_update: Combined direct + indirect adaptation
 *
 * Reference:
 *   - Astrom & Wittenmark (2013), "Adaptive Control", Ch 4-5
 *   - Ioannou & Sun (1996), "Robust Adaptive Control", Ch 4
 *   - Slotine & Li (1991), "Applied Nonlinear Control", Ch 8
 *   - Ljung & Soderstrom (1983), "Theory and Practice of Recursive Identification"
 */

#include "mrac_adaptation_laws.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Internal matrix/vector operations
 * =================================================================== */

static void mat_vec_mul(const double* A, const double* x, double* y,
                         size_t m, size_t n) {
    for (size_t i = 0; i < m; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum += A[i * n + j] * x[j];
        }
        y[i] = sum;
    }
}

static void vec_scale_add(double* y, const double* x, double alpha, size_t n) {
    for (size_t i = 0; i < n; i++) {
        y[i] += alpha * x[i];
    }
}

static double vec_dot(const double* a, const double* b, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}

/* ===================================================================
 * L5: MIT Rule — The Original Adaptive Mechanism
 *
 * Historical note: The MIT rule was developed at the MIT Instrumentation
 * Laboratory in the late 1950s for the Apollo program's adaptive autopilot.
 * It represents the first practical implementation of online parameter
 * adaptation.
 *
 * Limitation: No stability guarantees. The parameter update can diverge
 * if the adaptation gain gamma is too large or the plant has non-minimum
 * phase zeros. This was the motivation for Lyapunov-based redesign.
 * =================================================================== */

double mrac_mit_sensitivity(double* sens_filter_state, double r,
                              double a_p, double k_p, double dt) {
    if (!sens_filter_state) return 0.0;
    /* Sensitivity filter: d(s)/dt = -a_p * s + k_p * r
     * This is the gradient de/d(theta) for 1st order plant y = theta * k_p/(s+a_p) * r
     */
    double s_dot = -a_p * (*sens_filter_state) + k_p * r;
    *sens_filter_state += s_dot * dt;
    return *sens_filter_state;
}

void mrac_mit_update_scalar(double* theta, double gamma,
                              double e, double sensitivity, double dt) {
    if (!theta) return;
    /* d(theta)/dt = -gamma * e * sensitivity */
    if (gamma <= 0.0) return;
    *theta -= gamma * e * sensitivity * dt;
}

void mrac_mit_update_vector(double* theta, double gamma, double e,
                              const double* phi, size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0) return;
    for (size_t i = 0; i < n_params; i++) {
        theta[i] -= gamma * e * phi[i] * dt;
    }
}

/* ===================================================================
 * L5: Lyapunov Equation Solver
 *
 * Solves A'P + PA = -Q using iterative Smith method.
 * For production use, the Bartels-Stewart algorithm (LAPACK dtrsyl)
 * provides O(n^3) direct solution. Our iterative solver converges
 * when the spectral radius rho(A) < 1 (i.e., A is Hurwitz).
 * =================================================================== */

int mrac_lyapunov_solve_p(const double* A, double* P, size_t n) {
    if (!A || !P || n == 0) return -1;
    if (n == 1) {
        /* Scalar: a*p + p*a = -1 => 2ap = -1 => p = -1/(2a), a < 0 for Hurwitz */
        double a = A[0];
        if (a >= 0.0) return -1;  /* Not Hurwitz */
        P[0] = -0.5 / a;
        return 0;
    }

    /* Initialize P = I */
    memset(P, 0, n * n * sizeof(double));
    for (size_t i = 0; i < n; i++) P[i * n + i] = 1.0;

    /* Iterative Smith method */
    double* R = (double*) calloc(n * n, sizeof(double));
    double* AP = (double*) calloc(n * n, sizeof(double));
    if (!R || !AP) { free(R); free(AP); return -1; }

    for (int iter = 0; iter < 2000; iter++) {
        /* Compute residual R = A'P + PA + I */
        /* R[i,j] = sum_k(A[k,i]*P[k,j]) + sum_k(P[i,k]*A[k,j]) + delta[i,j] */
        double max_r = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double sum = 0.0;
                for (size_t k = 0; k < n; k++) {
                    sum += A[k * n + i] * P[k * n + j];  /* A'P */
                    sum += P[i * n + k] * A[k * n + j];  /* PA */
                }
                sum += (i == j) ? 1.0 : 0.0;  /* + I */
                R[i * n + j] = sum;
                double abs_sum = fabs(sum);
                if (abs_sum > max_r) max_r = abs_sum;
            }
        }

        if (max_r < 1e-12) break;

        /* Update P = P - alpha * R (with relaxation) */
        double alpha = 0.5;
        for (size_t i = 0; i < n * n; i++) {
            P[i] -= alpha * R[i];
        }

        /* Ensure symmetry */
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                double avg = (P[i * n + j] + P[j * n + i]) / 2.0;
                P[i * n + j] = avg;
                P[j * n + i] = avg;
            }
        }
    }

    free(R); free(AP);
    return 0;
}

/* ===================================================================
 * L5: Lyapunov-based State Feedback MRAC
 *
 * For the state-feedback MRAC with matching conditions satisfied:
 *
 *   Plant:    dx_p/dt = A_p x_p + B_p u
 *   Reference: dx_m/dt = A_m x_m + B_m r
 *   Control:  u = -K_hat x_p + L_hat r
 *   Error:    e = x_p - x_m
 *
 * Lyapunov function:
 *   V = e' P e + trace( K_tilde' Gamma^{-1} K_tilde + L_tilde' Gamma^{-1} L_tilde )
 *
 * where A_m' P + P A_m = -Q (Q > 0).
 *
 * Adaptation laws:
 *   dK_hat/dt =  Gamma * B_m' P e * x_p'
 *   dL_hat/dt = -Gamma * B_m' P e * r'
 *
 * This guarantees V_dot = -e' Q e <= 0, proving:
 *   (a) e, K_tilde, L_tilde are bounded
 *   (b) e converges to 0 as t -> infinity (by Barbalat's lemma)
 * =================================================================== */

void mrac_lyapunov_update_state(mrac_control_law_t* law,
                                 const mrac_adaptation_gains_t* gains,
                                 const double* e, const double* x_p,
                                 const double* r, const double* B_m,
                                 const double* P, double dt) {
    if (!law || !gains || !e || !x_p || !r || !B_m || !P) return;
    size_t n = law->n;
    size_t m = law->m;
    if (n == 0 || m == 0) return;

    double gamma = gains->gamma_scalar;

    /* Compute B_m' P e (size m) */
    double* P_e = (double*) calloc(n, sizeof(double));
    double* BmT_Pe = (double*) calloc(m, sizeof(double));

    if (!P_e || !BmT_Pe) { free(P_e); free(BmT_Pe); return; }

    /* P_e = P * e */
    mat_vec_mul(P, e, P_e, n, n);

    /* BmT_Pe = B_m' * P_e */
    for (size_t i = 0; i < m; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum += B_m[j * m + i] * P_e[j];  /* B_m is n×m, so B_m' is m×n */
        }
        BmT_Pe[i] = sum;
    }

    /* Update K_hat (m×n): dK = gamma * (BmT_Pe) * x_p' */
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            law->K_hat[i * n + j] += gamma * BmT_Pe[i] * x_p[j] * dt;
        }
    }

    /* Update L_hat (m×m): dL = -gamma * (BmT_Pe) * r' */
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++) {
            law->L_hat[i * m + j] -= gamma * BmT_Pe[i] * r[j] * dt;
        }
    }

    free(P_e); free(BmT_Pe);
}

/* ===================================================================
 * L5: SPR Lyapunov MRAC (Simplified Output Feedback)
 *
 * When the reference model is SPR, the Lyapunov design reduces to:
 *   d(theta_hat)/dt = -gamma * phi * e_o
 *
 * This is the simplest provably-stable MRAC and is widely used in
 * practice for systems with relative degree 1.
 *
 * The SPR condition ensures that the Lyapunov function
 *   V = e_o^2 / 2 + theta_tilde' Gamma^{-1} theta_tilde / 2
 * has negative semidefinite derivative.
 * =================================================================== */

void mrac_lyapunov_update_spr(double* theta_hat, const double* phi,
                               double e_o, double gamma, size_t n_params,
                               double dt) {
    if (!theta_hat || !phi || n_params == 0) return;
    if (gamma <= 0.0) return;
    for (size_t i = 0; i < n_params; i++) {
        theta_hat[i] -= gamma * phi[i] * e_o * dt;
    }
}

/* ===================================================================
 * L5: Normalized Gradient Descent
 *
 * d(theta)/dt = -gamma * e * phi / (1 + phi'*phi)
 *
 * The normalization ensures bounded parameter trajectories even when
 * the regressor phi is not persistently exciting. This is a key
 * robustness mechanism for practical implementations.
 *
 * Theorem (Ioannou & Sun, 1996): With normalization m^2 = 1 + ||phi||^2:
 *   - phi/m is bounded
 *   - d(theta)/dt is bounded
 *   - e/m is bounded
 * =================================================================== */

void mrac_gradient_update_normalized(double* theta, const double* phi,
                                      double e, double gamma,
                                      size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0) return;

    /* Compute normalization factor m^2 = 1 + phi'*phi */
    double m2 = 1.0 + vec_dot(phi, phi, n_params);
    if (m2 < 1.0) m2 = 1.0;  /* Safety */

    double step = -gamma * e * dt / m2;
    vec_scale_add(theta, phi, step, n_params);
}

/* ===================================================================
 * L5: Recursive Least Squares (RLS) with Forgetting Factor
 *
 * RLS minimizes the cumulative weighted squared error:
 *   J(t) = sum_{k=0}^t lambda^{t-k} * e^2(k)
 *
 * The covariance matrix P tracks the inverse information matrix.
 * Forgetting factor lambda < 1 allows tracking of time-varying parameters.
 * When lambda = 1, we get standard (non-forgetting) RLS.
 *
 * Update equations (discrete-time, continuous approximation):
 *   d(theta)/dt = P * phi * e  (P already accounts for normalization)
 *   d(P)/dt = lambda*P - P * phi * phi' * P  (Riccati equation for P)
 *
 * Complexity: O(n_params^2) due to the rank-1 covariance update.
 * =================================================================== */

void mrac_rls_update(double* theta, double* P, const double* phi,
                      double e, double lambda, size_t n_params, double dt) {
    if (!theta || !P || !phi || n_params == 0) return;
    if (lambda < 0.0 || lambda > 1.0) return;

    /* P_phi = P * phi */
    double* P_phi = (double*) calloc(n_params, sizeof(double));
    if (!P_phi) return;

    mat_vec_mul(P, phi, P_phi, n_params, n_params);

    /* Denominator: m2 = 1 + phi' * P * phi */
    double denom = 1.0 + vec_dot(phi, P_phi, n_params);

    /* theta update: d(theta)/dt = P * phi * e / denom */
    double step = e * dt / denom;
    vec_scale_add(theta, P_phi, step, n_params);

    /* P update: d(P)/dt = lambda*P - (P*phi)*(P*phi)' / denom
     * This is the continuous-time Riccati equation for the covariance */
    for (size_t i = 0; i < n_params; i++) {
        for (size_t j = 0; j < n_params; j++) {
            double dp = lambda * P[i * n_params + j]
                        - P_phi[i] * P_phi[j] / denom;
            P[i * n_params + j] += dp * dt;
        }
    }

    free(P_phi);
}

/* ===================================================================
 * L5: Composite Adaptation
 *
 * Composite adaptation (Slotine & Li, 1991) uses both:
 *   - Direct tracking error: e = x_p - x_m
 *   - Indirect prediction error: epsilon = theta_hat' * phi_pred - y_pred
 *
 * This yields faster parameter convergence than pure direct or indirect
 * methods alone. The key insight is that prediction error provides
 * additional information about parameter accuracy beyond what tracking
 * error alone reveals.
 *
 * d(theta)/dt = -Gamma * (phi * e + alpha * phi_pred * epsilon)
 * =================================================================== */

void mrac_composite_update(double* theta, const double* phi, double e,
                            const double* phi_pred, double epsilon,
                            double gamma, double alpha,
                            size_t n_params, double dt) {
    if (!theta || !phi || !phi_pred || n_params == 0) return;
    if (gamma <= 0.0 || alpha < 0.0) return;

    /* Combined gradient: grad = phi*e + alpha*phi_pred*epsilon */
    double* grad = (double*) calloc(n_params, sizeof(double));
    if (!grad) return;

    for (size_t i = 0; i < n_params; i++) {
        grad[i] = phi[i] * e + alpha * phi_pred[i] * epsilon;
        theta[i] -= gamma * grad[i] * dt;
    }

    free(grad);
}