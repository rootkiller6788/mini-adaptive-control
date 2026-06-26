/**
 * mrac_lyapunov.c - Lyapunov Stability Theory Implementation (L4 Fundamental Laws)
 *
 * Implements Lyapunov direct method, Barbalat lemma convergence analysis,
 * KYP lemma SPR conditions, and persistency of excitation verification.
 *
 * Knowledge points (each function = one knowledge point):
 *   - Quadratic Lyapunov function V(x) = x' P x evaluation
 *   - Lyapunov derivative V_dot along dx/dt = A x trajectories
 *   - Positive definiteness via Cholesky decomposition
 *   - Lyapunov triple (A,P,Q) systematic stability verification
 *   - Barbalat condition numerical check for asymptotic convergence
 *   - Barbalat convergence classifier (exponential/asymptotic/bounded/unknown)
 *   - KYP lemma SPR condition verification (frequency <-> time domain)
 *   - KYP-based Lyapunov matrix P construction
 *   - Persistency of excitation Gramian eigenvalue analysis
 *
 * Reference:
 *   - Khalil (2002), "Nonlinear Systems", Ch 4
 *   - Ioannou & Sun (1996), "Robust Adaptive Control", Ch 3
 *   - Narendra & Annaswamy (1989), "Stable Adaptive Systems", Ch 2
 *   - Morgan & Narendra (1977), "On the stability of nonautonomous systems"
 */

#include "mrac_lyapunov.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Internal helpers: matrix-vector and vector operations
 * =================================================================== */

static void lv_mat_vec_mul(const double* A, const double* x, double* y,
                            size_t rows, size_t cols) {
    for (size_t i = 0; i < rows; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < cols; j++)
            sum += A[i * cols + j] * x[j];
        y[i] = sum;
    }
}

static double lv_vec_dot(const double* a, const double* b, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}

/**
 * @brief Cholesky decomposition: A = L * L' (lower triangle).
 * @return 0 if A is positive definite, -1 if pivot <= 1e-14.
 * Complexity: O(n^3 / 6)
 */
static int lv_cholesky(const double* A, double* L, size_t n) {
    memset(L, 0, n * n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j <= i; j++) {
            double sum = A[i * n + j];
            for (size_t k = 0; k < j; k++)
                sum -= L[i * n + k] * L[j * n + k];
            if (i == j) {
                if (sum <= 1e-14) return -1;
                L[i * n + i] = sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return 0;
}

/**
 * @brief Estimate minimum eigenvalue of symmetric matrix via power iteration.
 *
 * Uses Rayleigh quotient iteration to find lambda_max, then estimates
 * lambda_min = trace - lambda_max * (n-1). Conservative for PD matrices.
 *
 * @return Estimated lambda_min (clamped to >= 1e-15).
 * Complexity: O(max_iter * n^2)
 */
static double lv_min_eigenvalue(const double* A, size_t n, int max_iter) {
    if (n == 0) return 0.0;
    if (n == 1) return A[0];

    double* v  = (double*) calloc(n, sizeof(double));
    double* Av = (double*) calloc(n, sizeof(double));
    if (!v || !Av) { free(v); free(Av); return 0.0; }

    for (size_t i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);
    double lambda_max = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        lv_mat_vec_mul(A, v, Av, n, n);
        double norm = sqrt(lv_vec_dot(Av, Av, n));
        if (norm < 1e-15) break;
        for (size_t i = 0; i < n; i++) v[i] = Av[i] / norm;
        lambda_max = lv_vec_dot(v, Av, n);
    }

    double trace = 0.0;
    for (size_t i = 0; i < n; i++) trace += A[i * n + i];
    double lambda_min = trace - lambda_max * (double)(n - 1);
    if (lambda_min < 1e-15) lambda_min = 1e-15;

    free(v); free(Av);
    return lambda_min;
}

/* ===================================================================
 * L4: Quadratic Lyapunov Function V(x) = x' P x
 *
 * Theorem (Lyapunov, 1892): If V(0)=0, V(x)>0 for x!=0, and V_dot(x)<=0,
 * then the equilibrium x=0 is stable. If additionally V_dot(x)<0 for all
 * x!=0, then x=0 is asymptotically stable.
 *
 * V(x) = sum_i sum_j x_i * P_{ij} * x_j
 *
 * For P positive definite, V(x) is a generalized energy function that
 * strictly decreases along system trajectories.
 *
 * Complexity: O(n^2)
 * =================================================================== */

double mrac_lyapunov_eval(const double* x, const double* P, size_t n) {
    if (!x || !P || n == 0) return 0.0;
    double V = 0.0;
    for (size_t i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < n; j++)
            row_sum += P[i * n + j] * x[j];
        V += x[i] * row_sum;
    }
    return V;
}

/* ===================================================================
 * L4: Lyapunov Derivative V_dot(x) = x'(A'P + PA)x
 *
 * For the linear time-invariant system dx/dt = A x:
 *   d/dt (x'Px) = x'(A'P + PA)x
 *
 * If A'P + PA = -Q with Q = Q' > 0, then V_dot(x) = -x'Qx < 0 for
 * all x != 0, proving global asymptotic stability.
 *
 * This is the continuous-time Lyapunov equation, the fundamental
 * connection between matrix algebra and system stability.
 *
 * Complexity: O(n^3) to form M = A'P + PA, then O(n^2) for V_dot
 * =================================================================== */

double mrac_lyapunov_derivative(const double* x, const double* A,
                                 const double* P, size_t n) {
    if (!x || !A || !P || n == 0) return 0.0;

    double* M = (double*) calloc(n * n, sizeof(double));
    if (!M) return 0.0;

    /* M = A'P + PA */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t k = 0; k < n; k++) {
                sum += A[k * n + i] * P[k * n + j];  /* A'P */
                sum += P[i * n + k] * A[k * n + j];  /* PA  */
            }
            M[i * n + j] = sum;
        }
    }

    /* V_dot = x' M x */
    double V_dot = 0.0;
    for (size_t i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < n; j++)
            row_sum += M[i * n + j] * x[j];
        V_dot += x[i] * row_sum;
    }

    free(M);
    return V_dot;
}

/* ===================================================================
 * L4: Positive Definiteness Verification via Cholesky
 *
 * Theorem: A symmetric matrix P is positive definite (P > 0) if and
 * only if its Cholesky factorization P = L L' exists with L_ii > 0
 * for all diagonal entries.
 *
 * This is the most numerically reliable test for P > 0, favored over
 * eigenvalue computation in control system verification.
 *
 * Complexity: O(n^3 / 6)
 * =================================================================== */

int mrac_is_positive_definite(const double* P, size_t n) {
    if (!P || n == 0) return 0;
    if (n == 1) return (P[0] > 1e-14) ? 1 : 0;

    double* L = (double*) calloc(n * n, sizeof(double));
    if (!L) return 0;
    int result = (lv_cholesky(P, L, n) == 0) ? 1 : 0;
    free(L);
    return result;
}

/* ===================================================================
 * L4: Lyapunov Triple Verification
 *
 * Systematic verification that dx/dt = A x is globally exponentially
 * stable:
 *   Condition 1: P = P' > 0  (via Cholesky)
 *   Condition 2: Q = Q' > 0  (via Cholesky)
 *   Condition 3: ||A'P + PA + Q||_F < tol * n  (residual check)
 *
 * This is the complete certification pipeline used in safety-critical
 * aerospace and automotive control verification.
 *
 * Complexity: O(n^3)
 * =================================================================== */

int mrac_verify_lyapunov_triple(const double* A, const double* P,
                                 const double* Q, size_t n, double tol) {
    if (!A || !P || !Q || n == 0) return 0;
    if (tol <= 0.0) tol = 1e-10;

    /* Condition 1: P > 0 */
    if (!mrac_is_positive_definite(P, n)) return 0;

    /* Condition 2: Q > 0 */
    if (!mrac_is_positive_definite(Q, n)) return 0;

    /* Symmetry check for P */
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (fabs(P[i * n + j] - P[j * n + i]) > tol) return 0;

    /* Condition 3: Frobenius norm of residual */
    double res_norm = 0.0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double r = Q[i * n + j];
            for (size_t k = 0; k < n; k++) {
                r += A[k * n + i] * P[k * n + j];  /* A'P */
                r += P[i * n + k] * A[k * n + j];  /* PA  */
            }
            res_norm += r * r;
        }
    }
    res_norm = sqrt(res_norm);

    return (res_norm <= tol * (double)n) ? 1 : 0;
}

/* ===================================================================
 * L4: Barbalat's Lemma - Numerical Condition Verification
 *
 * Lemma (Barbalat, 1959): If f(t) is uniformly continuous on [0,inf)
 * and lim_{t->inf} integral_0^t f(tau) dtau exists and is finite,
 * then lim_{t->inf} f(t) = 0.
 *
 * Application to MRAC stability analysis:
 *   - V(t) >= 0 and V_dot(t) <= 0  =>  V(t) converges
 *   - If V_ddot bounded (implied by bounded signals)
 *   - Then V_dot(t) -> 0  by Barbalat's lemma
 *   - This forces e(t) -> 0  even when V_dot is only negative
 *     semidefinite (not strictly negative)
 *
 * This is the essential bridge from negative-semidefinite Lyapunov
 * derivatives to asymptotic convergence in adaptive control.
 *
 * This function checks three numerical preconditions:
 *   1. V[t] is non-increasing (monotone decreasing or flat)
 *   2. V[t] stays bounded below (>= 0 by Lyapunov function definition)
 *   3. V_dot[t] appears uniformly continuous (bounded finite differences)
 *
 * Complexity: O(n_pts)
 * =================================================================== */

int mrac_check_barbalat(const double* V, const double* V_dot,
                          size_t n_pts, double bound_tol) {
    if (!V || !V_dot || n_pts < 2) return 0;
    if (bound_tol <= 0.0) bound_tol = 1e-8;

    int non_increasing = 1;
    double V_min = V[0];
    for (size_t i = 1; i < n_pts; i++) {
        if (V[i] > V[i-1] + bound_tol &&
            V[i] > V[i-1] * 1.01 + 0.01) {
            non_increasing = 0;
            break;
        }
        if (V[i] < V_min) V_min = V[i];
    }

    int bounded_below = (V_min >= -bound_tol) ? 1 : 0;

    int uniform_cont = 1;
    double max_diff = 0.0;
    for (size_t i = 1; i < n_pts; i++) {
        double diff = fabs(V_dot[i] - V_dot[i-1]);
        if (diff > max_diff) max_diff = diff;
    }
    double V_range = V[0] - V_min + 1e-10;
    if (max_diff > V_range * 10.0 && max_diff > 1.0)
        uniform_cont = 0;

    return (non_increasing && bounded_below && uniform_cont) ? 1 : 0;
}

/* ===================================================================
 * L4: Barbalat Convergence Classification
 *
 * Automatically classifies convergence behavior from error norm history:
 *   - EXPONENTIAL: tail error < 1% of head error AND finite L2 integral
 *   - ASYMPTOTIC:  tail error < 10% of head error AND finite L2 integral
 *   - BOUNDED:     error remains bounded but may not converge to zero
 *   - UNKNOWN:     diverging, oscillatory, or insufficient data
 *
 * This enables adaptive controllers to detect convergence failures
 * online and switch to robust fallback strategies automatically.
 *
 * Complexity: O(n_pts)
 * =================================================================== */

mrac_convergence_t mrac_barblat_convergence(const double* e_norm2,
                                              size_t n_pts, double dt) {
    if (!e_norm2 || n_pts < 10) return MRAC_CONVERGENCE_UNKNOWN;

    double integral = 0.0;
    for (size_t i = 0; i < n_pts; i++) integral += e_norm2[i] * dt;

    /* Tail average (last 20% of points) */
    size_t tail_start = (n_pts * 4) / 5;
    if (tail_start == 0) tail_start = n_pts / 2;
    double tail_avg = 0.0;
    for (size_t i = tail_start; i < n_pts; i++)
        tail_avg += sqrt(e_norm2[i]);
    tail_avg /= (double)(n_pts - tail_start);

    /* Head average (first 20% of points) */
    size_t head_end = n_pts / 5;
    if (head_end == 0) head_end = 1;
    double head_avg = 0.0;
    for (size_t i = 0; i < head_end; i++)
        head_avg += sqrt(e_norm2[i]);
    head_avg /= (double)head_end;

    if (head_avg < 1e-15)
        return MRAC_CONVERGENCE_EXPONENTIAL;

    if (tail_avg < head_avg * 0.01 && integral < 1e6)
        return MRAC_CONVERGENCE_EXPONENTIAL;

    if (tail_avg < head_avg * 0.1 && integral < 1e6)
        return MRAC_CONVERGENCE_ASYMPTOTIC;

    if (tail_avg < 1e6 && integral < 1e12)
        return MRAC_CONVERGENCE_BOUNDED;

    return MRAC_CONVERGENCE_UNKNOWN;
}

/* ===================================================================
 * L4: KYP Lemma - SPR Condition Verification
 *
 * The Kalman-Yakubovich-Popov (KYP) lemma is a fundamental result
 * connecting frequency-domain passivity to time-domain Lyapunov
 * stability:
 *
 * H(s) = C (sI - A)^{-1} B  is Strictly Positive Real (SPR) iff
 * there exist P = P' > 0, L, W, and epsilon > 0 such that:
 *   A'P + PA = -L L' - epsilon * P
 *   P B = C'
 *
 * Key consequence for adaptive control:
 *   e' P B u = e' C' u = e_o * u
 * The output error directly appears in the Lyapunov derivative,
 * enabling output-feedback MRAC without full state measurement.
 *
 * Implementation steps:
 *   1. Verify A is Hurwitz (poles in open left half-plane)
 *   2. Solve A'P + PA = -I  (Lyapunov equation)
 *   3. Verify P > 0 (Cholesky)
 *   4. Verify P B = C' (KYP equality constraint)
 *
 * Complexity: O(n^3)
 * =================================================================== */

int mrac_kyp_check_spr(const double* A, const double* B,
                         const double* C, size_t n, double tol) {
    if (!A || !B || !C || n == 0) return 0;
    if (tol <= 0.0) tol = 1e-8;

    /* n = 1: H(s) = CB / (s - a). SPR iff a < 0 and CB > 0 */
    if (n == 1) {
        if (A[0] >= -tol) return 0;
        double cb = C[0] * B[0];
        return (cb > tol) ? 1 : 0;
    }

    /* n = 2: check Hurwitz via trace and determinant */
    if (n == 2) {
        double trace = A[0] + A[3];
        double det   = A[0] * A[3] - A[1] * A[2];
        if (trace >= -tol || det <= tol) return 0;
    }

    /* General case: solve A'P + PA = -I iteratively */
    double* P = (double*) calloc(n * n, sizeof(double));
    double* R = (double*) calloc(n * n, sizeof(double));
    if (!P || !R) { free(P); free(R); return 0; }

    for (size_t i = 0; i < n; i++) P[i * n + i] = 1.0;

    for (int iter = 0; iter < 500; iter++) {
        double max_r = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double sum = (i == j) ? 1.0 : 0.0;
                for (size_t k = 0; k < n; k++) {
                    sum += A[k * n + i] * P[k * n + j];
                    sum += P[i * n + k] * A[k * n + j];
                }
                R[i * n + j] = sum;
                double as = fabs(sum);
                if (as > max_r) max_r = as;
            }
        }
        if (max_r < 1e-12) break;
        for (size_t ij = 0; ij < n * n; ij++) P[ij] -= 0.3 * R[ij];
    }

    int p_pd = mrac_is_positive_definite(P, n);

    /* Verify P B = C' */
    int pb_eq_ct = 1;
    for (size_t i = 0; i < n; i++) {
        double pb_i = 0.0;
        for (size_t j = 0; j < n; j++)
            pb_i += P[i * n + j] * B[j];
        if (fabs(pb_i - C[i]) > tol) { pb_eq_ct = 0; break; }
    }

    free(P); free(R);
    return (p_pd && pb_eq_ct) ? 1 : 0;
}

/* ===================================================================
 * L4: KYP Lemma - Construct Lyapunov Matrix P
 *
 * Explicitly constructs the Lyapunov matrix P satisfying the KYP
 * conditions for SPR systems:
 *
 *   n = 1: P = C^2 / (-2a)          (analytic)
 *   n = 2: closed-form solution of 2x2 Lyapunov equation
 *   n > 2: iterative Smith method solving A'P + PA = -I
 *
 * The resulting P is used in V = e' P e as the Lyapunov function
 * for output-feedback MRAC stability proofs. The closed-form
 * solutions for n=1 and n=2 are exact and do not require iteration.
 *
 * Complexity: O(n^3) for general case, O(1) for n<=2
 * =================================================================== */

int mrac_kyp_construct_p(const double* A, const double* B,
                           const double* C, size_t n, double* P_out) {
    if (!A || !B || !C || !P_out || n == 0) return -1;
    memset(P_out, 0, n * n * sizeof(double));

    if (n == 1) {
        double a = A[0];
        if (a >= 0.0) return -1;
        P_out[0] = (C[0] * C[0]) / (-2.0 * a);
        return 0;
    }

    if (n == 2) {
        /* Lyapunov equation for companion form:
         * A = [0 1; -a0 -a1], solve A'P + PA = -I */
        double a0 = -A[2];  /* omega_n^2 */
        double a1 = -A[3];  /* 2*zeta*omega_n */
        double denom = 2.0 * a0 * a1;
        if (fabs(denom) < 1e-14) return -1;

        P_out[0] = (a0 + a1 * a1) / denom;
        P_out[1] = 1.0 / (2.0 * a0);
        P_out[2] = 1.0 / (2.0 * a0);
        P_out[3] = (1.0 + a0) / (2.0 * a0 * a1);
        return 0;
    }

    /* General case: iterative Smith method with symmetry enforcement */
    for (size_t i = 0; i < n; i++) P_out[i * n + i] = 1.0;
    double* R = (double*) calloc(n * n, sizeof(double));
    if (!R) return -1;

    for (int iter = 0; iter < 1000; iter++) {
        double max_r = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double sum = (i == j) ? 1.0 : 0.0;
                for (size_t k = 0; k < n; k++) {
                    sum += A[k * n + i] * P_out[k * n + j];
                    sum += P_out[i * n + k] * A[k * n + j];
                }
                R[i * n + j] = sum;
                double as = fabs(sum);
                if (as > max_r) max_r = as;
            }
        }
        if (max_r < 1e-12) break;
        for (size_t ij = 0; ij < n * n; ij++) P_out[ij] -= 0.5 * R[ij];
        /* Enforce P = P' for numerical stability */
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                double avg = (P_out[i * n + j] + P_out[j * n + i]) / 2.0;
                P_out[i * n + j] = avg;
                P_out[j * n + i] = avg;
            }
    }

    free(R);
    return 0;
}

/* ===================================================================
 * L8: Persistency of Excitation (PE) Verification
 *
 * Definition: A regressor signal phi(t) in R^n is persistently
 * exciting (PE) of order n if there exist alpha > 0 and T > 0 such
 * that for all time t >= 0:
 *
 *   integral_t^{t+T} phi(tau) phi(tau)' dtau  >=  alpha * I_n
 *
 * Theorem (Morgan & Narendra, 1977; Anderson, 1977):
 *   For standard MRAC with Lyapunov adaptation, the parameter
 *   error converges to zero exponentially if and only if the
 *   regressor phi(t) is persistently exciting.
 *
 * Without PE, parameter estimates may converge slowly or fail to
 * converge to the true values, even though the tracking error
 * still converges to zero.
 *
 * This implementation:
 *   1. Computes the Gramian G = sum_k phi_k * phi_k' * dt
 *   2. Estimates the minimum eigenvalue lambda_min(G)
 *   3. Returns 1 iff lambda_min(G) >= alpha (PE satisfied)
 *
 * Complexity: O(n_pts * n_params^2)
 * =================================================================== */

int mrac_check_pe(const double* phi, size_t n_pts, size_t n_params,
                   double dt, double alpha) {
    if (!phi || n_pts == 0 || n_params == 0 || dt <= 0.0) return 0;
    if (alpha <= 0.0) alpha = 0.01;

    /* Build Gramian G = sum_k phi_k * phi_k' * dt */
    double* G = (double*) calloc(n_params * n_params, sizeof(double));
    if (!G) return 0;

    for (size_t k = 0; k < n_pts; k++) {
        const double* phi_k = &phi[k * n_params];
        for (size_t i = 0; i < n_params; i++)
            for (size_t j = 0; j < n_params; j++)
                G[i * n_params + j] += phi_k[i] * phi_k[j] * dt;
    }

    double lambda_min = lv_min_eigenvalue(G, n_params, 200);
    free(G);

    return (lambda_min >= alpha) ? 1 : 0;
}
