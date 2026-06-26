#ifndef MRAC_LYAPUNOV_H
#define MRAC_LYAPUNOV_H

/**
 * mrac_lyapunov.h — Lyapunov Stability Theory for MRAC (L4 Fundamental Laws)
 *
 * Lyapunov's direct method is the primary tool for proving stability of
 * adaptive systems. This header provides the mathematical infrastructure
 * for constructing Lyapunov functions and analyzing convergence.
 *
 * Key theorems implemented:
 *   1. Lyapunov stability theorem for LTI systems
 *   2. Barbalat's lemma for asymptotic convergence
 *   3. Kalman-Yakubovich-Popov (KYP) lemma for SPR analysis
 *   4. Persistency of Excitation condition
 *
 * Reference:
 *   - Khalil (2002), "Nonlinear Systems", Ch 4, 8
 *   - Ioannou & Sun (1996), Ch 3
 *   - Narendra & Annaswamy (1989), Ch 2
 */

#include "mrac_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L4: Lyapunov Stability — Direct Method
 *
 * Theorem (Lyapunov, 1892):
 *   If there exists a continuously differentiable function V(x) such that
 *   V(0) = 0, V(x) > 0 for all x != 0, and V_dot(x) <= 0, then x=0 is stable.
 *   If additionally V_dot(x) < 0 for all x != 0, then x=0 is asymptotically stable.
 * =================================================================== */

/**
 * @brief Evaluate quadratic Lyapunov function V(x) = x' P x.
 *
 * Requires P = P' > 0 (symmetric positive definite).
 *
 * @param x  State vector (size n)
 * @param P  Lyapunov matrix (n x n, row-major, symmetric PD)
 * @param n  State dimension
 * @return V(x) = x' P x.
 * Complexity: O(n^2).
 */
double mrac_lyapunov_eval(const double* x, const double* P, size_t n);

/**
 * @brief Evaluate Lyapunov derivative V_dot(x) = x' (A' P + P A) x.
 *
 * For the LTI system dx/dt = A x, the Lyapunov derivative is:
 *   V_dot(x) = x' (A' P + P A) x = -x' Q x  (since A' P + P A = -Q)
 *
 * If V_dot(x) < 0 for all x != 0, the system is asymptotically stable.
 *
 * @param x  State vector (size n)
 * @param A  System matrix (n x n)
 * @param P  Lyapunov matrix (n x n)
 * @param n  State dimension
 * @return V_dot(x).
 * Complexity: O(n^2) for matrix-vector products.
 */
double mrac_lyapunov_derivative(const double* x, const double* A,
                                 const double* P, size_t n);

/**
 * @brief Check if a matrix P is positive definite via Cholesky decomposition.
 *
 * Attempts Cholesky factorization P = L L'. If successful, P > 0.
 * If pivot <= 0 or factorization fails, P is not positive definite.
 *
 * @param P  Matrix (n x n, row-major)
 * @param n  Dimension
 * @return 1 if P > 0, 0 otherwise.
 * Complexity: O(n^3/6) for Cholesky.
 */
int mrac_is_positive_definite(const double* P, size_t n);

/**
 * @brief Verify Lyapunov stability conditions for a given (A, P, Q) triple.
 *
 * Checks:  (1) P = P' > 0
 *          (2) Q = Q' > 0
 *          (3) A' P + P A = -Q (within tolerance)
 *
 * If all three hold, the system dx/dt = A x is globally asymptotically stable.
 *
 * @param A      System matrix (n x n)
 * @param P      Candidate Lyapunov matrix (n x n)
 * @param Q      Candidate Q matrix (n x n)
 * @param n      Dimension
 * @param tol    Numerical tolerance for residual check
 * @return 1 if all conditions satisfied, 0 otherwise.
 * Complexity: O(n^3).
 */
int mrac_verify_lyapunov_triple(const double* A, const double* P,
                                 const double* Q, size_t n, double tol);

/* ===================================================================
 * L4: Barbalat's Lemma — Asymptotic Convergence in Adaptive Systems
 *
 * Lemma (Barbalat):
 *   If f(t) is uniformly continuous and lim_{t->inf} integral_0^t f(tau) d_tau
 *   exists and is finite, then lim_{t->inf} f(t) = 0.
 *
 * Application to MRAC:
 *   Since V(t) >= 0 and V_dot(t) <= 0, V(t) is bounded and converges.
 *   If V_ddot(t) is bounded, then V_dot(t) -> 0 by Barbalat's lemma,
 *   implying e(t) -> 0 as t -> infinity.
 * =================================================================== */

/**
 * @brief Check the Barbalat conditions for a Lyapunov function trajectory.
 *
 * Given arrays V[t] and V_dot[t] over time, verifies whether the conditions
 * for Barbalat's lemma are numerically satisfied:
 *   1. V[t] is non-increasing (V_dot <= 0)
 *   2. V[t] is bounded below
 *   3. V_dot[t] appears uniformly continuous (finite differences bounded)
 *
 * @param V         Array of Lyapunov function values (size n_pts)
 * @param V_dot     Array of Lyapunov derivatives (size n_pts)
 * @param n_pts     Number of time points
 * @param bound_tol Tolerance for boundedness check
 * @return 1 if Barbalat conditions appear satisfied, 0 otherwise.
 */
int mrac_check_barbalat(const double* V, const double* V_dot,
                          size_t n_pts, double bound_tol);

/**
 * @brief Compute Barbalat convergence indicator from tracking error history.
 *
 * Estimates whether lim_{t->inf} e(t) = 0 by checking if the integral
 * of e^2(t) is finite (i.e., e in L2) and e(t) is uniformly continuous.
 *
 * @param e_norm2  Array of squared-error-norm values (size n_pts)
 * @param n_pts    Number of time points
 * @param dt       Time step
 * @return MRAC_CONVERGENCE_* classification.
 */
mrac_convergence_t mrac_barblat_convergence(const double* e_norm2,
                                              size_t n_pts, double dt);

/* ===================================================================
 * L4: Kalman-Yakubovich-Popov (KYP) Lemma
 *
 * The KYP lemma establishes the equivalence between frequency-domain
 * SPR conditions and time-domain Lyapunov equations, enabling rigorous
 * stability proofs for output-feedback MRAC.
 *
 * Lemma (KYP): H(s) = C (sI - A)^{-1} B is SPR if and only if
 *   there exist P = P' > 0, L, W such that:
 *     A' P + P A = -L L' - epsilon P  (for some epsilon > 0)
 *     P B = C'
 *
 * For adaptive control, the key consequence is:
 *   e' P B u = e' C' u = e_o u  (the output error directly appears)
 * =================================================================== */

/**
 * @brief Test if a SISO transfer function is SPR using the KYP conditions.
 *
 * Checks the KYP equality constraints for the given (A, B, C) triple.
 *
 * @param A    System matrix (n x n)
 * @param B    Input vector (n x 1)
 * @param C    Output vector (1 x n)
 * @param n    State dimension
 * @param tol  Tolerance
 * @return 1 if SPR, 0 otherwise.
 * Complexity: O(n^3) for solving Lyapunov equation.
 */
int mrac_kyp_check_spr(const double* A, const double* B,
                         const double* C, size_t n, double tol);

/**
 * @brief Construct the Lyapunov matrix P from KYP conditions.
 *
 * For SPR systems, solve A' P + P A = -Q and verify P B = C'.
 *
 * @param A     System matrix (n x n)
 * @param B     Input vector (n x 1)
 * @param C     Output vector (1 x n)
 * @param n     State dimension
 * @param P_out Output P matrix (n x n, caller-allocated)
 * @return 0 on success, -1 if not SPR or computational failure.
 * Complexity: O(n^3).
 */
int mrac_kyp_construct_p(const double* A, const double* B,
                           const double* C, size_t n, double* P_out);

/* ===================================================================
 * L4: Persistency of Excitation (PE)
 *
 * A signal u(t) is persistently exciting of order n if there exist
 * alpha > 0, T > 0 such that for all t >= 0:
 *   integral_t^{t+T} phi(tau) phi(tau)' d_tau >= alpha I
 *
 * PE is the necessary and sufficient condition for exponential
 * parameter convergence in adaptive systems (Morgan & Narendra, 1977).
 * =================================================================== */

/**
 * @brief Check persistency of excitation over a window.
 *
 * Computes the Gramian matrix: G = sum_{k} phi_k phi_k' * dt
 * and checks if minimum eigenvalue lambda_min(G) >= alpha.
 *
 * @param phi      Regression vector history (n_pts x n_params, row-major)
 * @param n_pts    Number of time points in window
 * @param n_params Parameter dimension
 * @param dt       Time step
 * @param alpha    PE threshold
 * @return 1 if PE of order n_params is satisfied, 0 otherwise.
 * Complexity: O(n_pts * n_params^2).
 */
int mrac_check_pe(const double* phi, size_t n_pts, size_t n_params,
                   double dt, double alpha);

#ifdef __cplusplus
}
#endif

#endif /* MRAC_LYAPUNOV_H */