/**
 * @file stability.h
 * @brief Stability analysis for gain-scheduled systems
 *
 * Provides algorithms for frozen-time stability verification,
 * quadratic stability of LPV systems via Lyapunov equations,
 * and parameter-dependent Lyapunov function computation.
 *
 * L4: Fundamental theorems governing stability of gain-scheduled systems
 * L8: Advanced topics including parameter-dependent Lyapunov functions
 *
 * Key Theorems:
 *   1. Frozen-time stability theorem (slow variation):
 *      If A(theta) is Hurwitz for all theta and ||dtheta/dt|| < epsilon,
 *      then the LPV system is exponentially stable for sufficiently
 *      small epsilon. (Shamma & Athans, 1990)
 *
 *   2. Quadratic stability theorem:
 *      If there exists P = P^T > 0 such that
 *        A(theta)^T P + P A(theta) < 0  for all theta in Theta,
 *      then the LPV system is globally exponentially stable
 *      for arbitrary time variation of theta. (Becker & Packard, 1994)
 *
 * Reference:
 *   Shamma & Athans, "Guaranteed Properties of Gain Scheduled
 *     Control for Nonlinear Plants" (1990), IEEE TAC
 *   Becker & Packard, "Robust Performance of Linear Parametrically
 *     Varying Systems Using Parametrically-Dependent Linear Feedback"
 *     (1994), Systems & Control Letters
 */

#ifndef STABILITY_H
#define STABILITY_H

#include "gain_schedule.h"
#include "lpv_system.h"

/**
 * @brief Lyapunov equation solver result
 */
typedef struct {
    double P[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];  /* Solution P */
    int    is_positive_definite;   /* 1 if P > 0 */
    double min_eigenvalue;        /* lambda_min(P) */
    double max_eigenvalue;        /* lambda_max(P) */
    double condition_number;      /* cond(P) */
    int    converged;             /* 1 if solver converged */
} lyapunov_result_t;

/**
 * @brief Frozen-time stability result
 */
typedef struct {
    int    is_stable;             /* 1 if A is Hurwitz at this theta */
    double spectral_abscissa;     /* max(Re(lambda_i(A))) */
    double stability_margin;      /* -spectral_abscissa */
    double eigenvalues[GS_MAX_STATE_DIM * 2];  /* complex: real, imag pairs */
    int    n_eigenvalues;
} frozen_stability_t;

/**
 * @brief Quadratic stability analysis result for LPV
 */
typedef struct {
    int    is_quadratically_stable;   /* 1 if common P exists */
    double P[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];  /* Common Lyapunov matrix */
    double decay_rate;               /* max eigenvalue of A_i^T P + P A_i */
    int    vertices_checked;
    int    all_stable;
} quadratic_stability_t;

/* ©¤©¤©¤©¤ L4: Fundamental Stability Theorems (Verification) ©¤©¤©¤©¤ */

/**
 * Check frozen-time stability: compute eigenvalues of A(theta)
 * and verify max(Re(lambda)) < -margin.
 *
 * L4: Frozen-time stability is a necessary (but not sufficient)
 *     condition for true stability of the LPV system. This function
 *     verifies that each local linearization is stable.
 *
 * Complexity: O(nx^3) for eigenvalue computation (QR algorithm)
 */
int check_frozen_stability(const double *A, int nx, double margin,
                           frozen_stability_t *result);

/**
 * Check frozen-time stability at ALL grid points of a gain schedule.
 *
 * L4: Comprehensive stability audit ¡ª the gain-scheduled system
 *     cannot be stable unless all frozen-time linearizations are stable.
 */
int check_schedule_frozen_stability(const gs_gain_schedule_t *gs,
                                    frozen_stability_t *results);

/**
 * Solve the continuous-time Lyapunov equation:
 *   A^T P + P A = -Q
 *
 * L4: The Lyapunov equation is central to stability analysis.
 *     If A is Hurwitz and Q > 0, then there exists a unique P > 0.
 *     Uses the Bartels-Stewart algorithm via Schur decomposition
 *     and back-substitution.
 *
 * Reference: Bartels & Stewart, "Solution of the Matrix Equation
 *   AX + XB = C" (1972), Comm. ACM
 *
 * Complexity: O(nx^3)
 */
int solve_lyapunov_continuous(const double *A, const double *Q, int nx,
                              lyapunov_result_t *result);

/**
 * Compute the decay rate bound for quadratic stability.
 *
 * L4: For A^T P + P A <= -2*alpha*P, the system decays at rate alpha.
 *     This function computes the best achievable decay rate.
 *
 * Complexity: O(nx^3)
 */
int compute_decay_rate(const double *A, int nx, double *alpha);

/**
 * Verify quadratic stability of an LPV system.
 *
 * L4: Attempts to find a single matrix P = P^T > 0 satisfying
 *     A_i^T P + P A_i < 0 for all vertex systems i.
 *     This is a necessary and sufficient condition for quadratic
 *     stability of polytopic LPV systems (Becker & Packard, 1994).
 *
 * The search uses an alternating projection algorithm between
 * the cone of positive definite matrices and the Lyapunov
 * inequalities.
 */
int check_quadratic_stability_lpv(const lpv_system_t *sys,
                                  quadratic_stability_t *result);

/**
 * Compute the parameter-dependent Lyapunov function:
 *   P(theta) = P0 + sum_i theta_i * P_i
 *
 * L8: Parameter-dependent Lyapunov functions provide less
 *     conservative stability analysis than a single common P.
 *     This function solves the LMI feasibility problem for
 *     an affine P(theta).
 *
 * Complexity: O(nx^3 * n_vertices) using SeDuMi-like interior point
 */
int compute_parameter_dependent_lyapunov(const lpv_system_t *sys,
                                          double *P0,
                                          double *P_i, int np,
                                          int *feasible);

/**
 * Compute the maximum allowable rate of variation for theta(t).
 *
 * L4: Shamma-Athans theorem: if ||dtheta/dt|| < gamma and
 *     all frozen-time A(theta) are Hurwitz with uniform margin,
 *     then the LPV system is exponentially stable.
 *
 * This function computes the guaranteed gamma bound.
 */
double compute_rate_bound(const lpv_system_t *sys,
                          const lyapunov_result_t *lyap);

/**
 * Small-gain theorem verification for LPV systems.
 *
 * L8: Verifies the small-gain condition for interconnected
 *     LPV subsystems. If the loop gain is < 1, the interconnected
 *     system is stable.
 */
int check_small_gain_lpv(const lpv_system_t *sys1, const lpv_system_t *sys2,
                         double *loop_gain);

/**
 * Compute the gap metric between two linear systems.
 *
 * L8: The gap metric (Vinnicombe, 2001) measures the distance
 *     between two linear systems in a way that correlates with
 *     closed-loop stability. Used to determine required grid
 *     density for gain scheduling.
 *
 * Complexity: O(nx^3)
 */
double compute_gap_metric(const double *A1, const double *B1,
                          const double *C1, const double *D1,
                          const double *A2, const double *B2,
                          const double *C2, const double *D2,
                          int nx, int nu, int ny);

#endif /* STABILITY_H */
