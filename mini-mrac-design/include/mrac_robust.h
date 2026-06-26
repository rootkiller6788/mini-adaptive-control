#ifndef MRAC_ROBUST_H
#define MRAC_ROBUST_H

/**
 * mrac_robust.h — Robust Adaptive Control Modifications (L8 Advanced Topics)
 *
 * Standard MRAC assumes perfect model structure with no disturbances or
 * unmodeled dynamics. In practice, these assumptions are violated, and
 * the adaptation may exhibit parameter drift, bursting, or instability.
 *
 * Robust modifications address these issues:
 *   1. Sigma-modification — adds damping to prevent parameter drift
 *   2. E-modification — error-dependent damping for better transients
 *   3. Dead-zone — stops adaptation when error is indistinguishable from noise
 *   4. Parameter projection — constrains parameters to known convex set
 *   5. Normalization — normalizes regressor to guarantee boundedness
 *
 * Reference:
 *   - Ioannou & Sun (1996), "Robust Adaptive Control", Ch 8
 *   - Ioannou & Kokotovic (1983), "Adaptive Systems with Reduced Models"
 *   - Narendra & Annaswamy (1987), "A New Adaptive Law for Robust Adaptation"
 */

#include "mrac_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L8: Sigma-modification — Fixed leakage term
 *
 * d(theta)/dt = -Gamma * phi * e - sigma * Gamma * theta
 *
 * The -sigma*Gamma*theta term (leakage) prevents parameter drift by
 * pulling parameters toward zero when excitation is low.
 *
 * Trade-off: introduces a bounded perturbation in the error dynamics,
 * resulting in bounded (not asymptotic) tracking. The bound is
 * proportional to sigma * ||theta*||.
 *
 * Theorem (Ioannou & Kokotovic, 1983):
 *   With sigma-modification, all signals remain bounded and the tracking
 *   error converges to a residual set whose size is O(sigma).
 * =================================================================== */

/**
 * @brief Sigma-modification parameter update.
 *
 * @param theta      Parameter vector (in/out, size n_params)
 * @param phi        Regression vector (size n_params)
 * @param e          Tracking error
 * @param gamma      Adaptation gain
 * @param sigma      Leakage coefficient (small positive, e.g., 0.001 - 0.1)
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_robust_sigma_update(double* theta, const double* phi, double e,
                               double gamma, double sigma,
                               size_t n_params, double dt);

/**
 * @brief Sigma-modification with full Gamma matrix.
 *
 * d(theta)/dt = -Gamma * phi * e - sigma * Gamma * theta
 *
 * @param theta    Parameter vector (in/out)
 * @param phi      Regression vector
 * @param e        Tracking error
 * @param Gamma    Adaptation gain matrix (n_params x n_params, row-major)
 * @param sigma    Leakage coefficient
 * @param n_params Parameter dimension
 * @param dt       Time step
 * Complexity: O(n_params^2).
 */
void mrac_robust_sigma_update_full(double* theta, const double* phi,
                                    double e, const double* Gamma,
                                    double sigma, size_t n_params, double dt);

/* ===================================================================
 * L8: E-modification — Error-dependent leakage
 *
 * d(theta)/dt = -Gamma * phi * e - sigma * |e| * Gamma * theta
 *
 * Unlike sigma-modification (constant leakage), e-modification uses
 * |e| as the leakage coefficient. This means:
 *   - Large error => strong damping (stabilizes transients)
 *   - Small error => weak damping (preserves asymptotic tracking)
 *
 * Reference: Narendra & Annaswamy (1987).
 * =================================================================== */

/**
 * @brief E-modification parameter update.
 *
 * @param theta      Parameter vector (in/out)
 * @param phi        Regression vector
 * @param e          Tracking error
 * @param gamma      Adaptation gain
 * @param sigma      Leakage base coefficient
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_robust_e_update(double* theta, const double* phi, double e,
                           double gamma, double sigma,
                           size_t n_params, double dt);

/* ===================================================================
 * L8: Dead-zone modification — Threshold-based adaptation
 *
 * If |e| <= d0:  d(theta)/dt = 0   (no adaptation)
 * If |e| >  d0:  d(theta)/dt = -Gamma * phi * (e - d0 * sign(e))
 *
 * The dead-zone prevents adaptation from reacting to measurement noise
 * and bounded disturbances. The tracking error converges to the dead-zone
 * boundary d0.
 *
 * Theorem (Peterson & Narendra, 1982):
 *   With dead-zone modification, all signals remain bounded and
 *   the tracking error satisfies lim sup_{t->inf} |e(t)| <= d0 + delta,
 *   where delta accounts for unmodeled dynamics.
 * =================================================================== */

/**
 * @brief Dead-zone modification parameter update.
 *
 * @param theta      Parameter vector (in/out)
 * @param phi        Regression vector
 * @param e          Tracking error
 * @param gamma      Adaptation gain
 * @param deadzone   Dead-zone width d0 (> 0)
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_robust_deadzone_update(double* theta, const double* phi,
                                  double e, double gamma, double deadzone,
                                  size_t n_params, double dt);

/* ===================================================================
 * L8: Parameter Projection — Convex constraint enforcement
 *
 * If theta is known to belong to a convex set Theta, parameter projection
 * ensures theta_hat(t) remains in Theta for all t.
 *
 * Algorithm (gradient projection):
 *   1. Compute unconstrained update theta_unc
 *   2. If theta_unc in Theta: use theta_unc
 *   3. Else: project onto boundary of Theta (remove normal component)
 *
 * Projection preserves the Lyapunov stability properties:
 *   theta_tilde' Gamma^{-1} Proj(theta, -Gamma phi e) >= theta_tilde' Gamma^{-1} (-Gamma phi e)
 *
 * Reference: "Adaptive Control" by Astrom & Wittenmark (2013), Sec 5.9.
 * =================================================================== */

/**
 * @brief Parameter projection for box constraints: theta_min <= theta_i <= theta_max.
 *
 * @param theta       Parameter vector (in/out, size n_params)
 * @param phi         Regression vector
 * @param e           Tracking error
 * @param gamma       Adaptation gain
 * @param theta_min   Lower bounds (size n_params)
 * @param theta_max   Upper bounds (size n_params)
 * @param n_params    Number of parameters
 * @param dt          Time step
 * Complexity: O(n_params).
 */
void mrac_robust_projection_update(double* theta, const double* phi,
                                    double e, double gamma,
                                    const double* theta_min,
                                    const double* theta_max,
                                    size_t n_params, double dt);

/**
 * @brief Parameter projection for norm constraint: ||theta|| <= M.
 *
 * Ensures parameters stay within a hypersphere of radius M.
 * If the unconstrained update would violate the norm bound, the
 * component normal to the boundary is removed.
 *
 * @param theta     Parameter vector (in/out)
 * @param phi       Regression vector
 * @param e         Tracking error
 * @param gamma     Adaptation gain
 * @param M         Maximum allowed norm
 * @param n_params  Parameter dimension
 * @param dt        Time step
 * Complexity: O(n_params).
 */
void mrac_robust_projection_norm(double* theta, const double* phi,
                                  double e, double gamma, double M,
                                  size_t n_params, double dt);

/* ===================================================================
 * L8: Normalization — Regressor scaling
 *
 * Replace phi with phi / m^2 where m^2 = 1 + n_s^2.
 * The normalizing signal n_s satisfies:
 *   n_s_dot = -delta_0 n_s + delta_1 (|u| + |y|)
 *
 * Normalization guarantees phi/m is bounded, which in turn guarantees
 * that all adaptive system signals remain bounded without requiring
 * persistency of excitation.
 * =================================================================== */

/**
 * @brief Dynamic normalization signal update.
 *
 * @param ns          Normalizing signal state (in/out)
 * @param u_mag       Magnitude of control signal
 * @param y_mag       Magnitude of output signal
 * @param delta_0     Decay rate (e.g., 0.7)
 * @param delta_1     Gain on signals (e.g., 1.0)
 * @param dt          Time step
 * Complexity: O(1).
 */
void mrac_normalization_update(double* ns, double u_mag, double y_mag,
                                double delta_0, double delta_1, double dt);

/**
 * @brief Apply normalization to the regressor vector.
 *
 * @param phi     Regressor vector (in/out, normalized in place)
 * @param ns      Normalizing signal
 * @param n       Vector length
 * Complexity: O(n).
 */
void mrac_normalize_regressor(double* phi, double ns, size_t n);

/* ===================================================================
 * L8: Hybrid robust modification
 * =================================================================== */

/**
 * @brief Combined sigma + e-modification.
 *
 * d(theta)/dt = -Gamma * phi * e - (sigma_1 + sigma_2 * |e|) * Gamma * theta
 *
 * This gives the benefit of both: constant leakage for global boundedness
 * plus error-dependent leakage for better asymptotic properties.
 *
 * @param theta      Parameter vector (in/out)
 * @param phi        Regression vector
 * @param e          Tracking error
 * @param gamma      Adaptation gain
 * @param sigma_1    Constant leakage coefficient
 * @param sigma_2    Error-dependent leakage coefficient
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_robust_hybrid_update(double* theta, const double* phi, double e,
                                double gamma, double sigma_1, double sigma_2,
                                size_t n_params, double dt);

/**
 * @brief Apply the configured robust modification to a parameter update.
 *
 * Dispatches to the appropriate robust modification based on robust_type.
 * This is the main interface for the MRAC system step function.
 *
 * @param law          Control law (provides K_hat, L_hat)
 * @param gains        Adaptation gains
 * @param config       Configuration (robust_type, sigma, deadzone, etc.)
 * @param e            Tracking error
 * @param x_p          Plant state
 * @param r            Reference input
 * @param n,m          Dimensions
 * @param dt           Time step
 */
void mrac_robust_apply(mrac_control_law_t* law,
                        const mrac_adaptation_gains_t* gains,
                        const mrac_config_t* config,
                        const double* e, const double* x_p, const double* r,
                        size_t n, size_t m, double dt);

#ifdef __cplusplus
}
#endif

#endif /* MRAC_ROBUST_H */