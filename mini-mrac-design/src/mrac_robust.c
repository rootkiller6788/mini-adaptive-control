/**
 * mrac_robust.c - Robust Adaptive Control Modifications (L8 Advanced Topics)
 *
 * Implements robust modifications to prevent parameter drift, bursting,
 * and instability caused by unmodeled dynamics, disturbances, and
 * measurement noise in practical MRAC implementations.
 *
 * Knowledge points (each function = one knowledge point):
 *   - Sigma-modification: constant leakage for bounded parameter drift
 *   - Sigma-modification with full Gamma matrix
 *   - E-modification: error-dependent leakage for improved transients
 *   - Dead-zone modification: threshold-based adaptation freeze
 *   - Parameter projection with box constraints
 *   - Parameter projection with hypersphere norm constraint
 *   - Dynamic normalization signal update
 *   - Regressor normalization
 *   - Hybrid sigma+e modification
 *   - Robust modification dispatcher (apply configured type)
 *
 * Reference:
 *   - Ioannou & Sun (1996), "Robust Adaptive Control", Ch 8
 *   - Ioannou & Kokotovic (1983), "Adaptive Systems with Reduced Models"
 *   - Narendra & Annaswamy (1987), "A New Adaptive Law for Robust Adaptation"
 *   - Peterson & Narendra (1982), "Bounded error adaptive control"
 *   - Astrom & Wittenmark (2013), "Adaptive Control", Ch 5.9
 */

#include "mrac_robust.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * L8: Sigma-Modification (Scalar Gamma)
 *
 * d(theta)/dt = -gamma * phi * e - sigma * gamma * theta
 *
 * Theorem (Ioannou & Kokotovic, 1983): With sigma-modification, all
 * signals remain bounded and the tracking error converges to a residual
 * set whose radius is O(sigma * ||theta*||).
 *
 * Trade-off: larger sigma -> smaller parameter drift but larger
 * steady-state tracking error (bias-variance trade-off).
 *
 * The leakage term -sigma*gamma*theta pulls parameters toward zero when
 * excitation is low, preventing the classic "parameter drift" problem
 * first observed in the X-15 adaptive flight control experiments.
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_sigma_update(double* theta, const double* phi, double e,
                               double gamma, double sigma,
                               size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0 || sigma < 0.0) return;

    for (size_t i = 0; i < n_params; i++) {
        double dtheta = -gamma * phi[i] * e - sigma * gamma * theta[i];
        theta[i] += dtheta * dt;
    }
}

/* ===================================================================
 * L8: Sigma-Modification with Full Gamma Matrix
 *
 * d(theta)/dt = -Gamma * phi * e - sigma * Gamma * theta
 *
 * The full Gamma matrix allows different adaptation rates for different
 * parameters, which is important when parameters have different
 * sensitivity or when prior knowledge suggests some parameters are
 * more uncertain than others.
 *
 * Complexity: O(n_params^2)
 * =================================================================== */

void mrac_robust_sigma_update_full(double* theta, const double* phi,
                                    double e, const double* Gamma,
                                    double sigma, size_t n_params, double dt) {
    if (!theta || !phi || !Gamma || n_params == 0) return;
    if (sigma < 0.0) return;

    /* Compute Gamma_phi = Gamma * phi */
    double* Gamma_phi = (double*) calloc(n_params, sizeof(double));
    if (!Gamma_phi) return;

    for (size_t i = 0; i < n_params; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n_params; j++)
            sum += Gamma[i * n_params + j] * phi[j];
        Gamma_phi[i] = sum;
    }

    /* Compute Gamma_theta = Gamma * theta */
    double* Gamma_theta = (double*) calloc(n_params, sizeof(double));
    if (!Gamma_theta) { free(Gamma_phi); return; }

    for (size_t i = 0; i < n_params; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n_params; j++)
            sum += Gamma[i * n_params + j] * theta[j];
        Gamma_theta[i] = sum;
    }

    /* d(theta)/dt = -Gamma*phi*e - sigma*Gamma*theta */
    for (size_t i = 0; i < n_params; i++) {
        double dtheta = -Gamma_phi[i] * e - sigma * Gamma_theta[i];
        theta[i] += dtheta * dt;
    }

    free(Gamma_phi);
    free(Gamma_theta);
}

/* ===================================================================
 * L8: E-Modification (Error-Dependent Leakage)
 *
 * d(theta)/dt = -gamma * phi * e - sigma * |e| * gamma * theta
 *
 * Unlike sigma-modification (constant leakage), e-modification uses
 * |e| as the leakage coefficient (Narendra & Annaswamy, 1987):
 *
 *   - Large |e|  =>  strong damping (stabilizes transients)
 *   - Small |e|  =>  weak damping (preserves near-asymptotic tracking)
 *
 * This provides a better trade-off than sigma-modification: strong
 * robustness during transients but negligible steady-state error.
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_e_update(double* theta, const double* phi, double e,
                           double gamma, double sigma,
                           size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0 || sigma < 0.0) return;

    double abs_e = fabs(e);
    double leakage_coeff = sigma * abs_e;

    for (size_t i = 0; i < n_params; i++) {
        double dtheta = -gamma * phi[i] * e - leakage_coeff * gamma * theta[i];
        theta[i] += dtheta * dt;
    }
}

/* ===================================================================
 * L8: Dead-Zone Modification
 *
 * If |e| <= d0:  d(theta)/dt = 0   (adaptation frozen)
 * If |e| >  d0:  d(theta)/dt = -gamma * phi * (e - d0 * sign(e))
 *
 * The dead-zone prevents the adaptation from reacting to bounded
 * disturbances and measurement noise. When the error is within the
 * dead-zone, no adaptation occurs, preventing the "bursting"
 * phenomenon observed in adaptive control of systems with unmodeled
 * dynamics.
 *
 * Theorem (Peterson & Narendra, 1982): With dead-zone modification,
 * all signals remain bounded and the tracking error satisfies
 * lim sup |e(t)| <= d0 + delta, where delta accounts for
 * unmodeled dynamics.
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_deadzone_update(double* theta, const double* phi,
                                  double e, double gamma, double deadzone,
                                  size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0 || deadzone <= 0.0) return;

    double abs_e = fabs(e);
    if (abs_e <= deadzone) return;  /* No adaptation inside dead-zone */

    /* Use modified error: e_mod = e - d0 * sign(e) */
    double e_mod = (e > 0.0) ? (e - deadzone) : (e + deadzone);

    for (size_t i = 0; i < n_params; i++)
        theta[i] -= gamma * phi[i] * e_mod * dt;
}

/* ===================================================================
 * L8: Parameter Projection with Box Constraints
 *
 * If theta is known to belong to a convex box [theta_min, theta_max],
 * parameter projection ensures theta_hat(t) remains within bounds:
 *
 * Algorithm:
 *   1. Compute unconstrained update: theta_unc = theta - gamma*phi*e*dt
 *   2. Clamp each component: theta_i = max(theta_min_i, min(theta_max_i, theta_unc_i))
 *
 * Projection preserves Lyapunov stability properties:
 *   theta_tilde' * Gamma^{-1} * Proj(theta, -Gamma*phi*e) >=
 *   theta_tilde' * Gamma^{-1} * (-Gamma*phi*e)
 *
 * This inequality ensures that parameter projection does not increase
 * the Lyapunov function derivative, maintaining stability guarantees.
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_projection_update(double* theta, const double* phi,
                                    double e, double gamma,
                                    const double* theta_min,
                                    const double* theta_max,
                                    size_t n_params, double dt) {
    if (!theta || !phi || !theta_min || !theta_max || n_params == 0) return;
    if (gamma <= 0.0) return;

    for (size_t i = 0; i < n_params; i++) {
        if (theta_min[i] > theta_max[i]) continue;  /* Invalid bounds */

        /* Unconstrained update */
        double theta_unc = theta[i] - gamma * phi[i] * e * dt;

        /* Project onto box [theta_min[i], theta_max[i]] */
        if (theta_unc < theta_min[i])
            theta[i] = theta_min[i];
        else if (theta_unc > theta_max[i])
            theta[i] = theta_max[i];
        else
            theta[i] = theta_unc;
    }
}

/* ===================================================================
 * L8: Parameter Projection with Hypersphere Norm Constraint
 *
 * Ensures ||theta||_2 <= M (parameters stay within a hypersphere).
 *
 * If ||theta_unc|| > M, the update component normal to the boundary
 * is removed:
 *
 *   theta = theta_unc
 *   if ||theta|| > M: theta = (M / ||theta||) * theta
 *
 * This is the simplest convex projection, used when only a norm bound
 * on parameters is known (e.g., from physical energy constraints).
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_projection_norm(double* theta, const double* phi,
                                  double e, double gamma, double M,
                                  size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0 || M <= 0.0) return;

    /* Compute unconstrained update */
    double* theta_unc = (double*) calloc(n_params, sizeof(double));
    if (!theta_unc) return;

    double norm_sq = 0.0;
    for (size_t i = 0; i < n_params; i++) {
        theta_unc[i] = theta[i] - gamma * phi[i] * e * dt;
        norm_sq += theta_unc[i] * theta_unc[i];
    }

    double norm_val = sqrt(norm_sq);

    if (norm_val > M && norm_val > 1e-15) {
        /* Project onto sphere: theta = (M / ||theta||) * theta */
        double scale = M / norm_val;
        for (size_t i = 0; i < n_params; i++)
            theta[i] = theta_unc[i] * scale;
    } else {
        /* Within bounds: use unconstrained update */
        for (size_t i = 0; i < n_params; i++)
            theta[i] = theta_unc[i];
    }

    free(theta_unc);
}

/* ===================================================================
 * L8: Dynamic Normalization Signal Update
 *
 * The normalizing signal n_s(t) bounds the regressor to prevent
 * parameter drift when signals become large:
 *
 *   n_s_dot = -delta_0 * n_s + delta_1 * (|u| + |y|)
 *
 * where delta_0 > 0 is the decay rate and delta_1 > 0 is the gain
 * on input/output magnitudes.
 *
 * The normalized regressor phi / m^2 (where m^2 = 1 + n_s^2) is
 * guaranteed to be bounded, which in turn guarantees bounded
 * parameter trajectories without requiring persistency of excitation.
 *
 * This is a key insight from Ioannou & Sun (1996, Section 4.4):
 * normalization alone can guarantee signal boundedness.
 *
 * Complexity: O(1)
 * =================================================================== */

void mrac_normalization_update(double* ns, double u_mag, double y_mag,
                                double delta_0, double delta_1, double dt) {
    if (!ns) return;
    if (delta_0 < 0.0 || delta_1 < 0.0) return;

    /* n_s_dot = -delta_0 * n_s + delta_1 * (|u| + |y|) */
    double ns_dot = -delta_0 * (*ns) + delta_1 * (fabs(u_mag) + fabs(y_mag));

    /* Forward Euler integration */
    *ns += ns_dot * dt;

    /* Ensure n_s stays non-negative */
    if (*ns < 0.0) *ns = 0.0;
}

/* ===================================================================
 * L8: Normalize Regressor Vector
 *
 * Divides the regressor vector by the normalizing signal:
 *   phi_normalized[i] = phi[i] / (1 + n_s^2)
 *
 * This guarantees ||phi_normalized|| <= 1 for all time, making the
 * adaptation law's gain scheduling independent of signal magnitudes.
 *
 * Complexity: O(n)
 * =================================================================== */

void mrac_normalize_regressor(double* phi, double ns, size_t n) {
    if (!phi || n == 0) return;

    double m2 = 1.0 + ns * ns;
    if (m2 < 1.0) m2 = 1.0;  /* Safety: prevent division by zero */

    double inv_m2 = 1.0 / m2;
    for (size_t i = 0; i < n; i++)
        phi[i] *= inv_m2;
}

/* ===================================================================
 * L8: Hybrid Sigma + E Modification
 *
 * d(theta)/dt = -gamma * phi * e - (sigma_1 + sigma_2 * |e|) * gamma * theta
 *
 * Combines the benefits of both sigma and e-modification:
 *   sigma_1: constant leakage for global boundedness guarantee
 *   sigma_2: error-proportional leakage for improved transients
 *
 * This hybrid approach is the recommended robust modification for
 * practical implementations, providing both theoretical guarantees
 * (from sigma_1) and good transient performance (from sigma_2).
 *
 * Complexity: O(n_params)
 * =================================================================== */

void mrac_robust_hybrid_update(double* theta, const double* phi, double e,
                                double gamma, double sigma_1, double sigma_2,
                                size_t n_params, double dt) {
    if (!theta || !phi || n_params == 0) return;
    if (gamma <= 0.0 || sigma_1 < 0.0 || sigma_2 < 0.0) return;

    double leakage = sigma_1 + sigma_2 * fabs(e);

    for (size_t i = 0; i < n_params; i++) {
        double dtheta = -gamma * phi[i] * e - leakage * gamma * theta[i];
        theta[i] += dtheta * dt;
    }
}

/* ===================================================================
 * L8: Robust Modification Dispatcher
 *
 * Applies the configured robust modification type to the parameter
 * update, dispatching to the appropriate robust algorithm based on
 * the configuration's robust_type field.
 *
 * Supported types:
 *   MRAC_ROBUST_NONE          -> no robust modification
 *   MRAC_ROBUST_SIGMA_MOD     -> sigma-modification
 *   MRAC_ROBUST_E_MOD         -> e-modification
 *   MRAC_ROBUST_DEADZONE      -> dead-zone
 *   MRAC_ROBUST_PROJECTION    -> box projection
 *   MRAC_ROBUST_NORMALIZATION -> regressor normalization
 *   MRAC_ROBUST_HYBRID_SIGMA_E -> hybrid sigma+e
 *
 * This dispatcher pattern enables runtime switching of robust
 * strategies, which is essential for adaptive controllers that
 * need to adjust their robustness level based on observed
 * disturbance characteristics.
 *
 * Complexity: O(n_params * (n+m)) for matrix operations
 * =================================================================== */

void mrac_robust_apply(mrac_control_law_t* law,
                        const mrac_adaptation_gains_t* gains,
                        const mrac_config_t* config,
                        const double* e, const double* x_p, const double* r,
                        size_t n, size_t m, double dt) {
    if (!law || !gains || !config || !e || !x_p || !r) return;
    if (n == 0 || m == 0) return;

    double gamma = config->gamma;
    double sigma = config->sigma;
    double deadzone = config->deadzone;
    double proj_bound = config->proj_bound;

    /* Total number of parameters: K_hat (m*n) + L_hat (m*m) */
    size_t n_K = m * n;
    size_t n_L = m * m;
    size_t n_total = n_K + n_L;

    /* Build combined parameter vector and regressor */
    double* theta_all = (double*) calloc(n_total, sizeof(double));
    double* phi_all   = (double*) calloc(n_total, sizeof(double));
    if (!theta_all || !phi_all) { free(theta_all); free(phi_all); return; }

    /* Pack K_hat and L_hat into theta_all */
    for (size_t i = 0; i < n_K; i++) theta_all[i] = law->K_hat[i];
    for (size_t i = 0; i < n_L; i++) theta_all[n_K + i] = law->L_hat[i];

    /* Build regressor: phi_K = x_p, phi_L = r  (simplified) */
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++)
            phi_all[i * n + j] = x_p[j];
    }
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++)
            phi_all[n_K + i * m + j] = r[j];
    }

    /* Use tracking error norm as scalar error for robust update */
    double e_scalar = 0.0;
    for (size_t i = 0; i < n; i++) e_scalar += e[i] * e[i];
    e_scalar = sqrt(e_scalar);

    /* Dispatch to appropriate robust modification */
    switch (config->robust_type) {
    case MRAC_ROBUST_SIGMA_MOD:
        mrac_robust_sigma_update(theta_all, phi_all, e_scalar,
                                  gamma, sigma, n_total, dt);
        break;
    case MRAC_ROBUST_E_MOD:
        mrac_robust_e_update(theta_all, phi_all, e_scalar,
                              gamma, sigma, n_total, dt);
        break;
    case MRAC_ROBUST_DEADZONE:
        mrac_robust_deadzone_update(theta_all, phi_all, e_scalar,
                                     gamma, deadzone, n_total, dt);
        break;
    case MRAC_ROBUST_HYBRID_SIGMA_E:
        mrac_robust_hybrid_update(theta_all, phi_all, e_scalar,
                                   gamma, sigma, sigma * 0.1,
                                   n_total, dt);
        break;
    case MRAC_ROBUST_PROJECTION:
        {
            double* th_min = (double*) calloc(n_total, sizeof(double));
            double* th_max = (double*) calloc(n_total, sizeof(double));
            if (th_min && th_max) {
                for (size_t i = 0; i < n_total; i++) {
                    th_min[i] = -proj_bound;
                    th_max[i] =  proj_bound;
                }
                mrac_robust_projection_update(theta_all, phi_all, e_scalar,
                                               gamma, th_min, th_max,
                                               n_total, dt);
                free(th_min); free(th_max);
            } else {
                free(th_min); free(th_max);
            }
        }
        break;
    case MRAC_ROBUST_NONE:
    default:
        /* Standard gradient update without robust modification */
        for (size_t i = 0; i < n_total; i++)
            theta_all[i] -= gamma * phi_all[i] * e_scalar * dt;
        break;
    }

    /* Unpack theta_all back into K_hat and L_hat */
    for (size_t i = 0; i < n_K; i++) law->K_hat[i] = theta_all[i];
    for (size_t i = 0; i < n_L; i++) law->L_hat[n_K + i] = theta_all[n_K + i];

    free(theta_all); free(phi_all);
}
