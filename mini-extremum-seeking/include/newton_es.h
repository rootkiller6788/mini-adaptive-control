/**
 * @file newton_es.h
 * @brief Newton-based Extremum Seeking Control
 *
 * Extends classical ES with Hessian estimation to achieve curvature-independent
 * convergence rates. The Newton ES update law is:
 *   theta_hat_dot = -k * H^{-1} * Gamma * sin(omega*t) * (J - eta)
 *
 * where H is the estimated Hessian (second derivative) of the cost function.
 *
 * Knowledge coverage:
 *   L1: Newton direction and curvature compensation
 *   L3: Hessian matrix estimation via demodulation
 *   L5: Newton ES algorithm (Nesic et al.)
 *   L4: Semi-global practical asymptotic stability of Newton ES
 *
 * @reference Moase, W. H., Manzie, C., & Nesic, D. (2007).
 *            Newton extremum seeking. Automatica.
 * @reference Ghaffari, A., Krstic, M., & Nesic, D. (2012).
 *            Multivariable Newton-based extremum seeking. Automatica, 48(8).
 */

#ifndef NEWTON_ES_H
#define NEWTON_ES_H

#include "extremum_seeking.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Newton ES configuration */
typedef struct {
    double dither_amplitude;
    double dither_frequency;
    double hp_cutoff;
    double lp_cutoff;
    double adapt_gain;          /**< k: Newton adaptation gain */
    double excitation_amp;      /**< a2: amplitude for Hessian excitation */
    double excitation_freq;     /**< omega2: frequency for Hessian excitation */
    double dt;
    es_mode_t mode;
    double convergence_tol;
    int    convergence_samples;
    double hessian_regularizer; /**< Regularization to prevent H=0 */
} es_newton_config_t;

/**
 * Initialize Newton ES configuration with sensible defaults.
 * Uses two distinct frequencies: omega for gradient, omega2 for Hessian.
 *
 * @param cfg Configuration to initialize
 * @param omega Base gradient excitation frequency
 * @param dt   Time step
 */
void es_newton_config_init(es_newton_config_t *cfg, double omega, double dt);

/**
 * Create a Newton ES controller from configuration.
 * @return Initialized Newton controller
 */
es_newton_controller_t *es_newton_create(const es_newton_config_t *cfg);

/**
 * Destroy Newton ES controller.
 */
void es_newton_destroy(es_newton_controller_t *ctrl);

/**
 * Execute one Newton ES iteration.
 * Gradient estimation + Hessian estimation + Newton update step.
 *
 * @param ctrl Newton ES controller
 * @return Current cost value
 */
double es_newton_step(es_newton_controller_t *ctrl);

/**
 * Run Newton ES for a specified duration.
 * @param ctrl Newton ES controller
 * @param duration Simulation time
 * @param cost_func Cost function
 * @param cost_data User data
 * @return Final cost
 */
double es_newton_run(es_newton_controller_t *ctrl, double duration,
                     es_cost_function_t cost_func, void *cost_data);

/**
 * Initialize the Hessian estimator subsystem.
 * Uses sinusoidal demodulation: H = LP[(y - eta) * sin(2*omega*t)]
 *
 * @param hess Hessian estimator to initialize
 * @param dt   Time step
 * @param omega_l LP cutoff
 * @param omega_h HP cutoff
 * @param excitation_amp Dither amplitude for Hessian channel
 * @param excitation_freq Dither frequency for Hessian channel
 */
void es_hessian_estimator_init(es_hessian_estimator_t *hess, double dt,
                               double omega_l, double omega_h,
                               double excitation_amp, double excitation_freq);

/**
 * Update Hessian estimate with new cost measurement.
 * @param hess Hessian estimator state
 * @param cost Current cost value
 * @param hp_output High-pass filtered cost (same as gradient channel)
 */
void es_hessian_estimator_update(es_hessian_estimator_t *hess,
                                 double cost, double hp_output);

/**
 * Get the current inverse Hessian estimate (clamped to positive).
 * @param hess Hessian estimator
 * @return 1/H estimate, regularized to be > 0
 */
double es_hessian_inverse_get(const es_hessian_estimator_t *hess);

/**
 * Compute Newton direction: d = -H^{-1} * grad_estimate.
 * @param grad_est Estimated gradient (from demodulation)
 * @param H_inv     Inverse Hessian estimate
 * @return Newton step direction
 */
double es_newton_direction(double grad_est, double H_inv);

/**
 * Multi-variable Newton ES: compute the full Newton step vector.
 * Solves: delta_theta = -k * H^{-1} * grad_vec
 * using Gaussian elimination on the estimated Hessian matrix.
 *
 * @param H_inv    Inverse Hessian matrix (n x n, row-major)
 * @param grad_vec Gradient vector (n elements)
 * @param n        Dimension
 * @param delta    Output: Newton step vector (n elements)
 * @param k        Adaptation gain
 */
void es_newton_multivariable_step(const double *H_inv, const double *grad_vec,
                                  int n, double *delta, double k);

/**
 * Regularize the Hessian estimate to ensure positive definiteness.
 * H_reg = H + lambda*I when H is near zero or negative.
 *
 * @param H      Current Hessian estimate (modified in place)
 * @param lambda Regularization parameter
 */
void es_hessian_regularize(double *H, double lambda);

#ifdef __cplusplus
}
#endif

#endif /* NEWTON_ES_H */
