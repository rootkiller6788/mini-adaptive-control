/**
 * @file classical_es.h
 * @brief Classical perturbation-based Extremum Seeking Control
 *
 * Implements the canonical extremum seeking scheme of Krstic & Wang (2000),
 * the foundational algorithm that all modern ES variants build upon.
 *
 * Core loop:
 *   y = h(x)                                       (system output / cost)
 *   eta_dot = -omega_h * eta + omega_h * y          (high-pass filter)
 *   xi = (y - eta) * sin(omega*t)                   (demodulation)
 *   theta_hat_dot = k * xi                          (gradient ascent/descent)
 *   theta = theta_hat + a * sin(omega*t)            (perturbation injection)
 *
 * Knowledge coverage:
 *   L1: Gradient estimation via perturbation
 *   L2: Time-scale separation principle
 *   L4: Averaging theorem for extremum seeking
 *   L5: Classical ES algorithm
 *   L4: Convergence theorem (Krstic-Wang 2000)
 *
 * @reference Krstic, M., & Wang, H. H. (2000). Stability of extremum seeking
 *            feedback for general nonlinear dynamic systems. Automatica, 36(4), 595-601.
 */

#ifndef CLASSICAL_ES_H
#define CLASSICAL_ES_H

#include "extremum_seeking.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Classical ES configuration parameters */
typedef struct {
    double dither_amplitude;    /**< a: perturbation amplitude */
    double dither_frequency;    /**< omega: perturbation frequency (rad/s) */
    double hp_cutoff;           /**< omega_h: high-pass filter cutoff */
    double lp_cutoff;           /**< omega_l: low-pass filter cutoff */
    double adapt_gain;          /**< k: adaptation (learning) gain */
    double dt;                  /**< Integration time step */
    es_mode_t mode;             /**< Minimize or maximize */
    double convergence_tol;     /**< Convergence tolerance */
    int    convergence_samples; /**< Samples within tolerance for convergence */
} es_classical_config_t;

/**
 * Initialize classical ES configuration with recommended defaults.
 * Defaults follow the time-scale separation: omega_h < omega < omega_l.
 *
 * @param cfg Configuration to initialize
 * @param omega Base frequency from which other frequencies are derived
 * @param dt Time step
 */
void es_classical_config_init(es_classical_config_t *cfg, double omega, double dt);

/**
 * Create and initialize a classical ES controller from configuration.
 * Allocates internal controller and sets up perturbation, filters, integrator.
 *
 * @param cfg Classical ES configuration
 * @return Initialized ES controller (caller must free with es_destroy)
 */
es_controller_t *es_classical_create(const es_classical_config_t *cfg);

/**
 * Destroy an ES controller, freeing all resources.
 */
void es_classical_destroy(es_controller_t *ctrl);

/**
 * Run the classical ES loop for a specified duration.
 * Continuous-time integration using forward Euler with step dt.
 *
 * @param ctrl ES controller
 * @param duration Total simulation time (seconds)
 * @param cost_func User cost function J(theta)
 * @param cost_data User data for cost function
 * @return Final cost at end of simulation
 */
double es_classical_run(es_controller_t *ctrl, double duration,
                        es_cost_function_t cost_func, void *cost_data);

/**
 * Compute the average gradient estimate over one dither period.
 * Implements the averaging theory result: the ES loop approximates
 * gradient descent with a learning rate proportional to k*a^2*J''(theta*)/2.
 *
 * @param ctrl ES controller (must have run for at least one period)
 * @return Averaged gradient estimate
 */
double es_classical_gradient_estimate(const es_controller_t *ctrl);

/**
 * Estimate the curvature (second derivative) at current operating point.
 * Uses the phase relationship between dither and cost response.
 * Knowledge point L3: curvature = J''(theta_hat) via demodulation amplitude.
 *
 * @param ctrl ES controller
 * @return Estimated second derivative of cost at theta_hat
 */
double es_classical_curvature_estimate(const es_controller_t *ctrl);

/**
 * Analyze convergence quality using the last N samples.
 * Returns an estimate of the residual distance to the true extremum
 * based on the oscillation amplitude in the cost.
 *
 * @param ctrl ES controller
 * @return Estimated residual (lower = closer to extremum)
 */
double es_classical_residual_estimate(const es_controller_t *ctrl);

/**
 * Apply averaging theory to predict steady-state behavior.
 * According to the averaging theorem (L4), for sufficiently fast dither,
 * the average dynamics of theta_hat follow:
 *   d/dt theta_hat_avg = k*a^2/2 * dJ/dtheta(theta_hat_avg)
 *
 * @param grad True gradient at theta_hat (if known analytically)
 * @param a    Dither amplitude
 * @param k    Adaptation gain
 * @return Predicted average drift rate
 */
double es_averaging_drift_rate(double grad, double a, double k);

/**
 * Compute the required time-scale separation ratio R = omega_l / omega_h.
 * For stable ES, R should be sufficiently large (typically > 10).
 *
 * @param omega_l Low-pass cutoff
 * @param omega_h High-pass cutoff
 * @return Time-scale separation ratio
 */
double es_timescale_separation_ratio(double omega_l, double omega_h);

#ifdef __cplusplus
}
#endif

#endif /* CLASSICAL_ES_H */
