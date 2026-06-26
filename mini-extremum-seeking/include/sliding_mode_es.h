/**
 * @file sliding_mode_es.h
 * @brief Sliding Mode Extremum Seeking Control
 *
 * Sliding mode ES replaces the continuous integrator of classical ES with
 * a switching (discontinuous) control law that enforces the system state
 * to reach and stay on a sliding surface corresponding to the extremum.
 * Convergence is in finite time (theoretically) rather than asymptotic.
 *
 * Knowledge coverage:
 *   L1: Sliding surface design for extremum seeking
 *   L2: Finite-time convergence property
 *   L4: Filippov solutions and equivalent control method
 *   L5: Sliding mode ES algorithm
 *   L8: Chattering reduction via boundary layer / higher-order SM
 *
 * @reference Yu, H., & Ozguner, U. (2002). Extremum-seeking control via
 *            sliding mode with online gradient estimation. CDC.
 * @reference Pan, Y., Ozguner, U., & Acarman, T. (2003). Stability and
 *            performance improvement of extremum seeking control with sliding
 *            mode. International Journal of Control, 76(9-10).
 */

#ifndef SLIDING_MODE_ES_H
#define SLIDING_MODE_ES_H

#include "extremum_seeking.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Sliding mode ES configuration */
typedef struct {
    double switching_gain;      /**< k: switching gain (must > |noise+drift|) */
    double boundary_layer;      /**< rho: boundary layer thickness for smoothing */
    double pert_amplitude;      /**< Perturbation amplitude for gradient est */
    double pert_frequency;      /**< Perturbation frequency */
    double dt;
    es_mode_t mode;
    double convergence_tol;
} es_sm_config_t;

/**
 * Initialize sliding mode ES configuration.
 * The switching gain k should exceed the worst-case cost gradient magnitude.
 *
 * @param cfg Config to initialize
 * @param switching_gain k: switching gain
 * @param pert_freq Perturbation frequency
 * @param dt Time step
 */
void es_sm_config_init(es_sm_config_t *cfg, double switching_gain,
                       double pert_freq, double dt);

/**
 * Create sliding mode ES controller.
 * @return Initialized controller
 */
es_sliding_mode_controller_t *es_sm_create(const es_sm_config_t *cfg);

/**
 * Destroy sliding mode ES controller.
 */
void es_sm_destroy(es_sliding_mode_controller_t *ctrl);

/**
 * Execute one sliding mode ES iteration.
 *
 * Algorithm:
 *   1. Inject perturbation: theta = theta_hat + a*sin(omega*t)
 *   2. Measure cost: J(theta)
 *   3. Estimate gradient via finite difference or demodulation
 *   4. Compute sliding surface: s = sign(dJ/dtheta)
 *   5. Apply switching law: d/dt theta_hat = -k * sign(s)
 *   6. Smooth via boundary layer: sign(s) -> sat(s/rho)
 *
 * @param ctrl SM-ES controller
 * @return Current cost value
 */
double es_sm_step(es_sliding_mode_controller_t *ctrl);

/**
 * Run sliding mode ES for a specified duration.
 * @param ctrl SM-ES controller
 * @param duration Simulation time
 * @param cost_func Cost function
 * @param cost_data User data
 * @return Final cost
 */
double es_sm_run(es_sliding_mode_controller_t *ctrl, double duration,
                 es_cost_function_t cost_func, void *cost_data);

/**
 * Estimate gradient of cost function via finite difference
 * with the perturbation signal. Used by sliding mode surface design.
 *
 * grad_est = (J(theta + delta) - J(theta - delta)) / (2*delta)
 *
 * @param theta Current parameter
 * @param delta Perturbation step
 * @param cost_func Cost function
 * @param cost_data User data
 * @return Estimated gradient at theta
 */
double es_sm_gradient_estimate(double theta, double delta,
                               es_cost_function_t cost_func, void *cost_data);

/**
 * Compute the saturation function for chattering reduction.
 * sat(x/rho) = x/rho if |x| <= rho, sign(x) otherwise.
 *
 * @param x   Input value
 * @param rho Boundary layer thickness
 * @return Smoothed switching value
 */
double es_sm_saturation(double x, double rho);

/**
 * Reaching time estimate for sliding mode ES.
 * Under ideal conditions, the time to reach the sliding surface is:
 *   t_reach <= |s(0)| / k
 *
 * @param s0 Initial sliding surface value
 * @param k  Switching gain
 * @return Estimated reaching time upper bound
 */
double es_sm_reaching_time(double s0, double k);

#ifdef __cplusplus
}
#endif

#endif /* SLIDING_MODE_ES_H */
