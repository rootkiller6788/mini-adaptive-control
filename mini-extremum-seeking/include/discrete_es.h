/**
 * @file discrete_es.h
 * @brief Discrete-time Extremum Seeking and Application Support
 *
 * Discrete-time ES for sampled-data / digital implementation.
 * Also includes application-oriented utility functions for
 * practical extremum seeking deployments.
 *
 * Knowledge coverage:
 *   L1: Discrete-time ES definitions
 *   L5: Discrete-time ES algorithm
 *   L6: Canonical extremum seeking problems
 *   L7: Application support (MPPT, bioreactor, combustion)
 *
 * @reference Ne?i?, D., Tan, Y., Moase, W. H., & Manzie, C. (2010).
 *            A unifying approach to extremum seeking: adaptive
 *            schemes based on estimation of derivatives. CDC.
 */

#ifndef DISCRETE_ES_H
#define DISCRETE_ES_H

#include "extremum_seeking.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Discrete-time ES configuration */
typedef struct {
    double amp;
    double omega;               /**< Discrete-time perturbation frequency */
    double hp_cutoff;
    double lp_cutoff;
    double adapt_gain;
    double Ts;                  /**< Sampling period */
    es_mode_t mode;
    double convergence_tol;
    int    convergence_samples;
} es_discrete_config_t;

/**
 * Initialize discrete-time ES configuration.
 * The perturbation frequency omega must satisfy Nyquist: omega < pi/Ts.
 *
 * @param cfg Config to initialize
 * @param omega Perturbation frequency
 * @param Ts Sampling period
 */
void es_discrete_config_init(es_discrete_config_t *cfg, double omega, double Ts);

/**
 * Create discrete-time ES controller.
 */
es_discrete_controller_t *es_discrete_create(const es_discrete_config_t *cfg);

/**
 * Destroy discrete-time ES controller.
 */
void es_discrete_destroy(es_discrete_controller_t *ctrl);

/**
 * Execute one discrete-time ES iteration.
 * Sample index k is incremented automatically.
 *
 * @param ctrl Discrete ES controller
 * @return Current cost value
 */
double es_discrete_step(es_discrete_controller_t *ctrl);

/**
 * Run discrete-time ES for N samples.
 * @param ctrl Discrete ES controller
 * @param N Number of samples
 * @param cost_func Cost function
 * @param cost_data User data
 * @return Final cost
 */
double es_discrete_run(es_discrete_controller_t *ctrl, int N,
                       es_cost_function_t cost_func, void *cost_data);

/* ============================================================================
 * L6: Canonical ES Problems ? Standard benchmark cost functions
 * ============================================================================
 */

/**
 * Static quadratic map: J(theta) = (theta - theta_opt)^2
 * The simplest extremum seeking benchmark problem.
 *
 * @param theta Input parameter
 * @param user_data Pointer to double containing theta_opt
 * @return Quadratic cost
 */
double es_cost_quadratic(double theta, void *user_data);

/**
 * Static quartic map: J(theta) = (theta - theta_opt)^4
 * Flat-bottomed cost function that tests convergence on shallow extrema.
 *
 * @param theta Input parameter
 * @param user_data Pointer to double containing theta_opt
 * @return Quartic cost
 */
double es_cost_quartic(double theta, void *user_data);

/**
 * Bi-modal Gaussian cost: J(theta) = 1 - exp(-(theta-mu1)^2/sigma) - exp(-(theta-mu2)^2/sigma)
 * Tests ability to escape local extrema.
 *
 * @param theta Input parameter
 * @param user_data Pointer to array [mu1, mu2, sigma]
 * @return Bi-modal cost
 */
double es_cost_bimodal(double theta, void *user_data);

/**
 * Rosenbrock function (2D): f(x,y) = (1-x)^2 + 100*(y-x^2)^2
 * Classic non-convex optimization benchmark with narrow curved valley.
 *
 * @param theta Array [x, y]
 * @param n Dimension (must be 2)
 * @param user_data Unused
 * @return Rosenbrock cost
 */
double es_cost_rosenbrock(const double *theta, int n, void *user_data);

/* ============================================================================
 * L7: Applications ? Domain-specific ES implementations
 * ============================================================================
 */

/**
 * Maximum Power Point Tracking (MPPT) cost function for photovoltaic panels.
 * Models the typical P-V curve of a solar panel where power decreases
 * beyond the optimal voltage.
 *
 * J(V) = -P(V) where P(V) = I_sc * V - I_0 * (exp(V/V_t) - 1) * V
 * Simplified: J = -V * (I_max - alpha * exp(beta * V))
 *
 * @param voltage Panel voltage (V)
 * @param user_data Pointer to {I_max, alpha, beta}
 * @return Negative power (to be minimized => MPP maximized)
 */
double es_cost_solar_mppt(double voltage, void *user_data);

/**
 * Bioreactor yield optimization cost function.
 * Models the cell concentration as a function of dilution rate D.
 * J(D) = -(mu_max * D / (K_s + D) - D) * X, maximized at optimal D.
 * Simplified: J(D) = -((a*D)/(b+D) - c*D) where a,b,c are Monod constants.
 *
 * @param D Dilution rate (1/hr)
 * @param user_data Pointer to {mu_max, K_s, Y}
 * @return Negative cell yield (minimize => max yield)
 */
double es_cost_bioreactor(double D, void *user_data);

/**
 * Combustion instability pressure amplitude model.
 * J(phi) = A * |phi - phi_crit| models the pressure oscillation amplitude
 * as a function of equivalence ratio phi near the lean blowout limit.
 *
 * @param phi Equivalence ratio
 * @param user_data Pointer to {A, phi_crit, base_level}
 * @return Pressure amplitude cost
 */
double es_cost_combustion(double phi, void *user_data);

/**
 * Formation flight fuel efficiency cost function.
 * J(delta) = c0 + c1*(delta-opt)^2 + c2*sin(omega_f*delta)
 * where delta is the wingtip spacing, opt is optimal spacing,
 * and the sinusoidal term models periodic vortex interactions.
 *
 * @param delta Wingtip spacing (m)
 * @param user_data Pointer to {c0, c1, c2, opt, omega_f}
 * @return Fuel consumption rate cost
 */
double es_cost_formation_flight(double delta, void *user_data);

/**
 * Anti-lock braking system (ABS) slip optimization.
 * J(lambda) = -(mu_max * lambda/(c1*lambda^2 + c2*lambda + c3))
 * where lambda is wheel slip ratio. Maximizing friction = minimizing -mu.
 *
 * @param lambda Wheel slip ratio (0 to 1)
 * @param user_data Pointer to {mu_max, c1, c2, c3}
 * @return Negative friction coefficient
 */
double es_cost_abs_slip(double lambda, void *user_data);

#ifdef __cplusplus
}
#endif

#endif /* DISCRETE_ES_H */
