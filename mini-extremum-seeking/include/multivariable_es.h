/**
 * @file multivariable_es.h
 * @brief Multi-variable Extremum Seeking Control
 *
 * Extends scalar ES to optimize multiple parameters simultaneously.
 * Each parameter receives a distinct dither frequency to enable
 * independent gradient estimation per dimension via frequency-domain
 * separation of demodulated signals.
 *
 * Knowledge coverage:
 *   L1: Multi-parameter optimization
 *   L2: Frequency-domain multiplexing for gradient estimation
 *   L3: Vector gradient and multi-input averaging theory
 *   L5: Multi-variable ES algorithm (Ariyur & Krstic)
 *   L4: Multi-variable convergence theorem
 *
 * @reference Ariyur, K. B., & Krstic, M. (2002). Analysis of the
 *            multivariable extremum seeking algorithm. ACC.
 * @reference Rotea, M. A. (2000). Analysis of multivariable extremum
 *            seeking algorithms. ACC.
 */

#ifndef MULTIVARIABLE_ES_H
#define MULTIVARIABLE_ES_H

#include "extremum_seeking.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Multi-variable ES configuration */
typedef struct {
    int    dimension;           /**< Number of parameters to optimize */
    double *dither_amplitude;   /**< Array of perturbation amplitudes */
    double *dither_frequency;   /**< Array of perturbation frequencies */
    double hp_cutoff;
    double lp_cutoff;
    double *adapt_gain;         /**< Array of adaptation gains */
    double dt;
    es_mode_t mode;
    double convergence_tol;
    int    convergence_samples;
} es_multivariable_config_t;

/**
 * Initialize multi-variable ES configuration.
 * Generates distinct, non-harmonically-related frequencies for each dimension
 * to avoid cross-coupling in gradient estimates.
 *
 * @param cfg Config to initialize
 * @param dim Optimization dimension
 * @param base_omega Base frequency (frequencies are multiples of base)
 * @param amp Base perturbation amplitude
 * @param k Adaptation gain
 * @param dt Time step
 */
void es_multivariable_config_init(es_multivariable_config_t *cfg, int dim,
                                  double base_omega, double amp, double k,
                                  double dt);

/**
 * Free resources in multi-variable configuration.
 */
void es_multivariable_config_free(es_multivariable_config_t *cfg);

/**
 * Create multi-variable ES controller from configuration.
 * @return Initialized controller
 */
es_multivariable_controller_t *es_multivariable_create(
    const es_multivariable_config_t *cfg);

/**
 * Destroy multi-variable ES controller.
 */
void es_multivariable_destroy(es_multivariable_controller_t *ctrl);

/**
 * Execute one multi-variable ES iteration.
 * Injects perturbations on all channels, measures cost, demodulates
 * each channel independently, and updates all parameter estimates.
 *
 * @param ctrl Multi-variable controller
 * @return Current cost
 */
double es_multivariable_step(es_multivariable_controller_t *ctrl);

/**
 * Run multi-variable ES for a specified duration.
 * @param ctrl Multi-variable ES controller
 * @param duration Simulation time
 * @param cost_func Vector cost function
 * @param cost_data User data
 * @return Final cost
 */
double es_multivariable_run(es_multivariable_controller_t *ctrl,
                            double duration, es_cost_vector_t cost_func,
                            void *cost_data);

/**
 * Compute gradient norm as convergence metric.
 * ||grad_est|| = sqrt(sum(demod_signal[i]^2))
 *
 * @param ctrl Multi-variable controller
 * @return Euclidean norm of estimated gradient
 */
double es_multivariable_gradient_norm(const es_multivariable_controller_t *ctrl);

/**
 * Check frequency separation validity.
 * Frequencies must not be integer multiples of each other to ensure
 * independent gradient estimation per dimension (Ariyur & Krstic 2002).
 *
 * @param freqs Array of dither frequencies
 * @param dim   Number of frequencies
 * @return 1 if frequencies are valid, 0 if harmonic conflicts exist
 */
int es_multivariable_check_frequencies(const double *freqs, int dim);

#ifdef __cplusplus
}
#endif

#endif /* MULTIVARIABLE_ES_H */
