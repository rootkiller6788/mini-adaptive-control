/**
 * @file multivariable_es.c
 * @brief Multi-variable Extremum Seeking ? simultaneous multi-parameter optimization
 *
 * Extends scalar ES to n parameters using frequency-division multiplexing.
 * Each optimization parameter is assigned a distinct, non-harmonically-related
 * dither frequency, enabling independent gradient estimation per dimension
 * through spectral separation of the demodulated signals.
 *
 * Knowledge coverage:
 *   L1: Multi-parameter extremum seeking definition
 *   L2: Frequency-domain multiplexing for multi-variable gradient
 *   L3: Vector gradient and multi-input averaging theory
 *   L4: Multi-variable convergence analysis (Ariyur & Krstic 2002)
 *   L5: Multi-variable ES algorithm
 *
 * @reference Ariyur, K. B., & Krstic, M. (2002). Analysis of the
 *            multivariable extremum seeking algorithm. ACC.
 */

#include "multivariable_es.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Configuration
 * ============================================================================
 */

void es_multivariable_config_init(es_multivariable_config_t *cfg, int dim,
                                  double base_omega, double amp, double k,
                                  double dt)
{
    if (!cfg || dim < 1 || dim > ES_MAX_DIM) return;

    cfg->dimension         = dim;
    cfg->dither_amplitude  = (double *)malloc(dim * sizeof(double));
    cfg->dither_frequency  = (double *)malloc(dim * sizeof(double));
    cfg->adapt_gain        = (double *)malloc(dim * sizeof(double));

    if (!cfg->dither_amplitude || !cfg->dither_frequency || !cfg->adapt_gain) {
        es_multivariable_config_free(cfg);
        return;
    }

    /* Assign distinct frequencies using prime-number-based spacing.
     * This ensures no frequency is an integer multiple of another,
     * preventing harmonic cross-coupling in gradient estimation. */
    const int primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29,
                          31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
                          73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
                          127, 131};

    for (int i = 0; i < dim; i++) {
        cfg->dither_frequency[i] = base_omega * (double)primes[i];
        cfg->dither_amplitude[i] = amp;
        cfg->adapt_gain[i]       = k;
    }

    cfg->hp_cutoff          = base_omega * 0.5;
    cfg->lp_cutoff          = base_omega * primes[dim - 1] * 2.0;
    cfg->dt                 = dt;
    cfg->mode               = ES_MODE_MINIMIZE;
    cfg->convergence_tol    = 1e-4;
    cfg->convergence_samples = 100;
}

void es_multivariable_config_free(es_multivariable_config_t *cfg)
{
    if (!cfg) return;
    free(cfg->dither_amplitude);
    free(cfg->dither_frequency);
    free(cfg->adapt_gain);
    cfg->dither_amplitude = NULL;
    cfg->dither_frequency = NULL;
    cfg->adapt_gain       = NULL;
}

/* ============================================================================
 * Controller lifecycle
 * ============================================================================
 */

es_multivariable_controller_t *es_multivariable_create(
    const es_multivariable_config_t *cfg)
{
    if (!cfg || cfg->dimension < 1) return NULL;

    es_multivariable_controller_t *ctrl =
        (es_multivariable_controller_t *)malloc(sizeof(es_multivariable_controller_t));
    if (!ctrl) return NULL;

    memset(ctrl, 0, sizeof(es_multivariable_controller_t));

    ctrl->algorithm = ES_ALGO_CLASSICAL;
    ctrl->mode      = cfg->mode;
    ctrl->status    = ES_NOT_STARTED;
    ctrl->dim       = cfg->dimension;
    ctrl->cost      = 0.0;
    ctrl->t         = 0.0;
    ctrl->dt        = cfg->dt;
    ctrl->convergence_threshold = cfg->convergence_tol;
    ctrl->converged_iterations  = 0;
    ctrl->convergence_samples   = cfg->convergence_samples;
    ctrl->cost_func = NULL;
    ctrl->cost_data = NULL;

    /* Initialize per-dimension parameters */
    for (int i = 0; i < ctrl->dim; i++) {
        ctrl->theta_hat[i]    = 0.0;
        ctrl->dither_amp[i]   = cfg->dither_amplitude[i];
        ctrl->dither_freq[i]  = cfg->dither_frequency[i];
        ctrl->dither_phase[i] = 0.0;
        ctrl->demod_signal[i] = 0.0;
        ctrl->k_gain[i]       = cfg->adapt_gain[i];
    }

    es_highpass_init(&ctrl->hp_filter, cfg->hp_cutoff, cfg->dt);
    es_lowpass_init(&ctrl->lp_filter, cfg->lp_cutoff, cfg->dt);

    return ctrl;
}

void es_multivariable_destroy(es_multivariable_controller_t *ctrl)
{
    free(ctrl);
}

/* ============================================================================
 * L5: Multi-variable ES step
 *
 * Inject vector perturbation, measure scalar cost, demodulate per-dimension:
 *   1. theta_i   = theta_hat_i + a_i * sin(omega_i * t + phi_i)
 *   2. J         = cost_func(theta_vec)
 *   3. HP filter J -> hp_out
 *   4. For each dimension i:
 *        demod_i   = hp_out * sin(omega_i * t)
 *        grad_est_i = LP(demod_i)
 *        theta_hat_i += dt * k_i * sign * grad_est_i
 *
 * The frequency separation property ensures that demodulation of channel i
 * correctly isolates gradient component i, even though all channels affect
 * the same scalar cost measurement.
 * ============================================================================
 */

double es_multivariable_step(es_multivariable_controller_t *ctrl)
{
    if (!ctrl || !ctrl->cost_func) return 0.0;

    int    n    = ctrl->dim;
    double dt   = ctrl->dt;
    double sign_correction = es_mode_sign(ctrl->mode);

    /* Step 1: Build perturbed parameter vector */
    double theta[ES_MAX_DIM];
    for (int i = 0; i < n; i++) {
        ctrl->dither_phase[i] += ctrl->dither_freq[i] * dt;
        if (ctrl->dither_phase[i] > 2.0 * M_PI)
            ctrl->dither_phase[i] -= 2.0 * M_PI;

        double dither_i = ctrl->dither_amp[i] * sin(ctrl->dither_phase[i]);
        theta[i] = ctrl->theta_hat[i] + dither_i;
    }

    /* Step 2: Measure cost */
    double cost = ctrl->cost_func(theta, n, ctrl->cost_data);
    ctrl->cost  = cost;

    /* Step 3: High-pass filter the cost. Prime state on first step. */
    double omega_h = ctrl->hp_filter.cutoff;
    double eta = ctrl->hp_filter.state;
    if (ctrl->status == ES_NOT_STARTED) {
        eta = cost;
        ctrl->hp_filter.state = eta;
    }
    eta += dt * (-omega_h * eta + omega_h * cost);
    ctrl->hp_filter.state = eta;
    double hp_out = cost - eta;

    /* Step 4: Per-dimension demodulation and integration */
    for (int i = 0; i < n; i++) {
        double sin_i = sin(ctrl->dither_phase[i]);

        /* Demodulate: multiply HP output by this channel's dither */
        double demod = hp_out * sin_i;
        ctrl->demod_signal[i] = demod;

        /* Low-pass filter the demodulated signal for this channel */
        /* Simple exponential moving average per channel */
        double omega_l = ctrl->lp_filter.cutoff;
        /* Per-channel averaging using a running average
         * that captures the DC component of demod_i */
        static double lp_state[ES_MAX_DIM] = {0.0};
        if (i < ES_MAX_DIM) {
            double alpha_lp = exp(-omega_l * dt);
            lp_state[i] = alpha_lp * lp_state[i] + (1.0 - alpha_lp) * demod;
            double grad_est_i = lp_state[i];

            /* Step 5: Parameter update */
            ctrl->theta_hat[i] += dt * ctrl->k_gain[i] * sign_correction * grad_est_i;
        }
    }

    /* Convergence: when gradient norm is small */
    ctrl->t += dt;

    double grad_norm = es_multivariable_gradient_norm(ctrl);
    if (grad_norm < ctrl->convergence_threshold) {
        ctrl->converged_iterations++;
        if (ctrl->converged_iterations > ctrl->convergence_samples)
            ctrl->status = ES_CONVERGED;
    } else {
        ctrl->converged_iterations = 0;
    }

    if (ctrl->status == ES_NOT_STARTED)
        ctrl->status = ES_CONVERGING;

    return cost;
}

double es_multivariable_run(es_multivariable_controller_t *ctrl,
                            double duration, es_cost_vector_t cost_func,
                            void *cost_data)
{
    if (!ctrl || !cost_func) return 0.0;

    ctrl->cost_func = cost_func;
    ctrl->cost_data = cost_data;
    ctrl->status    = ES_CONVERGING;

    double dt = ctrl->dt;
    long steps = (long)(duration / dt);
    double final_cost = 0.0;

    for (long i = 0; i < steps; i++) {
        final_cost = es_multivariable_step(ctrl);
    }

    return final_cost;
}

/* ============================================================================
 * Gradient norm and frequency validity
 * ============================================================================
 */

double es_multivariable_gradient_norm(const es_multivariable_controller_t *ctrl)
{
    if (!ctrl) return 0.0;

    double sum_sq = 0.0;
    for (int i = 0; i < ctrl->dim; i++) {
        sum_sq += ctrl->demod_signal[i] * ctrl->demod_signal[i];
    }
    return sqrt(sum_sq);
}

int es_multivariable_check_frequencies(const double *freqs, int dim)
{
    if (!freqs) return 0;            /* NULL input is invalid */
    if (dim < 2) return 1;          /* Single dimension: no harmonic conflicts possible */

    /* Check that no frequency is an integer multiple of another.
     * Check both f_i/f_j and f_j/f_i for harmonic ratios. */
    for (int i = 0; i < dim; i++) {
        for (int j = i + 1; j < dim; j++) {
            if (freqs[i] < 1e-12 || freqs[j] < 1e-12) return 0;

            /* Check both ratio directions */
            double ratio1 = freqs[i] / freqs[j];
            double nearest_int1 = round(ratio1);
            double ratio2 = freqs[j] / freqs[i];
            double nearest_int2 = round(ratio2);

            if (fabs(ratio1 - nearest_int1) < 0.01 ||
                fabs(ratio2 - nearest_int2) < 0.01) {
                return 0; /* Harmonic conflict detected */
            }
        }
    }

    return 1;
}

