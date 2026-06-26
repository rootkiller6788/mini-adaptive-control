/**
 * @file classical_es.c
 * @brief Classical perturbation-based Extremum Seeking implementation
 *
 * Implements the foundational ES algorithm of Krstic & Wang (2000) with
 * complete analysis tools including gradient estimation, curvature estimation,
 * residual estimation, and averaging theory predictions.
 *
 * Knowledge coverage:
 *   L4: Averaging theorem application and drift rate prediction
 *   L5: Classical ES algorithm with configurable parameters
 *   L3: Curvature estimation via demodulation amplitude analysis
 */

#include "classical_es.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Configuration initialization with time-scale separation defaults
 * ============================================================================
 */

void es_classical_config_init(es_classical_config_t *cfg, double omega, double dt)
{
    if (!cfg) return;

    /* Default time-scale separation:
     *   omega_h = omega / 5    (HP filter 5x slower than dither)
     *   omega_l = omega * 5    (LP filter 5x faster than dither)
     *   k       = omega / 20   (adaptation 20x slower than dither)
     *
     * This gives ratio omega_l/omega_h = 25, well above the minimum 10. */
    cfg->dither_amplitude  = 0.1;
    cfg->dither_frequency  = omega;
    cfg->hp_cutoff         = omega / 5.0;
    cfg->lp_cutoff         = omega * 5.0;
    cfg->adapt_gain        = omega / 20.0;
    cfg->dt                = dt;
    cfg->mode              = ES_MODE_MINIMIZE;
    cfg->convergence_tol   = 1e-4;
    cfg->convergence_samples = 100;
}

/* ============================================================================
 * Controller creation and destruction
 * ============================================================================
 */

es_controller_t *es_classical_create(const es_classical_config_t *cfg)
{
    if (!cfg) return NULL;

    es_controller_t *ctrl = (es_controller_t *)malloc(sizeof(es_controller_t));
    if (!ctrl) return NULL;

    /* Initialize base controller */
    es_controller_init(ctrl, ES_ALGO_CLASSICAL, cfg->mode, 0.0, cfg->dt);

    /* Override with classical ES specific parameters */
    ctrl->dither.amplitude  = cfg->dither_amplitude;
    ctrl->dither.frequency  = cfg->dither_frequency;
    ctrl->dither.type       = ES_PERTURB_SINE;

    es_highpass_init(&ctrl->hp_filter, cfg->hp_cutoff, cfg->dt);
    es_lowpass_init(&ctrl->lp_filter, cfg->lp_cutoff, cfg->dt);

    ctrl->k_gain              = cfg->adapt_gain;
    ctrl->convergence_threshold = cfg->convergence_tol;
    ctrl->converged_iterations  = 0;

    /* Verify time-scale separation */
    if (!es_verify_timescale_separation(cfg->lp_cutoff, cfg->dither_frequency,
                                        cfg->hp_cutoff, cfg->adapt_gain)) {
        fprintf(stderr, "WARNING: Time-scale separation condition violated.\n");
        fprintf(stderr, "  omega_h=%.3f < omega=%.3f < omega_l=%.3f, k=%.3f << omega=%.3f\n",
                cfg->hp_cutoff, cfg->dither_frequency,
                cfg->lp_cutoff, cfg->adapt_gain, cfg->dither_frequency);
    }

    return ctrl;
}

void es_classical_destroy(es_controller_t *ctrl)
{
    free(ctrl);
}

/* ============================================================================
 * Classical ES run loop
 * ============================================================================
 */

double es_classical_run(es_controller_t *ctrl, double duration,
                        es_cost_function_t cost_func, void *cost_data)
{
    if (!ctrl || !cost_func) return 0.0;

    es_set_cost_function(ctrl, cost_func, cost_data);
    ctrl->status = ES_CONVERGING;

    double dt = ctrl->dt;
    long steps = (long)(duration / dt);
    double final_cost = 0.0;

    for (long i = 0; i < steps; i++) {
        final_cost = es_step(ctrl);
    }

    /* Final convergence check */
    es_check_convergence(ctrl);

    return final_cost;
}

/* ============================================================================
 * L4: Gradient estimation ? Averaging theory in practice
 *
 * According to the averaging theorem, for sufficiently high dither frequency,
 * the demodulated signal xi averaged over one dither period provides an
 * unbiased estimate of the true cost gradient scaled by a^2/2:
 *
 *   avg(xi) ? (a^2/2) * dJ/dtheta
 *
 * Therefore: dJ/dtheta_est = 2 * avg(xi) / a^2
 * ============================================================================
 */

double es_classical_gradient_estimate(const es_controller_t *ctrl)
{
    if (!ctrl || ctrl->history_index < 2) return 0.0;

    /* Compute the period of the dither signal in samples */
    double period = 2.0 * M_PI / ctrl->dither.frequency;
    int period_samples = (int)(period / ctrl->dt);
    if (period_samples < 1) period_samples = 1;

    /* Average the demodulated signal over the most recent period */
    int start_idx = ctrl->history_index - period_samples;
    if (start_idx < 0) start_idx = 0;

    double sum = 0.0;
    int count = 0;
    for (int i = start_idx; i < ctrl->history_index; i++) {
        sum += ctrl->demod_signal;
        count++;
    }

    if (count == 0) return 0.0;

    double avg_demod = sum / (double)count;
    double a = ctrl->dither.amplitude;

    /* Gradient estimate from averaging: grad ? 2*avg(xi) / a^2 */
    double grad_est = 2.0 * avg_demod / (a * a + 1e-12);

    return grad_est;
}

/* ============================================================================
 * L3: Curvature estimation ? Second derivative via demodulation analysis
 *
 * The amplitude of the cost oscillation at the perturbation frequency
 * is proportional to the magnitude of the gradient. The amplitude of the
 * oscillation at twice the perturbation frequency (second harmonic)
 * encodes the second derivative (curvature).
 *
 * J''(theta_hat) ? amplitude of cost at 2*omega / a^2
 *
 * This uses a simple harmonic analysis of the cost history over one
 * dither period to extract the 2*omega component.
 * ============================================================================
 */

double es_classical_curvature_estimate(const es_controller_t *ctrl)
{
    if (!ctrl || ctrl->history_index < 10) return 0.0;

    double omega = ctrl->dither.frequency;
    double period = 2.0 * M_PI / omega;
    int period_samples = (int)(period / ctrl->dt);
    if (period_samples < 2) return 0.0;

    int start_idx = ctrl->history_index - period_samples;
    if (start_idx < 0) start_idx = 0;
    /* Harmonic analysis for the 2*omega component.
     * Compute: integral of J(t) * cos(2*omega*t) over one period.
     * Approximation: sum(J[k] * cos(2*omega*k*dt) * dt) / period */
    double re = 0.0; /* real part (cosine harmonic) */
    double im = 0.0; /* imaginary part (sine harmonic) */
    double dt = ctrl->dt;

    for (int i = start_idx; i < ctrl->history_index; i++) {
        double t_rel = (double)(i - start_idx) * dt;
        double cos_2w = cos(2.0 * omega * t_rel);
        double sin_2w = sin(2.0 * omega * t_rel);
        re += ctrl->cost_history[i] * cos_2w * dt;
        im += ctrl->cost_history[i] * sin_2w * dt;
    }

    re /= period;
    im /= period;

    /* Amplitude at 2*omega: sqrt(re^2 + im^2) * 2 */
    double amp_2w = 2.0 * sqrt(re * re + im * im);

    /* Curvature: J'' ? 4 * amp_2w / a^2 (via Taylor expansion of J) */
    double a = ctrl->dither.amplitude;
    double curvature = 4.0 * amp_2w / (a * a + 1e-12);

    return curvature;
}

/* ============================================================================
 * L4: Residual estimation ? How far from the true extremum?
 *
 * At steady state, the ES loop oscillates around the extremum with
 * amplitude proportional to the dither amplitude and the local curvature:
 *
 *   residual ? a^2 * |J'''| / (8 * J''^2) + higher-order terms
 *
 * In practice, we estimate the residual from the cost oscillation amplitude:
 *   residual ? sqrt(2 * cost_oscillation_amplitude / |J''_est|)
 * ============================================================================
 */

double es_classical_residual_estimate(const es_controller_t *ctrl)
{
    if (!ctrl || ctrl->history_index < 10) return 1e10;

    /* Compute the RMS oscillation amplitude of the cost */
    int n = ctrl->history_index;
    double cost_mean = 0.0;
    for (int i = 0; i < n; i++) {
        cost_mean += ctrl->cost_history[i];
    }
    cost_mean /= (double)n;

    double cost_var = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = ctrl->cost_history[i] - cost_mean;
        cost_var += diff * diff;
    }
    cost_var /= (double)n;
    double cost_rms = sqrt(cost_var);

    /* Estimate curvature at current point */
    double curvature = es_classical_curvature_estimate(ctrl);
    if (fabs(curvature) < 1e-12) return 1e10;

    /* Residual from quadratic approximation:
     * J(theta) ? J(theta*) + J''(theta*)/2 * (theta - theta*)^2
     * cost_rms ? |J''|/2 * residual^2
     * residual ? sqrt(2 * cost_rms / |J''|) */
    double residual = sqrt(2.0 * cost_rms / fabs(curvature));

    return residual;
}

/* ============================================================================
 * L4: Averaging theory ? Drift rate prediction
 *
 * The averaged dynamics of theta_hat follow:
 *   d/dt theta_hat_avg = -(k * a^2 / 2) * sign * dJ/dtheta
 *
 * This predicts the effective gradient descent rate.
 * ============================================================================
 */

double es_averaging_drift_rate(double grad, double a, double k)
{
    /* According to averaging theory:
     *   drift = -k * a^2 / 2 * grad
     *
     * Derivation (Krstic & Wang 2000, Theorem 1):
     *   avg[d/dt theta_hat] = k * avg[(J - eta)*sin(omega*t)]
     *   = k * avg[J*sin(omega*t)] (since eta ? mean(J))
     *   = k * a/2 * dJ/dtheta      (Taylor: J ? J(theta_hat) + J'*a*sin(wt))
     *   = k * a^2/2 * dJ/dtheta     (sin^2 average = 1/2)
     */
    return -k * a * a / 2.0 * grad;
}

double es_timescale_separation_ratio(double omega_l, double omega_h)
{
    if (omega_h < 1e-12) return 1e6;
    return omega_l / omega_h;
}

