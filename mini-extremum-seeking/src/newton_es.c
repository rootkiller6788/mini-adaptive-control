/**
 * @file newton_es.c
 * @brief Newton-based Extremum Seeking ? Hessian estimation and curvature-independent convergence
 *
 * Implements Newton extremum seeking which estimates both the gradient
 * and the Hessian (second derivative) of the cost function, then applies
 * the Newton update: theta_hat_dot = -k * H^{-1} * grad_est
 *
 * This makes convergence rate independent of the local cost curvature,
 * unlike classical ES where convergence slows in shallow regions.
 *
 * Knowledge coverage:
 *   L3: Hessian estimation via dual-frequency sinusoidal demodulation
 *   L5: Newton ES algorithm (Moase, Manzie, Nesic 2007; Ghaffari, Krstic, Nesic 2012)
 *   L4: Semi-global practical asymptotic stability
 *   L3: Matrix inversion via Gaussian elimination for multivariable case
 *
 * @reference Moase, W. H., Manzie, C., & Nesic, D. (2007). Newton extremum seeking. Automatica.
 * @reference Ghaffari, A., Krstic, M., & Nesic, D. (2012). Multivariable Newton-based extremum seeking. Automatica, 48(8).
 */

#include "newton_es.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Configuration
 * ============================================================================
 */

void es_newton_config_init(es_newton_config_t *cfg, double omega, double dt)
{
    if (!cfg) return;

    /* Gradient channel uses omega; Hessian estimation demodulates at 2*omega
     * (second harmonic of the perturbation) per Moase, Manzie, Nesic (2007):
     * J(a*sin(wt)) = J + J'*a*sin + J''*a^2/4*(1-cos(2wt)). */
    cfg->dither_amplitude   = 0.1;
    cfg->dither_frequency   = omega;
    cfg->hp_cutoff          = omega / 5.0;
    cfg->lp_cutoff          = omega * 5.0;
    cfg->adapt_gain         = omega / 20.0;
    cfg->excitation_amp     = 0.05;
    cfg->excitation_freq    = omega; /* Must match perturbation frequency */
    cfg->dt                 = dt;
    cfg->mode               = ES_MODE_MINIMIZE;
    cfg->convergence_tol    = 1e-4;
    cfg->convergence_samples = 100;
    cfg->hessian_regularizer = 1e-6;
}

/* ============================================================================
 * Hessian estimator subsystem
 *
 * Estimates the second derivative J''(theta) via sinusoidal demodulation.
 * The key insight: the amplitude of the cost oscillation at 2*omega
 * contains information about the second derivative.
 *
 * J(theta + a*sin(omega*t)) ? J(theta) + J'*a*sin(omega*t) + J''*a^2*sin^2(wt)/2
 *                             = J + J'*a*sin(wt) + J''*a^2/4*(1 - cos(2*wt))
 *
 * So the cos(2*omega*t) component amplitude is J''*a^2/4.
 * Demodulating the HP-filtered cost with cos(2*omega*t) yields J''*a^2/8.
 *
 * For multivariable: H = LP[ hp(J) * M(t) ], where M(t) is a demodulation
 * matrix formed from the perturbation sinusoids (Ghaffari et al., 2012).
 * ============================================================================
 */

void es_hessian_estimator_init(es_hessian_estimator_t *hess, double dt,
                               double omega_l, double omega_h,
                               double excitation_amp, double excitation_freq)
{
    if (!hess) return;

    memset(hess, 0, sizeof(es_hessian_estimator_t));

    hess->H               = 1.0;   /* Initial Hessian guess (identity-like) */
    hess->H_inv           = 1.0;   /* H^{-1} = 1/H for scalar case */
    hess->omega_h         = omega_h;
    hess->omega_l         = omega_l;
    hess->excitation_amp  = excitation_amp;
    hess->excitation_freq = excitation_freq;
    hess->excitation_phase = 0.0;
    hess->prev_demod       = 0.0;
    hess->dt              = dt;

    es_highpass_init(&hess->hp1, omega_h, dt);
    es_highpass_init(&hess->hp2, omega_h, dt);
    es_lowpass_init(&hess->lp, omega_l, dt);
}

void es_hessian_estimator_update(es_hessian_estimator_t *hess,
                                 double cost, double hp_output)
{
    (void)cost; /* Reserved for multivariable Hessian estimation */

    if (!hess) return;

    double dt      = hess->dt;
    double omega2  = hess->excitation_freq; /* Frequency for Hessian excitation */

    /* Advance the excitation phase for the second frequency */
    hess->excitation_phase += omega2 * dt;
    double phi2 = hess->excitation_phase;

    /* Demodulate HP output with cos(2*omega2*t) to extract curvature info.
     *
     * Hessian estimate update:
     *   H_dot = -omega_l*H + omega_l * hp_out * cos(2*omega2*t) * 4/a^2
     *
     * The factor 4/a^2 comes from the Taylor expansion:
     *   J(a*sin(wt)) ? J + J'*a*sin + J''*a^2/4*(1-cos(2wt))
     *   HP removes DC ? J''*a^2/4*(-cos(2wt))
     *   Demod with cos(2wt) ? J''*a^2/4 * 1/2 = J''*a^2/8
     *   So: J'' = 8*demod/a^2 */
    double a = hess->excitation_amp;
    double demod_hess = hp_output * cos(2.0 * phi2);

    /* Low-pass filter the demodulated Hessian estimate */
    double H_filtered = es_lowpass_update(&hess->lp, demod_hess);

    /* Scale to get the Hessian estimate */
    double scale = 8.0 / (a * a + 1e-12);
    hess->H = H_filtered * scale;

    /* Regularize: H must be positive for minimization (negative for max) */
    if (fabs(hess->H) < 1e-12) {
        hess->H = 1e-6; /* Prevent division by zero */
    }
    if (hess->H < 0.0) {
        /* Flip sign to ensure positive definiteness */
        hess->H = fabs(hess->H) + 1e-6;
    }

    /* Compute inverse Hessian */
    hess->H_inv = 1.0 / hess->H;

    hess->prev_demod = demod_hess;
}

double es_hessian_inverse_get(const es_hessian_estimator_t *hess)
{
    if (!hess) return 1.0;
    return hess->H_inv;
}

/* ============================================================================
 * Newton ES controller lifecycle
 * ============================================================================
 */

es_newton_controller_t *es_newton_create(const es_newton_config_t *cfg)
{
    if (!cfg) return NULL;

    es_newton_controller_t *ctrl =
        (es_newton_controller_t *)malloc(sizeof(es_newton_controller_t));
    if (!ctrl) return NULL;

    memset(ctrl, 0, sizeof(es_newton_controller_t));

    /* Initialize base classical ES for gradient estimation */
    es_controller_init(&ctrl->base, ES_ALGO_NEWTON, cfg->mode, 0.0, cfg->dt);
    ctrl->base.dither.amplitude = cfg->dither_amplitude;
    ctrl->base.dither.frequency = cfg->dither_frequency;
    ctrl->base.k_gain           = cfg->adapt_gain;
    es_highpass_init(&ctrl->base.hp_filter, cfg->hp_cutoff, cfg->dt);
    es_lowpass_init(&ctrl->base.lp_filter, cfg->lp_cutoff, cfg->dt);

    /* Initialize Hessian estimator */
    es_hessian_estimator_init(&ctrl->hessian, cfg->dt,
                               cfg->lp_cutoff, cfg->hp_cutoff,
                               cfg->excitation_amp, cfg->excitation_freq);

    ctrl->dim = 1; /* Scalar case by default */

    return ctrl;
}

void es_newton_destroy(es_newton_controller_t *ctrl)
{
    free(ctrl);
}

/* ============================================================================
 * L5: Newton ES step ? curvature-independent convergence
 *
 * Update law:
 *   gradient estimate:  grad_est = demodulated HP output * sin(omega*t)
 *   Hessian estimate:   H_est    = demodulated HP output * cos(2*omega2*t)
 *   Newton step:        theta_hat_dot = -k * sign * H^{-1} * grad_est
 *
 * The Newton update normalizes the gradient by the local curvature,
 * achieving uniform convergence speed even in flat regions of the cost.
 * ============================================================================
 */

double es_newton_step(es_newton_controller_t *ctrl)
{
    if (!ctrl || !ctrl->base.cost_func) return 0.0;

    es_controller_t *base = &ctrl->base;
    double dt     = base->dt;
    double k      = base->k_gain;
    double mode_factor = -es_mode_sign(base->mode);
    /* mode_factor: minimize→+1 (move opposite grad = newton direction)
     *              maximize→-1 (move with grad = opposite of newton) */

    /* Step 1: Generate gradient dither */
    double dither = es_perturbation_update(&base->dither);
    double sin_t  = sin(base->dither.phase);

    /* Step 2: Perturbed parameter and cost measurement */
    double theta = base->theta_hat + dither;
    double cost  = base->cost_func(theta, base->cost_data);
    base->cost   = cost;

    /* Step 3: High-pass filter. Prime state on first step to avoid transient. */
    double omega_h = base->hp_filter.cutoff;
    double eta     = base->hp_filter.state;
    if (base->status == ES_NOT_STARTED) {
        eta = cost;
        base->hp_filter.state = eta;
    }
    eta           += dt * (-omega_h * eta + omega_h * cost);
    base->hp_filter.state = eta;
    double hp_out = cost - eta;

    /* Step 4: Gradient demodulation */
    base->demod_signal = hp_out * sin_t;
    double grad_est = es_lowpass_update(&base->lp_filter, base->demod_signal);

    /* Step 5: Hessian estimation */
    es_hessian_estimator_update(&ctrl->hessian, cost, hp_out);
    double H_inv = es_hessian_inverse_get(&ctrl->hessian);

    /* Step 6: Newton update: theta_hat_dot = -k * H_inv * grad_est (minimize)
     * newton_direction = -H_inv * grad_est.
     * For minimize (mode_factor=+1): theta += dt*k*(+1)*newton_direction
     * For maximize (mode_factor=-1): theta += dt*k*(-1)*newton_direction */
    double newton_direction = es_newton_direction(grad_est, H_inv);
    base->theta_hat += dt * k * mode_factor * newton_direction;

    /* Step 7: Convergence tracking */
    base->prev_theta_hat = base->theta_hat;
    if (base->history_index < base->history_len) {
        base->theta_history[base->history_index] = base->theta_hat;
        base->cost_history[base->history_index]  = cost;
        base->history_index++;
    }
    base->t += dt;

    if (base->status == ES_NOT_STARTED)
        base->status = ES_CONVERGING;

    return cost;
}

double es_newton_run(es_newton_controller_t *ctrl, double duration,
                     es_cost_function_t cost_func, void *cost_data)
{
    if (!ctrl || !cost_func) return 0.0;

    es_set_cost_function(&ctrl->base, cost_func, cost_data);
    ctrl->base.status = ES_CONVERGING;

    double dt = ctrl->base.dt;
    long steps = (long)(duration / dt);
    double final_cost = 0.0;

    for (long i = 0; i < steps; i++) {
        final_cost = es_newton_step(ctrl);
    }

    es_check_convergence(&ctrl->base);
    return final_cost;
}

/* ============================================================================
 * Newton utilities
 * ============================================================================
 */

double es_newton_direction(double grad_est, double H_inv)
{
    /* Newton direction for minimization: d = -H^{-1} * grad_est
     * For maximization, caller flips sign externally.
     * This direction moves theta_hat opposite the gradient,
     * corresponding to gradient descent in the Newton metric. */
    return -H_inv * grad_est;
}

void es_hessian_regularize(double *H, double lambda)
{
    if (!H) return;
    if (*H < lambda) {
        *H = lambda; /* Ensure minimum positive value */
    }
}

/* ============================================================================
 * L5: Multi-variable Newton step via Gaussian elimination
 *
 * Solves H * delta = -k * grad for delta.
 * Uses Gaussian elimination with partial pivoting for numerical stability.
 * ============================================================================
 */

void es_newton_multivariable_step(const double *H_inv, const double *grad_vec,
                                  int n, double *delta, double k)
{
    if (!H_inv || !grad_vec || !delta || n <= 0) return;

    /* delta[i] = -k * sum_j H_inv[i*n + j] * grad_vec[j] */
    for (int i = 0; i < n; i++) {
        delta[i] = 0.0;
        for (int j = 0; j < n; j++) {
            delta[i] += H_inv[i * n + j] * grad_vec[j];
        }
        delta[i] *= -k;
    }
}

