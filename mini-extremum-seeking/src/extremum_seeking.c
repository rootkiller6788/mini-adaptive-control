/**
 * @file extremum_seeking.c
 * @brief Core implementation: filters, perturbation, controller lifecycle
 *
 * Implements the foundational building blocks for all ES variants:
 * - Low-pass and high-pass filters (L2)
 * - Perturbation signal generator (L2)
 * - Controller initialization and lifecycle (L3)
 * - Time-scale separation validation (L4)
 *
 * @reference Krstic, M., & Wang, H. H. (2000). Automatica, 36(4).
 * @reference Tan, Y., et al. (2010). Extremum seeking from 1922 to 2010. CCDC.
 */

#include "extremum_seeking.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L2: Low-pass filter ? First-order continuous/discrete realization
 *
 * Transfer function: H(s) = omega_c / (s + omega_c)
 * State-space: dz/dt = -omega_c*z + omega_c*u, y = z
 * Bilinear transform (Tustin) discrete:
 *   z[k] = ((2-omega_c*dt)/(2+omega_c*dt))*z[k-1] + (omega_c*dt/(2+omega_c*dt))*(u[k]+u[k-1])
 *
 * Simplified forward Euler: y[k] = alpha*y[k-1] + (1-alpha)*u[k]
 *   alpha = exp(-omega_c * dt) ? 1 - omega_c*dt for small dt
 * ============================================================================
 */

void es_lowpass_init(es_lowpass_filter_t *filter, double cutoff, double dt)
{
    if (!filter) return;

    filter->state  = 0.0;
    filter->cutoff = cutoff;
    filter->y      = 0.0;

    /* Compute discrete filter coefficient via exact discretization.
     * alpha = exp(-omega_c * dt) preserves the DC gain exactly. */
    if (cutoff > 0.0 && dt > 0.0) {
        filter->alpha = exp(-cutoff * dt);
    } else if (cutoff <= 0.0) {
        filter->alpha = 0.0;  /* All-pass: y = u */
    } else {
        filter->alpha = 1.0;  /* Zero hold: y stays at initial value */
    }
}

double es_lowpass_update(es_lowpass_filter_t *filter, double input)
{
    if (!filter) return 0.0;

    /* y[k] = alpha * y[k-1] + (1 - alpha) * u[k]
     * Derivation: exact discretization of dz/dt = -omega_c*z + omega_c*u
     * via zero-order hold on input. */
    filter->state = filter->alpha * filter->state + (1.0 - filter->alpha) * input;
    filter->y     = filter->state;

    return filter->y;
}

/* ============================================================================
 * L2: High-pass filter ? DC-blocking gradient extraction
 *
 * Transfer function: H(s) = s / (s + omega_h)
 * State-space (observable canonical):
 *   dz/dt = -omega_h*z + u
 *   y     = -omega_h*z + u
 *
 * Forward Euler discretization:
 *   z[k] = (1 - omega_h*dt)*z[k-1] + dt*u[k-1]
 *   y[k] = u[k] - omega_h*z[k]
 *
 * The HP filter is critical for removing the DC component of the cost,
 * isolating the gradient-correlated oscillation caused by the dither.
 * ============================================================================
 */

void es_highpass_init(es_highpass_filter_t *filter, double cutoff, double dt)
{
    (void)dt; /* Reserved for future Tustin discretization parameter */
    if (!filter) return;

    filter->state      = 0.0;
    filter->output     = 0.0;
    filter->cutoff     = cutoff;
    filter->prev_input = 0.0;
}

double es_highpass_update(es_highpass_filter_t *filter, double input)
{
    if (!filter) return 0.0;

    double omega_h = filter->cutoff;

    if (omega_h <= 0.0) {
        /* Bypass mode: no filtering */
        filter->output = input;
        filter->prev_input = input;
        return input;
    }

    /* Forward Euler discretization of dz/dt = -omega_h*z + u:
     * z[k] = (1 - omega_h*dt)*z[k-1] + dt*u[k-1]
     * y[k] = u[k] - omega_h*z[k]
     *
     * Uses dt=0.01 as default when not set by caller context.
     * For accurate Tustin discretization, the caller should provide
     * the actual dt via the controller's step function. */
    double dt_actual = 0.01;
    double prev_u = filter->prev_input;

    filter->state   = (1.0 - omega_h * dt_actual) * filter->state + dt_actual * prev_u;
    filter->output  = input - omega_h * filter->state;
    filter->prev_input = input;

    return filter->output;
}

/* ============================================================================
 * L2: Perturbation signal generator ? Dither waveforms
 *
 * Generates the excitation (dither) signal used for gradient estimation.
 * Four supported waveform types provide different trade-offs:
 * - Sine: Smooth, well-analyzed by averaging theory, most common
 * - Square: Maximal gradient information per amplitude (binary extremes)
 * - Triangle: Balances smoothness with sharper gradient discrimination
 * - Stochastic: Random noise for stochastic ES (L8)
 *
 * Quadrature signal (cosine for sine dither) is used in synchronous
 * demodulation for gradient estimation.
 * ============================================================================
 */

void es_perturbation_init(es_perturbation_t *pert, es_perturb_type_t type,
                          double amp, double freq, double dt)
{
    if (!pert) return;

    pert->type       = type;
    pert->amplitude  = amp;
    pert->frequency  = freq;
    pert->phase      = 0.0;
    pert->value      = 0.0;
    pert->quadrature = (type == ES_PERTURB_SINE) ? amp : 0.0;
    pert->dt         = dt;
}

double es_perturbation_update(es_perturbation_t *pert)
{
    if (!pert) return 0.0;

    double amp  = pert->amplitude;
    double freq = pert->frequency;
    double dt   = pert->dt;

    /* Advance phase: phi[k+1] = phi[k] + omega*dt */
    pert->phase += freq * dt;

    /* Wrap phase to [-pi, pi] to prevent floating-point accumulation */
    double phi = pert->phase;
    while (phi > M_PI)  phi -= 2.0 * M_PI;
    while (phi < -M_PI) phi += 2.0 * M_PI;
    pert->phase = phi;

    /* Generate perturbation value based on waveform type */
    switch (pert->type) {
        case ES_PERTURB_SINE:
            pert->value      = amp * sin(phi);
            pert->quadrature = amp * cos(phi);
            break;

        case ES_PERTURB_SQUARE:
            /* Square wave: sign of sine, with zero crossing at phi=0,pi */
            pert->value      = (sin(phi) >= 0.0) ? amp : -amp;
            pert->quadrature = 0.0;
            break;

        case ES_PERTURB_TRIANGLE:
            /* Triangle wave: linear rise/fall within each half-period
             * Normalized phi to [0, 2*pi]:
             *   0 to pi:   2*amp/pi * phi - amp       (rising)
             *   pi to 2*pi: -2*amp/pi * phi + 3*amp   (falling) */
            {
                double phi_norm = phi;
                if (phi_norm < 0.0) phi_norm += 2.0 * M_PI;
                if (phi_norm < M_PI) {
                    pert->value = (2.0 * amp / M_PI) * phi_norm - amp;
                } else {
                    pert->value = (-2.0 * amp / M_PI) * phi_norm + 3.0 * amp;
                }
            }
            pert->quadrature = 0.0;
            break;

        case ES_PERTURB_STOCHASTIC:
            /* Box-Muller transform for Gaussian random perturbation.
             * Uses simple deterministic pseudo-random for reproducibility. */
            {
                /* Simple LCG: X_{n+1} = (1664525*X_n + 1013904223) mod 2^32 */
                static unsigned int seed = 123456789;
                seed = 1664525u * seed + 1013904223u;
                double u1 = (double)(seed >> 16) / 65536.0;
                double u2 = (double)((seed * 1103515245u + 12345u) >> 16) / 65536.0;
                /* Box-Muller: Z = sqrt(-2*ln(u1)) * cos(2*pi*u2) */
                double r  = sqrt(-2.0 * log(u1 + 1e-12));
                double theta_rand = 2.0 * M_PI * u2;
                pert->value      = amp * r * cos(theta_rand);
                pert->quadrature = 0.0;
            }
            break;
    }

    return pert->value;
}

/* ============================================================================
 * L3: Controller initialization and lifecycle
 * ============================================================================
 */

void es_controller_init(es_controller_t *ctrl, es_algorithm_t algorithm,
                        es_mode_t mode, double theta0, double dt)
{
    if (!ctrl) return;

    memset(ctrl, 0, sizeof(es_controller_t));

    ctrl->algorithm   = algorithm;
    ctrl->mode        = mode;
    ctrl->status      = ES_NOT_STARTED;
    ctrl->theta_hat   = theta0;
    ctrl->cost        = 0.0;
    ctrl->t           = 0.0;
    ctrl->dt          = dt;
    ctrl->convergence_threshold = 1e-4;
    ctrl->converged_iterations  = 0;
    ctrl->cost_func   = NULL;
    ctrl->cost_data   = NULL;
    ctrl->history_index = 0;
    ctrl->history_len   = ES_HISTORY_MAX;

    /* Initialize with classical ES defaults */
    double omega = 10.0; /* Base dither frequency, rad/s */

    es_perturbation_init(&ctrl->dither, ES_PERTURB_SINE,
                         0.1, omega, dt); /* a = 0.1, omega = 10 */

    es_highpass_init(&ctrl->hp_filter, omega * 0.5, dt);  /* omega_h = 0.5*omega */
    es_lowpass_init(&ctrl->lp_filter, omega * 2.0, dt);   /* omega_l = 2*omega */

    ctrl->k_gain      = 0.5;  /* Adaptation gain */
    ctrl->demod_signal = 0.0;
    ctrl->prev_theta_hat = theta0;
}

void es_reset(es_controller_t *ctrl)
{
    if (!ctrl) return;

    double theta0 = ctrl->theta_hat;
    es_controller_init(ctrl, ctrl->algorithm, ctrl->mode, theta0, ctrl->dt);
}

void es_set_cost_function(es_controller_t *ctrl, es_cost_function_t cost_func,
                          void *user_data)
{
    if (!ctrl) return;
    ctrl->cost_func = cost_func;
    ctrl->cost_data = user_data;
}

double es_mode_sign(es_mode_t mode)
{
    /* Krstic & Wang (2000): theta_hat_dot = -k * xi for minimization.
     *   minimize: update against gradient direction → sign = -1.0
     *   maximize: update with gradient direction    → sign = +1.0 */
    return (mode == ES_MODE_MINIMIZE) ? -1.0 : 1.0;
}

int es_verify_timescale_separation(double omega_l, double omega,
                                   double omega_h, double k_gain)
{
    /* Time-scale separation condition:
     *   omega_h < omega < omega_l  (frequencies)
     *   k_gain < omega             (adaptation slower than dither)
     *
     * Each condition must have a minimum separation ratio (typically > 3). */

    const double MIN_RATIO = 3.0;

    if (omega_h <= 0.0 || omega <= 0.0 || omega_l <= 0.0)
        return 0;

    if (omega <= omega_h * MIN_RATIO)
        return 0;  /* omega must be sufficiently larger than omega_h */

    if (omega_l <= omega * MIN_RATIO)
        return 0;  /* omega_l must be sufficiently larger than omega */

    if (k_gain >= omega / MIN_RATIO)
        return 0;  /* Adaptation must be slower than dither */

    return 1;
}

/* ============================================================================
 * L5: Core ES step ? Classical perturbation-based gradient estimation
 *
 * This implements the canonical extremum seeking loop (Krstic & Wang, 2000):
 *
 *   1. Inject perturbation: theta = theta_hat + a*sin(omega*t)
 *   2. Measure cost:       J = f(theta)
 *   3. High-pass filter:   eta_dot = -omega_h*eta + omega_h*J
 *   4. Demodulate:         xi = (J - eta) * sin(omega*t)
 *   5. Integrate:          theta_hat_dot = k * sign * xi
 *                          (sign: +1 for minimize, -1 for maximize)
 *
 * Averaging theory (L4): For omega >> system dynamics, the average of
 * theta_hat_dot approximates k*a^2/2 * sign * dJ/dtheta.
 * ============================================================================
 */

double es_step(es_controller_t *ctrl)
{
    if (!ctrl) return 0.0;
    if (!ctrl->cost_func) {
        /* No cost function set ? return current cost */
        return ctrl->cost;
    }

    double dt     = ctrl->dt;
    double a      = ctrl->dither.amplitude;
    double k      = ctrl->k_gain;
    double sign   = es_mode_sign(ctrl->mode);

    /* Step 1: Generate perturbation signal */
    double dither = es_perturbation_update(&ctrl->dither);
    double sin_t  = (ctrl->dither.type == ES_PERTURB_SINE)
                    ? sin(ctrl->dither.phase)
                    : (dither / a); /* Normalize for demodulation */

    /* Step 2: Compute perturbed parameter and measure cost */
    double theta = ctrl->theta_hat + dither;
    double cost  = ctrl->cost_func(theta, ctrl->cost_data);
    ctrl->cost   = cost;

    /* Step 3: High-pass filter the cost to remove DC.
     * On first step, prime the HP state with initial cost to avoid
     * large transient that would push theta in wrong direction.
     * HP filter: dz/dt = -omega_h*z + omega_h*J, y = J - z */
    double omega_h = ctrl->hp_filter.cutoff;
    double eta     = ctrl->hp_filter.state;
    if (ctrl->status == ES_NOT_STARTED) {
        eta = cost;  /* Prime HP state with first cost measurement */
        ctrl->hp_filter.state = eta;
    }
    double eta_dot = -omega_h * eta + omega_h * cost;
    eta            = eta + dt * eta_dot;
    ctrl->hp_filter.state = eta;

    /* HP output: J - eta (the oscillatory component) */
    double hp_out = cost - eta;

    /* Step 4: Demodulate: multiply HP output by dither sinusoid */
    ctrl->demod_signal = hp_out * sin_t;

    /* Step 5: Low-pass filter the demodulated signal (noise rejection) */
    double xi = es_lowpass_update(&ctrl->lp_filter, ctrl->demod_signal);

    /* Step 6: Integrator: theta_hat_dot = k * sign * xi */
    ctrl->theta_hat += dt * k * sign * xi;

    /* Step 7: Check convergence */
    ctrl->prev_theta_hat = ctrl->theta_hat;

    /* History logging */
    if (ctrl->history_index < ctrl->history_len) {
        ctrl->theta_history[ctrl->history_index] = ctrl->theta_hat;
        ctrl->cost_history[ctrl->history_index]  = cost;
        ctrl->history_index++;
    }

    /* Advance time */
    ctrl->t += dt;

    /* Update status */
    if (ctrl->status == ES_NOT_STARTED)
        ctrl->status = ES_CONVERGING;

    return cost;
}

es_convergence_t es_check_convergence(es_controller_t *ctrl)
{
    if (!ctrl) return ES_NOT_STARTED;

    double dtheta = fabs(ctrl->theta_hat - ctrl->prev_theta_hat);

    if (dtheta < ctrl->convergence_threshold) {
        ctrl->converged_iterations++;
        if (ctrl->converged_iterations > 100) {
            ctrl->status = ES_CONVERGED;
            return ES_CONVERGED;
        }
    } else {
        ctrl->converged_iterations = 0;
    }

    return ctrl->status;
}

