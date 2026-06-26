/**
 * @file discrete_es.c
 * @brief Discrete-time Extremum Seeking for sampled-data / digital control
 *
 * Continuous-time ES requires analog implementation; discrete-time ES
 * is designed for digital microcontrollers with fixed sampling period Ts.
 * The discretization uses forward/backward Euler and Tustin methods
 * to convert continuous filter designs to difference equations.
 *
 * Knowledge coverage:
 *   L1: Discrete-time ES definition
 *   L5: Discrete-time ES algorithm (Nesic et al. 2010)
 *   L2: Nyquist sampling condition for dither frequency
 */

#include "discrete_es.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * Configuration and lifecycle
 * ============================================================================
 */

void es_discrete_config_init(es_discrete_config_t *cfg, double omega, double Ts)
{
    if (!cfg) return;

    /* Nyquist check: omega must be < pi/Ts */
    if (omega >= M_PI / Ts) {
        omega = M_PI / (Ts * 2.0); /* Set to half Nyquist as safe default */
    }

    cfg->amp            = 0.1;
    cfg->omega          = omega;
    cfg->hp_cutoff      = omega / 5.0;
    cfg->lp_cutoff      = omega * 5.0;
    cfg->adapt_gain     = omega / 20.0;
    cfg->Ts             = Ts;
    cfg->mode           = ES_MODE_MINIMIZE;
    cfg->convergence_tol = 1e-4;
    cfg->convergence_samples = 50;
}

es_discrete_controller_t *es_discrete_create(const es_discrete_config_t *cfg)
{
    if (!cfg) return NULL;

    es_discrete_controller_t *ctrl =
        (es_discrete_controller_t *)malloc(sizeof(es_discrete_controller_t));
    if (!ctrl) return NULL;

    memset(ctrl, 0, sizeof(es_discrete_controller_t));

    ctrl->algorithm        = ES_ALGO_DISCRETE;
    ctrl->mode             = cfg->mode;
    ctrl->status           = ES_NOT_STARTED;
    ctrl->theta_hat_k      = 0.0;
    ctrl->theta_k          = 0.0;
    ctrl->cost_k           = 0.0;
    ctrl->hp_filter_state  = 0.0;
    ctrl->lp_filter_state  = 0.0;
    ctrl->hp_cutoff        = cfg->hp_cutoff;
    ctrl->lp_cutoff        = cfg->lp_cutoff;
    ctrl->amp              = cfg->amp;
    ctrl->omega            = cfg->omega;
    ctrl->phase            = 0.0;
    ctrl->k_gain           = cfg->adapt_gain;
    ctrl->demod_k          = 0.0;
    ctrl->k                = 0;
    ctrl->Ts               = cfg->Ts;
    ctrl->cost_func        = NULL;
    ctrl->cost_data        = NULL;

    return ctrl;
}

void es_discrete_destroy(es_discrete_controller_t *ctrl)
{
    free(ctrl);
}

/* ============================================================================
 * L5: Discrete-time ES step
 *
 * Discrete ES equations (forward Euler discretization of classical ES):
 *
 *   theta[k]   = theta_hat[k] + a*sin(omega*k*Ts)
 *   J[k]       = cost_func(theta[k])
 *   HP[k]      = b0*J[k] + b1*J[k-1] - a1*HP[k-1]        (Tustin HP)
 *   demod[k]   = HP[k] * sin(omega*k*Ts)
 *   LP[k]      = alpha*LP[k-1] + (1-alpha)*demod[k]       (exponential LP)
 *   theta_hat[k+1] = theta_hat[k] + Ts*k*sign*LP[k]
 *
 * The discrete integrator uses Ts as the step size, and the adaptation
 * gain k must satisfy k*Ts < 1 for stability.
 * ============================================================================
 */

double es_discrete_step(es_discrete_controller_t *ctrl)
{
    if (!ctrl || !ctrl->cost_func) return 0.0;

    double Ts    = ctrl->Ts;
    double a     = ctrl->amp;
    double omega = ctrl->omega;
    double k     = ctrl->k_gain;
    double sign  = es_mode_sign(ctrl->mode);

    /* Step 1: Perturbation at discrete time k */
    ctrl->phase += omega * Ts;
    if (ctrl->phase > 2.0 * M_PI) ctrl->phase -= 2.0 * M_PI;
    double dither = a * sin(ctrl->phase);

    ctrl->theta_k = ctrl->theta_hat_k + dither;

    /* Step 2: Cost measurement */
    double J_k = ctrl->cost_func(ctrl->theta_k, ctrl->cost_data);
    ctrl->cost_k = J_k;

    /* Step 3: Discrete high-pass filter (Tustin discretization)
     *
     * Continuous: H(s) = s / (s + omega_h)
     * Tustin: s -> (2/Ts) * (z-1)/(z+1)
     *
     * H(z) = (2*(1 - z^{-1})/Ts) / (2*(1 - z^{-1})/Ts + omega_h)
     *      = (1 - z^{-1}) / (1 - gamma_h * z^{-1})
     *
     * where gamma_h = (2 - omega_h*Ts)/(2 + omega_h*Ts)
     *
     * Difference equation:
     *   HP[k] = gamma_h * HP[k-1] + (1 - gamma_h) * (J[k] - J[k-1])
     *
     * But we use the existing state-based HP for simplicity:
     *   HP_state += Ts * (-omega_h * HP_state + omega_h * J)
     *   HP_out = J - HP_state
     */
    double omega_h = ctrl->hp_cutoff;
    ctrl->hp_filter_state += Ts * (-omega_h * ctrl->hp_filter_state + omega_h * J_k);
    double hp_out = J_k - ctrl->hp_filter_state;

    /* Step 4: Demodulation */
    double sin_k = sin(ctrl->phase);
    ctrl->demod_k = hp_out * sin_k;

    /* Step 5: Discrete low-pass filter
     *
     * Continuous: H(s) = omega_l/(s + omega_l)
     * Discrete (exponential): LP[k] = alpha * LP[k-1] + (1-alpha) * demod[k]
     *   alpha = exp(-omega_l * Ts)
     */
    double omega_l = ctrl->lp_cutoff;
    double alpha = exp(-omega_l * Ts);
    ctrl->lp_filter_state = alpha * ctrl->lp_filter_state
                          + (1.0 - alpha) * ctrl->demod_k;

    /* Step 6: Discrete integrator */
    ctrl->theta_hat_k += Ts * k * sign * ctrl->lp_filter_state;

    /* Increment sample counter */
    ctrl->k++;

    if (ctrl->status == ES_NOT_STARTED)
        ctrl->status = ES_CONVERGING;

    return J_k;
}

double es_discrete_run(es_discrete_controller_t *ctrl, int N,
                       es_cost_function_t cost_func, void *cost_data)
{
    if (!ctrl || !cost_func) return 0.0;

    ctrl->cost_func = cost_func;
    ctrl->cost_data = cost_data;
    ctrl->status    = ES_CONVERGING;

    double final_cost = 0.0;
    for (int i = 0; i < N; i++) {
        final_cost = es_discrete_step(ctrl);
    }

    return final_cost;
}

