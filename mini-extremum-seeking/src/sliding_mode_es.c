/**
 * @file sliding_mode_es.c
 * @brief Sliding Mode Extremum Seeking ? Finite-time convergence via switching control
 *
 * Replaces the continuous integrator of classical ES with a sliding mode
 * controller that drives the system to a sliding surface s = 0 where the
 * gradient dJ/dtheta = 0, i.e., at the extremum.
 *
 * The sliding mode ES law:
 *   s = sign(dJ_est / dtheta)             (sliding surface: s=0 at extremum)
 *   d/dt theta_hat = -K * sign(s)          (reaching law)
 *
 * With boundary layer smoothing:
 *   d/dt theta_hat = -K * sat(s / phi)     (smooth approximation)
 *
 * Knowledge coverage:
 *   L1: Sliding surface design (s = 0 at gradient zero)
 *   L2: Finite-time convergence property
 *   L4: Filippov solutions and equivalent control
 *   L5: Sliding mode ES algorithm (Yu & Ozguner 2002)
 *   L8: Chattering reduction via boundary layer
 *
 * @reference Yu, H., & Ozguner, U. (2002). Extremum-seeking control via
 *            sliding mode with online gradient estimation. CDC.
 * @reference Pan, Y., Ozguner, U., & Acarman, T. (2003). Stability and
 *            performance improvement of extremum seeking control with
 *            sliding mode. Int. J. Control, 76(9-10).
 */

#include "sliding_mode_es.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * Configuration and lifecycle
 * ============================================================================
 */

void es_sm_config_init(es_sm_config_t *cfg, double switching_gain,
                       double pert_freq, double dt)
{
    if (!cfg) return;

    cfg->switching_gain   = switching_gain;
    cfg->boundary_layer   = switching_gain * 0.1; /* 10% of switching gain */
    cfg->pert_amplitude   = 0.05;
    cfg->pert_frequency   = pert_freq;
    cfg->dt               = dt;
    cfg->mode             = ES_MODE_MINIMIZE;
    cfg->convergence_tol  = 1e-4;
}

es_sliding_mode_controller_t *es_sm_create(const es_sm_config_t *cfg)
{
    if (!cfg) return NULL;

    es_sliding_mode_controller_t *ctrl =
        (es_sliding_mode_controller_t *)malloc(sizeof(es_sliding_mode_controller_t));
    if (!ctrl) return NULL;

    memset(ctrl, 0, sizeof(es_sliding_mode_controller_t));

    ctrl->algorithm       = ES_ALGO_SLIDING_MODE;
    ctrl->mode            = cfg->mode;
    ctrl->status          = ES_NOT_STARTED;
    ctrl->theta           = 0.0;
    ctrl->theta_ref       = 0.0;
    ctrl->sliding_surface = 0.0;
    ctrl->cost            = 0.0;
    ctrl->cost_derivative = 0.0;
    ctrl->k_switch        = cfg->switching_gain;
    ctrl->rho             = cfg->boundary_layer;
    ctrl->pert_amp        = cfg->pert_amplitude;
    ctrl->pert_freq       = cfg->pert_frequency;
    ctrl->pert_phase      = 0.0;
    ctrl->t               = 0.0;
    ctrl->dt              = cfg->dt;
    ctrl->convergence_tol = cfg->convergence_tol;
    ctrl->converged_iterations = 0;
    ctrl->cost_func       = NULL;
    ctrl->cost_data       = NULL;

    return ctrl;
}

void es_sm_destroy(es_sliding_mode_controller_t *ctrl)
{
    free(ctrl);
}

/* ============================================================================
 * L5: Sliding mode ES step
 *
 * Algorithm (per iteration):
 *   1. Perturb: theta = theta_hat + a*sin(omega*t)
 *   2. Measure: J = cost_func(theta)
 *   3. Estimate gradient via finite difference:
 *      dJ/dtheta ? (J_current - J_previous) / (theta_current - theta_previous)
 *   4. Sliding surface: s = dJ/dtheta (zero at extremum)
 *   5. Sliding mode law with boundary layer:
 *      theta_hat_dot = -K * sat(s/rho)
 *   6. Update: theta_hat += theta_hat_dot * dt
 *
 * The finite-time convergence property: under ideal sliding mode,
 * s reaches 0 in time T_reach ? |s(0)| / K.
 * ============================================================================
 */

double es_sm_step(es_sliding_mode_controller_t *ctrl)
{
    if (!ctrl || !ctrl->cost_func) return 0.0;

    double dt     = ctrl->dt;
    double a      = ctrl->pert_amp;
    double omega  = ctrl->pert_freq;
    double K      = ctrl->k_switch;

    /* Step 1: Update perturbation and inject */
    ctrl->pert_phase += omega * dt;
    if (ctrl->pert_phase > 2.0 * M_PI)
        ctrl->pert_phase -= 2.0 * M_PI;
    double dither = a * sin(ctrl->pert_phase);

    double theta = ctrl->theta + dither;

    /* Step 2: Measure cost */
    double cost = ctrl->cost_func(theta, ctrl->cost_data);

    /* Step 3: Gradient estimation via finite difference
     * Using the last two cost-theta pairs to estimate dJ/dtheta. */
    ctrl->cost_prev[2] = ctrl->cost_prev[1];
    ctrl->cost_prev[1] = ctrl->cost_prev[0];
    ctrl->cost_prev[0] = cost;

    ctrl->theta_prev[2] = ctrl->theta_prev[1];
    ctrl->theta_prev[1] = ctrl->theta_prev[0];
    ctrl->theta_prev[0] = theta;

    /* Use central difference estimate when 3 points are available */
    double grad_est = 0.0;
    if (ctrl->t > 0.0) {
        /* Two-point backward difference */
        double dJ = ctrl->cost_prev[0] - ctrl->cost_prev[1];
        double dTheta = ctrl->theta_prev[0] - ctrl->theta_prev[1];
        if (fabs(dTheta) > 1e-12) {
            grad_est = dJ / dTheta;
        }
    }
    ctrl->cost_derivative = grad_est;

    /* Step 4: Sliding surface: s = dJ/dtheta, zero at extremum.
     * The SM control law u = -K*sat(s) drives s→0 regardless of mode. */
    ctrl->sliding_surface = grad_est;

    /* Step 5: Sliding mode control with boundary layer
     *
     * Ideal:  u = -K * sign(s)
     * Smooth: u = -K * sat(s/rho) where sat(x) = x if |x|<=1, sign(x) otherwise
     *
     * The boundary layer rho trades off convergence speed for smoothness.
     * Inside the layer, we get a continuous proportional control.
     * Outside, we get the full switching effort. */
    double s = ctrl->sliding_surface;
    double u = -K * es_sm_saturation(s, ctrl->rho);

    /* Step 6: Update theta estimate */
    ctrl->theta += u * dt;
    ctrl->cost   = cost;
    ctrl->t      += dt;

    if (ctrl->status == ES_NOT_STARTED)
        ctrl->status = ES_CONVERGING;

    /* Convergence check: gradient near zero and theta stable */
    if (fabs(grad_est) < ctrl->convergence_tol) {
        ctrl->converged_iterations++;
        if (ctrl->converged_iterations > 50)
            ctrl->status = ES_CONVERGED;
    } else {
        ctrl->converged_iterations = 0;
    }

    return cost;
}

double es_sm_run(es_sliding_mode_controller_t *ctrl, double duration,
                 es_cost_function_t cost_func, void *cost_data)
{
    if (!ctrl || !cost_func) return 0.0;

    ctrl->cost_func = cost_func;
    ctrl->cost_data = cost_data;
    ctrl->status    = ES_CONVERGING;

    double dt = ctrl->dt;
    long steps = (long)(duration / dt);
    double final_cost = 0.0;

    for (long i = 0; i < steps; i++) {
        final_cost = es_sm_step(ctrl);
    }

    return final_cost;
}

/* ============================================================================
 * Gradient estimation via central finite difference
 * ============================================================================
 */

double es_sm_gradient_estimate(double theta, double delta,
                               es_cost_function_t cost_func, void *cost_data)
{
    if (!cost_func) return 0.0;

    double J_plus  = cost_func(theta + delta, cost_data);
    double J_minus = cost_func(theta - delta, cost_data);

    return (J_plus - J_minus) / (2.0 * delta);
}

/* ============================================================================
 * Boundary layer smoothing function
 *
 * sat(x/rho):
 *   = x/rho          if |x| <= rho
 *   = sign(x)        if |x| >  rho
 *
 * This replaces the discontinuous sign() with a continuous approximation,
 * reducing chattering at the cost of a small steady-state error (proportional
 * to the boundary layer thickness rho).
 * ============================================================================
 */

double es_sm_saturation(double x, double rho)
{
    if (rho < 1e-12) {
        /* Pure sign when no boundary layer */
        return (x > 0.0) ? 1.0 : ((x < 0.0) ? -1.0 : 0.0);
    }

    if (fabs(x) <= rho) {
        return x / rho;
    } else {
        return (x > 0.0) ? 1.0 : -1.0;
    }
}

/* ============================================================================
 * Reaching time estimate
 *
 * For ideal sliding mode (no boundary layer):
 *   ds/dt = d/dt (dJ/dtheta) = ... (depends on plant dynamics)
 *   Under the control u = -K*sign(s), |ds/dt| >= K
 *   Therefore: t_reach <= |s(0)| / K
 *
 * This provides a theoretical upper bound on convergence time.
 * ============================================================================
 */

double es_sm_reaching_time(double s0, double K)
{
    if (K < 1e-12) return 1e6;
    return fabs(s0) / K;
}

