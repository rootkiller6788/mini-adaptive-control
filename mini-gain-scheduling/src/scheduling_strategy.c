/**
 * @file scheduling_strategy.c
 * @brief Practical scheduling strategies with bumpless transfer
 *
 * Implements scheduling state management, bumpless transfer
 * (fade-in/out, conditional switching, linear blending),
 * hysteresis-based region switching, interpolation configuration,
 * and automatic grid generation.
 *
 * L2: Bumpless transfer strategies
 * L5: Hysteresis switching, linear interpolation, spline interp
 * L7: Application-level scheduling policies
 *
 * Reference:
 *   Astrom & Wittenmark, "Adaptive Control" (2013), Chapter 14
 *   Morse, "Supervisory Control of Families of Linear Set-Point
 *     Controllers" (1996), IEEE TAC
 *   Hespanha & Morse, "Switching Between Stabilizing Controllers"
 *     (2002), Automatica
 */

#include <math.h>
#include <string.h>
#include "scheduling_strategy.h"
#include "matrix_utils.h"

/* ──── L2: Scheduling State Initialization ──── */

int ss_init(scheduling_state_t *state, const interp_config_t *icfg) {
    if (!state) return -1;
    memset(state, 0, sizeof(*state));
    if (icfg)
        state->interp_cfg = *icfg;
    else {
        state->interp_cfg.method = GS_INTERP_LINEAR;
        state->interp_cfg.poly_order = 3;
        state->interp_cfg.spline_smoothing = 0.0;
        state->interp_cfg.hysteresis_band = 0.01;
    }
    state->initialized = 0;
    state->bumpless.prev_region = -1;
    state->bumpless.fade_timer = 0.0;
    state->bumpless.is_fading = 0;
    return 0;
}

/* ──── L2: Bumpless Transfer Configuration ──── */

int ss_configure_bumpless(scheduling_state_t *state,
                          const bumpless_config_t *bcfg) {
    if (!state || !bcfg) return -1;
    state->bumpless.fade_timer = 0.0;
    state->bumpless.is_fading = 0;
    state->bumpless.prev_region = -1;
    return 0;
}

/* ──── L5: Main Scheduling with Bumpless Transfer ──── */

/**
 * ss_schedule_with_bumpless: Compute scheduled control signal
 * with bumpless transfer between operating regions.
 *
 * L2: Bumpless transfer prevents control signal discontinuities
 *     when the scheduling variable causes a switch between
 *     operating regions. This is critical for safety in
 *     aerospace applications (Stein, 1980).
 *
 * Methods:
 *   - SS_CONDITIONAL: only switch when hysteresis threshold crossed
 *   - SS_FADE_IN_OUT: fade old controller out while fading new in
 *   - SS_LINEAR_BLEND: interpolate between old and new
 *   - Rate limiting: enforce max rate of change on control signal
 */
int ss_schedule_with_bumpless(scheduling_state_t *state,
                               const gs_gain_schedule_t *gs,
                               const double *theta, int ntheta,
                               const double *x,
                               double dt,
                               gs_schedule_result_t *result,
                               double *u_out) {
    if (!state || !gs || !theta || !x || !result || !u_out) return -1;
    if (gs->n_points == 0) return -2;
    if (ntheta <= 0 || ntheta > GS_MAX_SCHED_DIM) return -3;

    /* Step 1: Compute scheduled controller at current theta */
    int ret = gs_schedule(gs, theta, ntheta, result);
    if (ret != 0) return ret;

    /* Step 2: Compute raw control (without bumpless) */
    double u_raw[GS_MAX_INPUT_DIM];
    gs_compute_control(result, x, u_raw);

    int new_region = result->active_region;

    /* Step 3: Apply bumpless transfer if region changed */
    if (state->initialized && new_region != state->bumpless.prev_region &&
        state->bumpless.prev_region >= 0) {

        /* Hysteresis check */
        if (state->interp_cfg.hysteresis_band > 0.0) {
            double dist = gs_sched_distance(theta, state->theta_prev, ntheta);
            /* If change is within hysteresis band, keep previous controller */
            if (dist < state->interp_cfg.hysteresis_band) {
                /* Use previous control with fade */
                for (int i = 0; i < result->nu; i++)
                    u_out[i] = state->bumpless.u_prev[i];
                state->bumpless.is_fading = 0;
                goto update_state;
            }
        }

        /* Initiate bumpless transfer */
        state->bumpless.is_fading = 1;
        state->bumpless.fade_timer = 0.0;

        /* Store previous control for fade */
        for (int i = 0; i < result->nu; i++)
            state->bumpless.u_fade_prev[i] = state->bumpless.u_prev[i];
    }

    /* Step 4: Apply active bumpless transfer */
    if (state->bumpless.is_fading) {
        double fade_duration = 0.5;  /* default 0.5 seconds */
        state->bumpless.fade_timer += dt;
        double alpha = state->bumpless.fade_timer / fade_duration;
        if (alpha >= 1.0) {
            alpha = 1.0;
            state->bumpless.is_fading = 0;
        }
        /* Blend: u = (1-alpha)*u_old + alpha*u_new */
        for (int i = 0; i < result->nu; i++) {
            double u_blend = (1.0 - alpha) * state->bumpless.u_fade_prev[i]
                           + alpha * u_raw[i];
            /* Rate limiter */
            if (state->bumpless.fade_timer > 0 && dt > 0) {
                double max_step = 1.0 * dt;  /* max rate = 1.0 units/sec */
                double step = u_blend - state->bumpless.u_prev[i];
                if (fabs(step) > max_step)
                    step = (step > 0) ? max_step : -max_step;
                u_out[i] = state->bumpless.u_prev[i] + step;
            } else {
                u_out[i] = u_blend;
            }
        }
    } else {
        /* No fading active: use raw control directly */
        for (int i = 0; i < result->nu; i++)
            u_out[i] = u_raw[i];
    }

update_state:
    /* Update state for next call */
    for (int i = 0; i < result->nu; i++)
        state->bumpless.u_prev[i] = u_out[i];
    for (int i = 0; i < ntheta; i++)
        state->theta_prev[i] = theta[i];
    for (int i = 0; i < result->nu * result->nx; i++)
        state->K_prev[i] = result->K[i];
    for (int i = 0; i < result->nx; i++)
        state->x_eq_prev[i] = result->x_eq[i];
    for (int i = 0; i < result->nu; i++)
        state->u_eq_prev[i] = result->u_eq[i];
    state->bumpless.prev_region = new_region;
    state->initialized = 1;

    return 0;
}

/* ──── L5: Hysteresis Switching ──── */

/**
 * ss_hysteresis_check: Check if scheduling variable has changed
 * enough to warrant a controller switch.
 *
 * L5: Hysteresis prevents chattering (rapid switching) between
 *     controllers when the scheduling variable oscillates near
 *     a region boundary. Returns 1 if switch is warranted.
 */
int ss_hysteresis_check(scheduling_state_t *state,
                         const double *theta_curr,
                         const double *theta_prev,
                         int ntheta, double band) {
    (void)state;
    if (!theta_curr || !theta_prev || ntheta <= 0) return 1;
    double dist = 0.0;
    for (int i = 0; i < ntheta; i++) {
        double d = theta_curr[i] - theta_prev[i];
        dist += d * d;
    }
    return (sqrt(dist) > band) ? 1 : 0;
}

/* ──── L5: Linear Interpolation of Controller Gains ──── */

int ss_interpolate_linear(const double *K_a, const double *K_b,
                          const double *xeq_a, const double *xeq_b,
                          const double *ueq_a, const double *ueq_b,
                          double alpha, int nx, int nu,
                          gs_schedule_result_t *result) {
    if (!K_a || !K_b || !xeq_a || !xeq_b || !ueq_a || !ueq_b || !result)
        return -1;
    if (nx <= 0 || nu <= 0 || alpha < 0.0 || alpha > 1.0) return -2;

    result->nx = nx; result->nu = nu; result->ny = nu;
    result->interp_error = 0.0;
    result->active_region = -1;

    for (int i = 0; i < nu * nx; i++)
        result->K[i] = (1.0 - alpha) * K_a[i] + alpha * K_b[i];
    for (int i = 0; i < nx; i++)
        result->x_eq[i] = (1.0 - alpha) * xeq_a[i] + alpha * xeq_b[i];
    for (int i = 0; i < nu; i++) {
        result->u_eq[i] = (1.0 - alpha) * ueq_a[i] + alpha * ueq_b[i];
        result->u_ff[i] = (1.0 - alpha) * ueq_a[i] + alpha * ueq_b[i];
    }
    for (int i = 0; i < nx * nu; i++)
        result->L[i] = 0.0;

    return 0;
}

/* ──── L5: Spline Interpolation of Controller Family ──── */

int ss_interpolate_spline(const controller_family_t *family,
                          const double *theta, int ntheta,
                          gs_schedule_result_t *result) {
    (void)ntheta;
    if (!family || !theta || !result || family->n_controllers < 2)
        return -1;

    /* Use the controller_interpolate as the core mechanism */
    local_controller_t ctrl;
    int ret = controller_interpolate(family, theta, GS_INTERP_SPLINE, &ctrl);
    if (ret != 0) return ret;

    result->nx = ctrl.nx; result->nu = ctrl.nu; result->ny = ctrl.ny;
    mat_copy(ctrl.K, result->K, ctrl.nu, ctrl.nx);
    mat_copy(ctrl.L, result->L, ctrl.nx, ctrl.ny);
    for (int i = 0; i < ctrl.nx; i++) result->x_eq[i] = 0.0;
    for (int i = 0; i < ctrl.nu; i++) { result->u_eq[i] = 0.0; result->u_ff[i] = 0.0; }
    result->interp_error = 0.0;
    result->active_region = 0;
    return 0;
}

/* ──── L5: Automatic Grid Generation ──── */

/**
 * ss_grid_automatic: Generate a uniformly-spaced grid of operating
 * points given a grid configuration.
 *
 * L5: Automatic grid generation is essential for practical gain
 *     scheduling. The grid density trades off accuracy against
 *     storage/design cost. This function generates the complete
 *     set of operating point coordinates.
 */
int ss_grid_automatic(const gs_grid_config_t *config,
                      gs_operating_point_t *points,
                      int *n_points) {
    if (!config || !points || !n_points) return -1;
    if (config->ntheta <= 0 || config->ntheta > GS_MAX_SCHED_DIM) return -2;

    /* Compute total number of grid points */
    int total = 1;
    for (int d = 0; d < config->ntheta; d++) {
        if (config->n_points[d] <= 0) return -3;
        total *= config->n_points[d];
    }
    if (total > GS_MAX_GRID_POINTS) return -4;

    /* Generate grid via lexicographic iteration */
    int idx = 0;
    /* Iterate over all grid points in Cartesian product */
    int counters[GS_MAX_SCHED_DIM] = {0};

    while (idx < total) {
        /* Compute theta values for this grid point */
        gs_operating_point_t *pt = &points[idx];
        memset(pt, 0, sizeof(*pt));
        pt->ntheta = config->ntheta;

        for (int d = 0; d < config->ntheta; d++) {
            double t_min = config->theta_min[d];
            double t_max = config->theta_max[d];
            int n_d = config->n_points[d];
            double frac = (n_d > 1) ? (double)counters[d] / (double)(n_d - 1) : 0.0;
            pt->theta[d] = t_min + frac * (t_max - t_min);
        }

        /* Advance counters */
        int carry = 1;
        for (int d = 0; d < config->ntheta && carry; d++) {
            counters[d]++;
            if (counters[d] >= config->n_points[d]) {
                counters[d] = 0;
            } else {
                carry = 0;
            }
        }
        idx++;
    }

    *n_points = total;
    return 0;
}
