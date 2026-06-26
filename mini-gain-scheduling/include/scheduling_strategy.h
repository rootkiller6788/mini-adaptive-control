#ifndef SCHEDULING_STRATEGY_H
#define SCHEDULING_STRATEGY_H

#include "gain_schedule.h"
#include "controller_design.h"

typedef enum {
    SS_NONE          = 0,
    SS_CONDITIONAL   = 1,
    SS_FADE_IN_OUT   = 2,
    SS_LINEAR_BLEND  = 3
} ss_bumpless_method_t;

typedef struct {
    ss_bumpless_method_t method;
    double fade_duration;
    double filter_time_constant;
    int    use_rate_limiter;
    double max_rate;
} bumpless_config_t;

typedef struct {
    double u_prev[GS_MAX_INPUT_DIM];
    double u_fade_prev[GS_MAX_INPUT_DIM];
    double fade_timer;
    int    is_fading;
    int    prev_region;
} bumpless_state_t;

typedef struct {
    gs_interp_method_t method;
    int poly_order;
    double spline_smoothing;
    double hysteresis_band;
} interp_config_t;

typedef struct {
    double theta_prev[GS_MAX_SCHED_DIM];
    double K_prev[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    double x_eq_prev[GS_MAX_STATE_DIM];
    double u_eq_prev[GS_MAX_INPUT_DIM];
    int    initialized;
    bumpless_state_t bumpless;
    interp_config_t interp_cfg;
} scheduling_state_t;

int ss_init(scheduling_state_t *state, const interp_config_t *icfg);
int ss_configure_bumpless(scheduling_state_t *state, const bumpless_config_t *bcfg);
int ss_schedule_with_bumpless(scheduling_state_t *state,
                               const gs_gain_schedule_t *gs,
                               const double *theta, int ntheta,
                               const double *x,
                               double dt,
                               gs_schedule_result_t *result,
                               double *u_out);
int ss_hysteresis_check(scheduling_state_t *state,
                         const double *theta_curr, const double *theta_prev,
                         int ntheta, double band);
int ss_interpolate_linear(const double *K_a, const double *K_b,
                          const double *xeq_a, const double *xeq_b,
                          const double *ueq_a, const double *ueq_b,
                          double alpha, int nx, int nu,
                          gs_schedule_result_t *result);
int ss_interpolate_spline(const controller_family_t *family,
                          const double *theta, int ntheta,
                          gs_schedule_result_t *result);
int ss_grid_automatic(const gs_grid_config_t *config,
                      gs_operating_point_t *points,
                      int *n_points);

#endif /* SCHEDULING_STRATEGY_H */