/**
 * @file controller_design.h
 * @brief Local controller design and interpolation for gain scheduling
 */

#ifndef CONTROLLER_DESIGN_H
#define CONTROLLER_DESIGN_H

#include "gain_schedule.h"
#include "lpv_system.h"
#include "stability.h"

typedef enum {
    CTRL_LQR            = 0,
    CTRL_POLE_PLACE     = 1,
    CTRL_LQG            = 2,
    CTRL_H2             = 3,
    CTRL_OBSERVER_BASED = 4
} ctrl_design_method_t;

typedef struct {
    double Q[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double R[GS_MAX_INPUT_DIM * GS_MAX_INPUT_DIM];
    double N[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    int has_cross_term;
} lqr_params_t;

typedef struct {
    double desired_poles[GS_MAX_STATE_DIM * 2];
    int    n_poles;
    int    use_robust_assign;
} pole_place_params_t;

typedef struct {
    double L[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    double A_obs[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    int    is_stable;
    double observer_poles[GS_MAX_STATE_DIM * 2];
    int    n_poles;
} observer_result_t;

typedef struct {
    ctrl_design_method_t method;
    double K[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    double L[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    double N_ff[GS_MAX_INPUT_DIM * GS_MAX_OUTPUT_DIM];
    double A_cl[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B_cl[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C_cl[GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double gain_margin;
    double phase_margin;
    double lqr_cost;
    int nx, nu, ny;
} local_controller_t;

typedef struct {
    local_controller_t controllers[GS_MAX_GRID_POINTS];
    double theta_values[GS_MAX_GRID_POINTS][GS_MAX_SCHED_DIM];
    int    n_controllers;
    int    ntheta;
    int    nx, nu, ny;
} controller_family_t;

/* L5: Controller Design API */
int design_lqr(const double *A, const double *B, const lqr_params_t *params, int nx, int nu, double *K_out, double *P_out);
int design_pole_placement(const double *A, const double *B, const pole_place_params_t *params, int nx, int nu, double *K_out);
int design_observer(const double *A, const double *C, const pole_place_params_t *params, int nx, int ny, observer_result_t *result);
int design_lqg(const double *A, const double *B, const double *C, const lqr_params_t *lqr, const double *W, const double *V, int nx, int nu, int ny, double dt, local_controller_t *ctrl);
int design_local_controller(const double *A, const double *B, const double *C, const double *D, ctrl_design_method_t method, const lqr_params_t *lqr_params, const pole_place_params_t *pp_params, int nx, int nu, int ny, local_controller_t *ctrl);
int controller_family_init(controller_family_t *family, int ntheta, int nx, int nu, int ny);
int controller_family_add(controller_family_t *family, const double *theta, const local_controller_t *ctrl);
int controller_interpolate(const controller_family_t *family, const double *theta, gs_interp_method_t method, local_controller_t *ctrl_out);
int controller_family_validate(const controller_family_t *family);
double controller_stability_radius(const local_controller_t *ctrl);

#endif /* CONTROLLER_DESIGN_H */