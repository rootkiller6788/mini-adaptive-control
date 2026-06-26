/**
 * @file gain_schedule.h
 * @brief Core gain scheduling data structures and API
 *
 * Gain scheduling is a nonlinear control design methodology where a
 * family of linear controllers is designed at multiple operating points
 * (equilibria), and the controller parameters are varied ("scheduled")
 * as a function of a measured scheduling variable.
 *
 * Reference:
 *   Astrom & Wittenmark, "Adaptive Control" (2013), Chapter 9
 *   Shamma & Athans, "Analysis of Gain Scheduled Control for
 *     Nonlinear Plants" (1990), IEEE TAC
 *   Rugh & Shamma, "Research on Gain Scheduling" (2000), Automatica
 *
 * @author mini-gain-scheduling
 * @date 2026-06-18
 */

#ifndef GAIN_SCHEDULE_H
#define GAIN_SCHEDULE_H

#include <stddef.h>
#include <stdint.h>

/* ──── L1: Core Definitions ──── */

#define GS_MAX_SCHED_DIM 8
#define GS_MAX_GRID_POINTS 512
#define GS_MAX_STATE_DIM 32
#define GS_MAX_INPUT_DIM 16
#define GS_MAX_OUTPUT_DIM 16

/**
 * @brief Scheduling interpolation method
 *
 * L1: Defines how controller parameters are computed between
 *     grid points in the scheduling space.
 */
typedef enum {
    GS_INTERP_NEAREST    = 0,
    GS_INTERP_LINEAR     = 1,
    GS_INTERP_PCHIP      = 2,
    GS_INTERP_POLYNOMIAL = 3,
    GS_INTERP_SPLINE     = 4,
    GS_INTERP_TP_MODEL   = 5
} gs_interp_method_t;

/**
 * @brief Scheduling variable type classification
 *
 * L1: Distinguishes fast vs. slow scheduling variables.
 */
typedef enum {
    GS_VAR_SLOW      = 0,
    GS_VAR_FAST      = 1,
    GS_VAR_MEASURED  = 2,
    GS_VAR_ESTIMATED = 3
} gs_sched_var_type_t;

/**
 * @brief Operating point definition (L1 core definition)
 *
 * An operating point (trim condition) is defined by an equilibrium
 * (x_eq, u_eq, y_eq) of the nonlinear system f(x_eq, u_eq) = 0,
 * parameterized by the scheduling variable theta.
 *
 * L3: The local linearization at this point is stored as the
 *     state-space matrices (A, B, C, D).
 */
typedef struct {
    double theta[GS_MAX_SCHED_DIM];
    double x_eq[GS_MAX_STATE_DIM];
    double u_eq[GS_MAX_INPUT_DIM];
    double y_eq[GS_MAX_OUTPUT_DIM];
    double A[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C[GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double D[GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
    double K[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    double L[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    int nx;
    int nu;
    int ny;
    int ntheta;
} gs_operating_point_t;

/**
 * @brief Gain scheduling grid configuration (L1 definition)
 *
 * The grid defines the set of operating points in the scheduling
 * space where local controllers are designed.
 */
typedef struct {
    double theta_min[GS_MAX_SCHED_DIM];
    double theta_max[GS_MAX_SCHED_DIM];
    int    n_points[GS_MAX_SCHED_DIM];
    int    ntheta;
    int    uniform_spacing;
} gs_grid_config_t;

/**
 * @brief Gain schedule — the complete scheduled controller (L1 central struct)
 *
 * A gain schedule is a family of linear controllers parameterized
 * by a scheduling variable theta.
 */
typedef struct {
    gs_operating_point_t points[GS_MAX_GRID_POINTS];
    int n_points;
    gs_interp_method_t interp_method;
    gs_sched_var_type_t var_type;
    char sched_var_names[GS_MAX_SCHED_DIM][32];
    double P_global[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    int has_global_lyapunov;
    double rate_bound;
    double stability_margins[GS_MAX_GRID_POINTS];
    int n_stability_margins;
} gs_gain_schedule_t;

/**
 * @brief Scheduling result — controller output for a given theta
 */
typedef struct {
    double K[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    double L[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    double x_eq[GS_MAX_STATE_DIM];
    double u_eq[GS_MAX_INPUT_DIM];
    double u_ff[GS_MAX_INPUT_DIM];
    int nx, nu, ny;
    double interp_error;
    int active_region;
} gs_schedule_result_t;

/* ──── L2: Core Concepts API ──── */

/**
 * Initialize a gain schedule.
 * L2: Creates the empty container for the "divide and conquer"
 *     decomposition of nonlinear control into linear designs
 *     at grid points plus interpolation.
 */
int gs_init(gs_gain_schedule_t *gs, int ntheta,
            gs_sched_var_type_t var_type, gs_interp_method_t method);

/**
 * Add an operating point to the gain schedule.
 * L2: Each point = one "local linear world" where a linear
 *     controller is valid. Together they form the grid.
 */
int gs_add_operating_point(gs_gain_schedule_t *gs,
                           const gs_operating_point_t *point);

/**
 * Schedule: compute controller at a given scheduling variable.
 * L2: The runtime mapping theta -> (K, x_eq, u_eq) that
 *     implements the nonlinear controller via interpolation.
 */
int gs_schedule(const gs_gain_schedule_t *gs, const double *theta,
                int ntheta, gs_schedule_result_t *result);

/**
 * Compute the control signal u from scheduled gains.
 * L2: u = u_eq - K*(x - x_eq) + u_ff
 */
int gs_compute_control(const gs_schedule_result_t *result,
                       const double *x, double *u);

/**
 * Validate the gain schedule for correctness.
 * L4: Checks frozen-time stability at each grid point.
 */
int gs_validate(const gs_gain_schedule_t *gs);

/**
 * Euclidean distance in scheduling space.
 */
double gs_sched_distance(const double *a, const double *b, int dim);

/**
 * Free all resources.
 */
void gs_free(gs_gain_schedule_t *gs);

#endif /* GAIN_SCHEDULE_H */
