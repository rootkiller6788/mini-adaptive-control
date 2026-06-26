/**
 * @file lpv_system.h
 * @brief Linear Parameter-Varying (LPV) system representation
 *
 * LPV systems generalize linear time-invariant (LTI) systems by allowing
 * the state-space matrices to depend on a time-varying parameter vector
 * theta(t). This provides a unified framework for gain scheduling analysis
 * and synthesis.
 *
 * Reference:
 *   Apkarian & Gahinet, "A Convex Characterization of Gain-Scheduled
 *     H-infinity Controllers" (1995), IEEE TAC
 *   Shamma, "Analysis and Design of Gain Scheduled Control Systems"
 *     (1988), PhD Thesis, MIT
 */

#ifndef LPV_SYSTEM_H
#define LPV_SYSTEM_H

#include "gain_schedule.h"

#define LPV_MAX_BASIS 16
#define LPV_MAX_VERTICES 32

typedef enum {
    LPV_AFFINE     = 0,
    LPV_POLYTOPIC  = 1,
    LPV_GRID_BASED = 2,
    LPV_LFT        = 3
} lpv_representation_t;

typedef struct {
    int nx, nu, ny, np;
    double A0[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B0[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C0[GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double D0[GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
    double A_i[LPV_MAX_BASIS][GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B_i[LPV_MAX_BASIS][GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C_i[LPV_MAX_BASIS][GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double D_i[LPV_MAX_BASIS][GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
    double theta_min[LPV_MAX_BASIS];
    double theta_max[LPV_MAX_BASIS];
} lpv_affine_t;

typedef struct {
    int nx, nu, ny;
    int n_vertices;
    double A_v[LPV_MAX_VERTICES][GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B_v[LPV_MAX_VERTICES][GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C_v[LPV_MAX_VERTICES][GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double D_v[LPV_MAX_VERTICES][GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
} lpv_polytopic_t;

typedef struct {
    int nx, nu, ny;
    int n_grid;
    int ntheta;
    double theta_grid[GS_MAX_GRID_POINTS][GS_MAX_SCHED_DIM];
    double A_grid[GS_MAX_GRID_POINTS][GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B_grid[GS_MAX_GRID_POINTS][GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double C_grid[GS_MAX_GRID_POINTS][GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    double D_grid[GS_MAX_GRID_POINTS][GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
} lpv_grid_t;

typedef struct {
    lpv_representation_t type;
    int nx, nu, ny;
    union {
        lpv_affine_t    affine;
        lpv_polytopic_t polytopic;
        lpv_grid_t      grid;
    } rep;
} lpv_system_t;

/* L1: LPV System Initialization */
int lpv_affine_init(lpv_system_t *sys, int nx, int nu, int ny, int np);
int lpv_affine_set_nominal(lpv_system_t *sys, const double *A0, const double *B0,
                           const double *C0, const double *D0);
int lpv_affine_set_variation(lpv_system_t *sys, int i,
                             const double *A_i, const double *B_i,
                             const double *C_i, const double *D_i);
int lpv_affine_set_param_bounds(lpv_system_t *sys, int i, double min_val, double max_val);
int lpv_polytopic_init(lpv_system_t *sys, int nx, int nu, int ny, int n_vertices);
int lpv_polytopic_set_vertex(lpv_system_t *sys, int v,
                             const double *A, const double *B,
                             const double *C, const double *D);
int lpv_grid_init(lpv_system_t *sys, int nx, int nu, int ny, int ntheta);
int lpv_grid_add_point(lpv_system_t *sys, const double *theta,
                       const double *A, const double *B,
                       const double *C, const double *D);

/* L2: LPV System Operations */
int lpv_evaluate(const lpv_system_t *sys, const double *theta,
                 double *A_out, double *B_out, double *C_out, double *D_out);
int lpv_sim_step(const lpv_system_t *sys, const double *theta,
                 const double *x, const double *u, double dt, double *x_next);
int lpv_sim_rk4(const lpv_system_t *sys, const double *theta,
                const double *x, const double *u, double dt, double *x_next);
int lpv_state_transition(const lpv_system_t *sys, const double *theta,
                         double dt, double *Phi_out);
int lpv_grid_to_affine(const lpv_system_t *grid_sys, lpv_system_t *affine_sys);
int lpv_affine_to_polytopic(const lpv_system_t *affine_sys, lpv_system_t *polytopic_sys);
void lpv_free(lpv_system_t *sys);

#endif /* LPV_SYSTEM_H */
