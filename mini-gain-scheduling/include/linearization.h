/**
 * @file linearization.h
 * @brief Linearization methods for nonlinear systems
 *
 * Gain scheduling requires a family of linear models obtained by
 * linearizing the nonlinear plant at a set of operating points.
 * This module provides multiple linearization strategies.
 *
 * L3: Mathematical structure of Jacobian linearization
 * L5: Algorithmic methods for different linearization approaches
 *
 * Reference:
 *   Leith & Leithead, "Survey of Gain-Scheduling Analysis & Design"
 *     (2000), Int. J. Control
 *   Khalil, "Nonlinear Systems" (2002), Chapter 12
 */

#ifndef LINEARIZATION_H
#define LINEARIZATION_H

#include "gain_schedule.h"

/* Maximum nonlinear function dimension */
#define NL_MAX_DIM 32

/* Central difference perturbation step */
#define JACOBIAN_EPS 1e-6

/* Richardson extrapolation order */
#define RICHARDSON_ORDER 4

/**
 * @brief Nonlinear system function signature
 *
 * L3: The nonlinear system is defined as dx/dt = f(x, u).
 *     The function pointer allows any nonlinear system to be
 *     plugged in for linearization.
 */
typedef void (*nl_dynamics_func)(const double *x, const double *u,
                                  double *dxdt, void *user_data);

/**
 * @brief Nonlinear output function signature
 *        y = h(x, u)
 */
typedef void (*nl_output_func)(const double *x, const double *u,
                                double *y, void *user_data);

/**
 * @brief Nonlinear system descriptor
 *
 * L3: Encapsulates a general nonlinear system
 *       dx/dt = f(x, u)
 *       y     = h(x, u)
 *     ready for linearization.
 */
typedef struct {
    int nx;  /* state dimension */
    int nu;  /* input dimension */
    int ny;  /* output dimension */
    nl_dynamics_func f;
    nl_output_func   h;
    void *user_data;
} nonlinear_system_t;

/**
 * @brief Linearization result
 *
 * L3: Contains the state-space matrices of the linearized system
 *     at a specific operating point.
 */
typedef struct {
    double A[NL_MAX_DIM * NL_MAX_DIM];
    double B[NL_MAX_DIM * NL_MAX_DIM];
    double C[NL_MAX_DIM * NL_MAX_DIM];
    double D[NL_MAX_DIM * NL_MAX_DIM];
    double x_eq[NL_MAX_DIM];
    double u_eq[NL_MAX_DIM];
    double y_eq[NL_MAX_DIM];
    int nx, nu, ny;
    double residual_norm;  /* ||f(x_eq, u_eq)|| ¡ª should be ~0 */
} linearization_result_t;

/**
 * @brief Velocity-based linearization state
 *
 * L5: Velocity-based linearization (Leith & Leithead, 1998)
 *     linearizes the time-derivative dynamics rather than
 *     the state dynamics. This avoids the hidden coupling
 *     terms problem of classical gain scheduling.
 *
 *     Classical:  delta_x_dot = A*delta_x + B*delta_u
 *     Velocity:   x_ddot = A*x_dot + B*u_dot
 *                  (with appropriate state augmentation)
 */
typedef struct {
    nonlinear_system_t plant;
    double v_equil[NL_MAX_DIM];      /* velocity equilibrium */
    double a_equil[NL_MAX_DIM * NL_MAX_DIM];  /* A matrix at vel eq */
    double b_equil[NL_MAX_DIM * NL_MAX_DIM];  /* B matrix at vel eq */
    int augmented_nx;                 /* dimension of augmented state */
} velocity_linearizer_t;

/* ©¤©¤©¤©¤ L5: Linearization Algorithms ©¤©¤©¤©¤ */

/**
 * Compute the Jacobian of f(x,u) with respect to x at (x0, u0)
 * using central finite differences.
 *
 * L5: Jacobian linearization via finite differences.
 *     A_ij = partial(f_i) / partial(x_j) |_{(x0,u0)}
 *     Complexity: O(nx^2 * cost(f))
 */
int jacobian_state(const nonlinear_system_t *sys,
                   const double *x0, const double *u0,
                   double *A_out);

/**
 * Compute the Jacobian of f(x,u) with respect to u at (x0, u0).
 *
 * L5: B_ij = partial(f_i) / partial(u_j) |_{(x0,u0)}
 *     Complexity: O(nx*nu * cost(f))
 */
int jacobian_input(const nonlinear_system_t *sys,
                   const double *x0, const double *u0,
                   double *B_out);

/**
 * Compute the Jacobian of h(x,u) with respect to x at (x0, u0).
 *
 * L5: C_ij = partial(h_i) / partial(x_j) |_{(x0,u0)}
 */
int jacobian_output_state(const nonlinear_system_t *sys,
                          const double *x0, const double *u0,
                          double *C_out);

/**
 * Compute the Jacobian of h(x,u) with respect to u at (x0, u0).
 *
 * L5: D_ij = partial(h_i) / partial(u_j) |_{(x0,u0)}
 */
int jacobian_output_input(const nonlinear_system_t *sys,
                          const double *x0, const double *u0,
                          double *D_out);

/**
 * Full linearization at an operating point.
 *
 * L5: Computes (A,B,C,D) at (x0,u0) and verifies that the
 *     operating point is approximately an equilibrium:
 *     ||f(x0,u0)|| < tolerance.
 *
 * Complexity: O((nx^2 + nx*nu + ny*nx + ny*nu) * cost(f))
 */
int linearize_at_point(const nonlinear_system_t *sys,
                       const double *x0, const double *u0,
                       double tolerance,
                       linearization_result_t *result);

/**
 * Find an equilibrium point (x_eq, u_eq) satisfying f(x,u)=0
 * using Newton iteration with line search.
 *
 * L5: Equilibrium finding via Newton's method ¡ª essential for
 *     generating the operating point grid used in gain scheduling.
 *
 * For a specified u0, solves f(x, u0) = 0 for x.
 * Complexity: O(iterations * nx^3) per solve.
 */
int find_equilibrium_newton(const nonlinear_system_t *sys,
                            const double *x_guess, const double *u_fixed,
                            double tol, int max_iter,
                            double *x_eq_out);

/**
 * Compute the equilibrium manifold ¡ª a curve of equilibria
 * parameterized by a scheduling variable.
 *
 * L5: Continuation method that traces the equilibrium manifold
 *     as the scheduling variable varies. Used to build the
 *     operating point grid for gain scheduling.
 */
int trace_equilibrium_manifold(const nonlinear_system_t *sys,
                               const double *u_schedule,
                               const double *theta_grid, int n_theta,
                               int ntheta_dim,
                               linearization_result_t *results);

/**
 * Initialize a velocity-based linearization structure.
 *
 * L5: Velocity-based linearization pre-computes the linearization
 *     in "velocity coordinates," which eliminates the equilibrium
 *     computation overhead at runtime.
 */
int velocity_linearizer_init(velocity_linearizer_t *vl,
                             const nonlinear_system_t *plant);

/**
 * Linearize the velocity dynamics at a given velocity state.
 */
int velocity_linearize(velocity_linearizer_t *vl,
                       const double *x_dot_eq,
                       double *A_vel, double *B_vel);

/**
 * Validate linearization accuracy at a test point.
 *
 * L4: Compares the linear model prediction to the nonlinear
 *     system response for a small perturbation.
 */
int validate_linearization(const nonlinear_system_t *sys,
                           const linearization_result_t *lin,
                           double perturbation_scale,
                           double *max_error);

#endif /* LINEARIZATION_H */
