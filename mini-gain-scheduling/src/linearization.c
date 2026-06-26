/**
 * @file linearization.c
 * @brief Nonlinear system linearization for gain scheduling
 *
 * Implements Jacobian computation via central finite differences,
 * full linearization at operating points, equilibrium finding
 * via Newton's method with line search, equilibrium manifold
 * tracing via continuation, velocity-based linearization, and
 * linearization accuracy validation.
 *
 * L3: Jacobian as partial derivative matrix (mathematical structure)
 * L5: Finite difference, Newton iteration, continuation, RK4
 *
 * Reference:
 *   Leith & Leithead, "Survey of Gain-Scheduling Analysis & Design"
 *     (2000), Int. J. Control
 *   Khalil, "Nonlinear Systems" (2002), Chapter 12
 */

#include <math.h>
#include <string.h>
#include "linearization.h"
#include "matrix_utils.h"

/* ──── L3: Jacobian Computation via Central Differences ──── */

int jacobian_state(const nonlinear_system_t *sys,
                   const double *x0, const double *u0,
                   double *A_out) {
    if (!sys || !x0 || !u0 || !A_out || !sys->f) return -1;
    int nx = sys->nx;
    if (nx <= 0 || nx > NL_MAX_DIM) return -2;
    double eps = JACOBIAN_EPS;
    double xp[NL_MAX_DIM], xm[NL_MAX_DIM], fp[NL_MAX_DIM], fm[NL_MAX_DIM];

    for (int j = 0; j < nx; j++) {
        for (int i = 0; i < nx; i++) xp[i] = x0[i];
        xp[j] += eps;
        sys->f(xp, u0, fp, sys->user_data);
        for (int i = 0; i < nx; i++) xm[i] = x0[i];
        xm[j] -= eps;
        sys->f(xm, u0, fm, sys->user_data);
        for (int i = 0; i < nx; i++)
            A_out[i * nx + j] = (fp[i] - fm[i]) / (2.0 * eps);
    }
    return 0;
}

int jacobian_input(const nonlinear_system_t *sys,
                   const double *x0, const double *u0,
                   double *B_out) {
    if (!sys || !x0 || !u0 || !B_out || !sys->f) return -1;
    int nx = sys->nx, nu = sys->nu;
    if (nx <= 0 || nu <= 0 || nx > NL_MAX_DIM || nu > NL_MAX_DIM) return -2;
    double eps = JACOBIAN_EPS;
    double up[NL_MAX_DIM], um[NL_MAX_DIM], fp[NL_MAX_DIM], fm[NL_MAX_DIM];

    for (int j = 0; j < nu; j++) {
        for (int i = 0; i < nu; i++) up[i] = u0[i];
        up[j] += eps;
        sys->f(x0, up, fp, sys->user_data);
        for (int i = 0; i < nu; i++) um[i] = u0[i];
        um[j] -= eps;
        sys->f(x0, um, fm, sys->user_data);
        for (int i = 0; i < nx; i++)
            B_out[i * nu + j] = (fp[i] - fm[i]) / (2.0 * eps);
    }
    return 0;
}

int jacobian_output_state(const nonlinear_system_t *sys,
                          const double *x0, const double *u0,
                          double *C_out) {
    if (!sys || !x0 || !u0 || !C_out || !sys->h) return -1;
    int nx = sys->nx, ny = sys->ny;
    if (nx <= 0 || ny <= 0 || nx > NL_MAX_DIM || ny > NL_MAX_DIM) return -2;
    double eps = JACOBIAN_EPS;
    double xp[NL_MAX_DIM], xm[NL_MAX_DIM], hp[NL_MAX_DIM], hm[NL_MAX_DIM];

    for (int j = 0; j < nx; j++) {
        for (int i = 0; i < nx; i++) xp[i] = x0[i];
        xp[j] += eps;
        sys->h(xp, u0, hp, sys->user_data);
        for (int i = 0; i < nx; i++) xm[i] = x0[i];
        xm[j] -= eps;
        sys->h(xm, u0, hm, sys->user_data);
        for (int i = 0; i < ny; i++)
            C_out[i * nx + j] = (hp[i] - hm[i]) / (2.0 * eps);
    }
    return 0;
}

int jacobian_output_input(const nonlinear_system_t *sys,
                          const double *x0, const double *u0,
                          double *D_out) {
    if (!sys || !x0 || !u0 || !D_out || !sys->h) return -1;
    int nu = sys->nu, ny = sys->ny;
    if (nu <= 0 || ny <= 0 || nu > NL_MAX_DIM || ny > NL_MAX_DIM) return -2;
    double eps = JACOBIAN_EPS;
    double up[NL_MAX_DIM], um[NL_MAX_DIM], hp[NL_MAX_DIM], hm[NL_MAX_DIM];

    for (int j = 0; j < nu; j++) {
        for (int i = 0; i < nu; i++) up[i] = u0[i];
        up[j] += eps;
        sys->h(x0, up, hp, sys->user_data);
        for (int i = 0; i < nu; i++) um[i] = u0[i];
        um[j] -= eps;
        sys->h(x0, um, hm, sys->user_data);
        for (int i = 0; i < ny; i++)
            D_out[i * nu + j] = (hp[i] - hm[i]) / (2.0 * eps);
    }
    return 0;
}

/* ──── L5: Full Linearization ──── */

int linearize_at_point(const nonlinear_system_t *sys,
                       const double *x0, const double *u0,
                       double tolerance,
                       linearization_result_t *result) {
    if (!sys || !x0 || !u0 || !result || !sys->f) return -1;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny;
    if (nx <= 0 || nu <= 0 || ny <= 0) return -2;
    memset(result, 0, sizeof(*result));
    result->nx = nx; result->nu = nu; result->ny = ny;

    /* Verify (x0, u0) is approximately an equilibrium */
    double f_at[NL_MAX_DIM];
    sys->f(x0, u0, f_at, sys->user_data);
    double res = 0.0;
    for (int i = 0; i < nx; i++) res += f_at[i] * f_at[i];
    result->residual_norm = sqrt(res);

    if (result->residual_norm > tolerance) {
        /* Point is not an equilibrium; still compute Jacobians.
           Caller should check residual_norm. */
    }

    jacobian_state(sys, x0, u0, result->A);
    jacobian_input(sys, x0, u0, result->B);
    if (sys->h) {
        jacobian_output_state(sys, x0, u0, result->C);
        jacobian_output_input(sys, x0, u0, result->D);
    } else {
        mat_zero(result->C, ny, nx);
        mat_zero(result->D, ny, nu);
    }

    for (int i = 0; i < nx; i++) result->x_eq[i] = x0[i];
    for (int i = 0; i < nu; i++) result->u_eq[i] = u0[i];
    if (sys->h) sys->h(x0, u0, result->y_eq, sys->user_data);
    return 0;
}

/* ──── L5: Equilibrium Finding via Newton's Method ──── */

int find_equilibrium_newton(const nonlinear_system_t *sys,
                            const double *x_guess,
                            const double *u_fixed,
                            double tol, int max_iter,
                            double *x_eq_out) {
    if (!sys || !x_guess || !u_fixed || !x_eq_out || !sys->f) return -1;
    int nx = sys->nx;
    if (nx <= 0 || max_iter <= 0) return -2;
    if (tol <= 0.0) tol = 1e-8;

    double x[NL_MAX_DIM], f[NL_MAX_DIM], J[NL_MAX_DIM * NL_MAX_DIM];
    for (int i = 0; i < nx; i++) x[i] = x_guess[i];

    for (int iter = 0; iter < max_iter; iter++) {
        sys->f(x, u_fixed, f, sys->user_data);
        double nrm = 0.0;
        for (int i = 0; i < nx; i++) nrm += f[i] * f[i];
        if (sqrt(nrm) < tol) {
            for (int i = 0; i < nx; i++) x_eq_out[i] = x[i];
            return iter + 1;
        }
        jacobian_state(sys, x, u_fixed, J);
        double rhs[NL_MAX_DIM], dx[NL_MAX_DIM];
        for (int i = 0; i < nx; i++) rhs[i] = -f[i];
        double Jc[NL_MAX_DIM * NL_MAX_DIM];
        for (int i = 0; i < nx*nx; i++) Jc[i] = J[i];
        if (mat_solve_lu(Jc, rhs, dx, nx) != 0) {
            /* Regularize singular Jacobian */
            for (int i = 0; i < nx; i++)
                Jc[i*nx + i] = J[i*nx + i] + 1e-6;
            if (mat_solve_lu(Jc, rhs, dx, nx) != 0)
                return -3;
        }
        /* Backtracking line search */
        double step = 1.0;
        for (int ls = 0; ls < 10; ls++) {
            double xt[NL_MAX_DIM], ft[NL_MAX_DIM];
            for (int i = 0; i < nx; i++) xt[i] = x[i] + step * dx[i];
            sys->f(xt, u_fixed, ft, sys->user_data);
            double nt = 0.0;
            for (int i = 0; i < nx; i++) nt += ft[i] * ft[i];
            if (sqrt(nt) < sqrt(nrm)) break;
            step *= 0.5;
        }
        for (int i = 0; i < nx; i++) x[i] += step * dx[i];
    }
    for (int i = 0; i < nx; i++) x_eq_out[i] = x[i];
    return 0;
}

/* ──── L5: Equilibrium Manifold Tracing ──── */

int trace_equilibrium_manifold(const nonlinear_system_t *sys,
                               const double *u_schedule,
                               const double *theta_grid,
                               int n_theta, int ntheta_dim,
                               linearization_result_t *results) {
    if (!sys || !u_schedule || !theta_grid || !results ||
        n_theta <= 0 || ntheta_dim <= 0) return -1;
    int nx = sys->nx, nu = sys->nu;
    if (nx <= 0 || nu <= 0) return -2;

    double x_cur[NL_MAX_DIM];
    for (int i = 0; i < nx; i++) x_cur[i] = 0.0;

    for (int k = 0; k < n_theta; k++) {
        double u[NL_MAX_DIM];
        for (int i = 0; i < nu; i++) u[i] = u_schedule[i];
        int nit = find_equilibrium_newton(sys, x_cur, u, 1e-6, 50, x_cur);
        if (nit < 0) {
            results[k].residual_norm = INFINITY;
            results[k].nx = nx; results[k].nu = nu;
            results[k].ny = sys->ny;
            continue;
        }
        linearize_at_point(sys, x_cur, u, 1e-4, &results[k]);
    }
    return 0;
}

/* ──── L5: Velocity-Based Linearization ──── */

int velocity_linearizer_init(velocity_linearizer_t *vl,
                             const nonlinear_system_t *plant) {
    if (!vl || !plant) return -1;
    memset(vl, 0, sizeof(*vl));
    vl->plant = *plant;
    vl->augmented_nx = 2 * plant->nx;
    for (int i = 0; i < NL_MAX_DIM; i++) vl->v_equil[i] = 0.0;
    for (int i = 0; i < NL_MAX_DIM * NL_MAX_DIM; i++) {
        vl->a_equil[i] = 0.0;
        vl->b_equil[i] = 0.0;
    }
    return 0;
}

int velocity_linearize(velocity_linearizer_t *vl,
                       const double *x_dot_eq,
                       double *A_vel, double *B_vel) {
    if (!vl || !x_dot_eq || !A_vel || !B_vel) return -1;
    int nx = vl->plant.nx, nu = vl->plant.nu;

    /* Velocity form: d^2x/dt^2 = df/dx * dx/dt + df/du * du/dt
       Linearize at (x=0, dx/dt=x_dot_eq, u=0):
       A_vel = df/dx, B_vel = df/du */
    double u_zero[NL_MAX_DIM];
    for (int i = 0; i < nu; i++) u_zero[i] = 0.0;

    jacobian_state(&vl->plant, x_dot_eq, u_zero, A_vel);
    jacobian_input(&vl->plant, x_dot_eq, u_zero, B_vel);

    for (int i = 0; i < NL_MAX_DIM; i++) vl->v_equil[i] = x_dot_eq[i];
    for (int i = 0; i < nx*nx; i++) vl->a_equil[i] = A_vel[i];
    for (int i = 0; i < nx*nu; i++) vl->b_equil[i] = B_vel[i];
    return 0;
}

/* ──── L4: Linearization Validation ──── */

int validate_linearization(const nonlinear_system_t *sys,
                           const linearization_result_t *lin,
                           double perturbation_scale,
                           double *max_error) {
    if (!sys || !lin || !max_error || !sys->f) return -1;
    int nx = lin->nx;
    if (nx <= 0) return -2;

    double max_err = 0.0;
    int n_test = (nx < 5) ? nx : 5;
    for (int dir = 0; dir < n_test; dir++) {
        double dx[NL_MAX_DIM];
        for (int i = 0; i < nx; i++)
            dx[i] = (i == dir) ? perturbation_scale : 0.0;
        double xp[NL_MAX_DIM];
        for (int i = 0; i < nx; i++) xp[i] = lin->x_eq[i] + dx[i];
        double f_nl[NL_MAX_DIM];
        sys->f(xp, lin->u_eq, f_nl, sys->user_data);
        double f_lin[NL_MAX_DIM];
        for (int i = 0; i < nx; i++) {
            f_lin[i] = 0.0;
            for (int j = 0; j < nx; j++)
                f_lin[i] += lin->A[i * nx + j] * dx[j];
        }
        for (int i = 0; i < nx; i++) {
            double err = fabs(f_nl[i] - f_lin[i]);
            if (err > max_err) max_err = err;
        }
    }
    *max_error = max_err;
    return 0;
}
