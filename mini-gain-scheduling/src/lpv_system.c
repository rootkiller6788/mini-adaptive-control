/**
 * @file lpv_system.c
 * @brief Linear Parameter-Varying (LPV) system implementation
 *
 * Implements affine, polytopic, and grid-based LPV representations,
 * system evaluation at parameter values, numerical simulation
 * (Euler, RK4), state transition matrix computation, and
 * representation conversion algorithms.
 *
 * L1: LPV type definitions (affine, polytopic, grid-based)
 * L2: Parameter-dependent state-space evaluation
 * L3: Lyapunov theory for LPV systems
 * L5: RK4 integration, representation conversion, matrix exponential
 *
 * Reference:
 *   Apkarian & Gahinet, "A Convex Characterization of Gain-Scheduled
 *     H-infinity Controllers" (1995), IEEE TAC
 *   Becker & Packard, "Robust Performance of LPV Systems" (1994),
 *     Systems & Control Letters
 */

#include <math.h>
#include <string.h>
#include "lpv_system.h"
#include "matrix_utils.h"

/* ──── L1: Affine LPV S(theta) = S0 + sum theta_i * S_i ──── */

int lpv_affine_init(lpv_system_t *sys, int nx, int nu, int ny, int np) {
    if (!sys || nx <= 0 || nx > GS_MAX_STATE_DIM ||
        nu <= 0 || nu > GS_MAX_INPUT_DIM ||
        ny <= 0 || ny > GS_MAX_OUTPUT_DIM ||
        np <= 0 || np > LPV_MAX_BASIS) return -1;
    memset(sys, 0, sizeof(*sys));
    sys->type = LPV_AFFINE;
    sys->nx = nx; sys->nu = nu; sys->ny = ny;
    sys->rep.affine.nx = nx; sys->rep.affine.nu = nu;
    sys->rep.affine.ny = ny; sys->rep.affine.np = np;
    mat_zero(sys->rep.affine.A0, nx, nx);
    mat_zero(sys->rep.affine.B0, nx, nu);
    mat_zero(sys->rep.affine.C0, ny, nx);
    mat_zero(sys->rep.affine.D0, ny, nu);
    for (int i = 0; i < np; i++) {
        mat_zero(sys->rep.affine.A_i[i], nx, nx);
        mat_zero(sys->rep.affine.B_i[i], nx, nu);
        mat_zero(sys->rep.affine.C_i[i], ny, nx);
        mat_zero(sys->rep.affine.D_i[i], ny, nu);
        sys->rep.affine.theta_min[i] = -1.0;
        sys->rep.affine.theta_max[i] = 1.0;
    }
    return 0;
}

int lpv_affine_set_nominal(lpv_system_t *sys, const double *A0,
                           const double *B0, const double *C0,
                           const double *D0) {
    if (!sys || sys->type != LPV_AFFINE) return -1;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny;
    if (A0) mat_copy(A0, sys->rep.affine.A0, nx, nx);
    if (B0) mat_copy(B0, sys->rep.affine.B0, nx, nu);
    if (C0) mat_copy(C0, sys->rep.affine.C0, ny, nx);
    if (D0) mat_copy(D0, sys->rep.affine.D0, ny, nu);
    return 0;
}

int lpv_affine_set_variation(lpv_system_t *sys, int i,
                             const double *A_i, const double *B_i,
                             const double *C_i, const double *D_i) {
    if (!sys || sys->type != LPV_AFFINE ||
        i < 0 || i >= sys->rep.affine.np) return -1;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny;
    if (A_i) mat_copy(A_i, sys->rep.affine.A_i[i], nx, nx);
    if (B_i) mat_copy(B_i, sys->rep.affine.B_i[i], nx, nu);
    if (C_i) mat_copy(C_i, sys->rep.affine.C_i[i], ny, nx);
    if (D_i) mat_copy(D_i, sys->rep.affine.D_i[i], ny, nu);
    return 0;
}

int lpv_affine_set_param_bounds(lpv_system_t *sys, int i,
                                 double min_val, double max_val) {
    if (!sys || sys->type != LPV_AFFINE ||
        i < 0 || i >= sys->rep.affine.np) return -1;
    if (min_val > max_val) return -2;
    sys->rep.affine.theta_min[i] = min_val;
    sys->rep.affine.theta_max[i] = max_val;
    return 0;
}

/* ──── L1: Polytopic LPV S(theta) = sum alpha_v(theta) * S_v ──── */

int lpv_polytopic_init(lpv_system_t *sys, int nx, int nu, int ny,
                       int n_vertices) {
    if (!sys || nx <= 0 || nx > GS_MAX_STATE_DIM ||
        nu <= 0 || nu > GS_MAX_INPUT_DIM ||
        ny <= 0 || ny > GS_MAX_OUTPUT_DIM ||
        n_vertices <= 0 || n_vertices > LPV_MAX_VERTICES) return -1;
    memset(sys, 0, sizeof(*sys));
    sys->type = LPV_POLYTOPIC;
    sys->nx = nx; sys->nu = nu; sys->ny = ny;
    sys->rep.polytopic.nx = nx;
    sys->rep.polytopic.nu = nu;
    sys->rep.polytopic.ny = ny;
    sys->rep.polytopic.n_vertices = n_vertices;
    for (int v = 0; v < n_vertices; v++) {
        mat_zero(sys->rep.polytopic.A_v[v], nx, nx);
        mat_zero(sys->rep.polytopic.B_v[v], nx, nu);
        mat_zero(sys->rep.polytopic.C_v[v], ny, nx);
        mat_zero(sys->rep.polytopic.D_v[v], ny, nu);
    }
    return 0;
}

int lpv_polytopic_set_vertex(lpv_system_t *sys, int v,
                             const double *A, const double *B,
                             const double *C, const double *D) {
    if (!sys || sys->type != LPV_POLYTOPIC ||
        v < 0 || v >= sys->rep.polytopic.n_vertices) return -1;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny;
    if (A) mat_copy(A, sys->rep.polytopic.A_v[v], nx, nx);
    if (B) mat_copy(B, sys->rep.polytopic.B_v[v], nx, nu);
    if (C) mat_copy(C, sys->rep.polytopic.C_v[v], ny, nx);
    if (D) mat_copy(D, sys->rep.polytopic.D_v[v], ny, nu);
    return 0;
}

/* ──── L1: Grid-Based LPV Representation ──── */

int lpv_grid_init(lpv_system_t *sys, int nx, int nu, int ny, int ntheta) {
    if (!sys || nx <= 0 || nx > GS_MAX_STATE_DIM ||
        nu <= 0 || nu > GS_MAX_INPUT_DIM ||
        ny <= 0 || ny > GS_MAX_OUTPUT_DIM ||
        ntheta <= 0 || ntheta > GS_MAX_SCHED_DIM) return -1;
    memset(sys, 0, sizeof(*sys));
    sys->type = LPV_GRID_BASED;
    sys->nx = nx; sys->nu = nu; sys->ny = ny;
    sys->rep.grid.nx = nx; sys->rep.grid.nu = nu;
    sys->rep.grid.ny = ny; sys->rep.grid.ntheta = ntheta;
    sys->rep.grid.n_grid = 0;
    return 0;
}

int lpv_grid_add_point(lpv_system_t *sys, const double *theta,
                       const double *A, const double *B,
                       const double *C, const double *D) {
    if (!sys || sys->type != LPV_GRID_BASED || !theta) return -1;
    int ng = sys->rep.grid.n_grid;
    if (ng >= GS_MAX_GRID_POINTS) return -2;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny, nt = sys->rep.grid.ntheta;
    for (int d = 0; d < nt; d++)
        sys->rep.grid.theta_grid[ng][d] = theta[d];
    if (A) mat_copy(A, sys->rep.grid.A_grid[ng], nx, nx);
    if (B) mat_copy(B, sys->rep.grid.B_grid[ng], nx, nu);
    if (C) mat_copy(C, sys->rep.grid.C_grid[ng], ny, nx);
    if (D) mat_copy(D, sys->rep.grid.D_grid[ng], ny, nu);
    sys->rep.grid.n_grid++;
    return 0;
}

/* ──── L2: LPV System Evaluation ──── */

int lpv_evaluate(const lpv_system_t *sys, const double *theta,
                 double *A_out, double *B_out, double *C_out, double *D_out) {
    if (!sys || !theta) return -1;
    int nx = sys->nx, nu = sys->nu, ny = sys->ny;

    switch (sys->type) {
    case LPV_AFFINE: {
        if (A_out) {
            mat_copy(sys->rep.affine.A0, A_out, nx, nx);
            for (int i = 0; i < sys->rep.affine.np; i++)
                for (int k = 0; k < nx*nx; k++)
                    A_out[k] += theta[i] * sys->rep.affine.A_i[i][k];
        }
        if (B_out) {
            mat_copy(sys->rep.affine.B0, B_out, nx, nu);
            for (int i = 0; i < sys->rep.affine.np; i++)
                for (int k = 0; k < nx*nu; k++)
                    B_out[k] += theta[i] * sys->rep.affine.B_i[i][k];
        }
        if (C_out) {
            mat_copy(sys->rep.affine.C0, C_out, ny, nx);
            for (int i = 0; i < sys->rep.affine.np; i++)
                for (int k = 0; k < ny*nx; k++)
                    C_out[k] += theta[i] * sys->rep.affine.C_i[i][k];
        }
        if (D_out) {
            mat_copy(sys->rep.affine.D0, D_out, ny, nu);
            for (int i = 0; i < sys->rep.affine.np; i++)
                for (int k = 0; k < ny*nu; k++)
                    D_out[k] += theta[i] * sys->rep.affine.D_i[i][k];
        }
        break;
    }
    case LPV_POLYTOPIC: {
        if (A_out) mat_zero(A_out, nx, nx);
        if (B_out) mat_zero(B_out, nx, nu);
        if (C_out) mat_zero(C_out, ny, nx);
        if (D_out) mat_zero(D_out, ny, nu);
        int nv = sys->rep.polytopic.n_vertices;
        for (int v = 0; v < nv; v++) {
            double w = theta[v];
            if (A_out) for (int k = 0; k < nx*nx; k++)
                A_out[k] += w * sys->rep.polytopic.A_v[v][k];
            if (B_out) for (int k = 0; k < nx*nu; k++)
                B_out[k] += w * sys->rep.polytopic.B_v[v][k];
            if (C_out) for (int k = 0; k < ny*nx; k++)
                C_out[k] += w * sys->rep.polytopic.C_v[v][k];
            if (D_out) for (int k = 0; k < ny*nu; k++)
                D_out[k] += w * sys->rep.polytopic.D_v[v][k];
        }
        break;
    }
    case LPV_GRID_BASED: {
        int ng = sys->rep.grid.n_grid;
        if (ng == 0) return -2;
        int b0 = 0, b1 = (ng > 1) ? 1 : 0;
        double d0 = 0.0, d1 = 0.0;
        for (int d = 0; d < sys->rep.grid.ntheta; d++) {
            double diff = theta[d] - sys->rep.grid.theta_grid[0][d];
            d0 += diff * diff;
        }
        if (ng > 1) {
            for (int d = 0; d < sys->rep.grid.ntheta; d++) {
                double diff = theta[d] - sys->rep.grid.theta_grid[1][d];
                d1 += diff * diff;
            }
            if (d1 < d0) { int t = b0; b0 = b1; b1 = t;
                double tt = d0; d0 = d1; d1 = tt; }
            for (int i = 2; i < ng; i++) {
                double d = 0.0;
                for (int j = 0; j < sys->rep.grid.ntheta; j++) {
                    double diff = theta[j] - sys->rep.grid.theta_grid[i][j];
                    d += diff * diff;
                }
                if (d < d0) { b1 = b0; d1 = d0; b0 = i; d0 = d; }
                else if (d < d1) { b1 = i; d1 = d; }
            }
        }
        double alpha = (d0 + d1 > 1e-12) ? d1 / (d0 + d1) : 0.5;
        if (A_out) for (int k = 0; k < nx*nx; k++)
            A_out[k] = alpha * sys->rep.grid.A_grid[b0][k]
                     + (1.0-alpha)*sys->rep.grid.A_grid[b1][k];
        if (B_out) for (int k = 0; k < nx*nu; k++)
            B_out[k] = alpha * sys->rep.grid.B_grid[b0][k]
                     + (1.0-alpha)*sys->rep.grid.B_grid[b1][k];
        if (C_out) for (int k = 0; k < ny*nx; k++)
            C_out[k] = alpha * sys->rep.grid.C_grid[b0][k]
                     + (1.0-alpha)*sys->rep.grid.C_grid[b1][k];
        if (D_out) for (int k = 0; k < ny*nu; k++)
            D_out[k] = alpha * sys->rep.grid.D_grid[b0][k]
                     + (1.0-alpha)*sys->rep.grid.D_grid[b1][k];
        break;
    }
    default:
        return -3;
    }
    return 0;
}

/* ──── L2: LPV Simulation ──── */

int lpv_sim_step(const lpv_system_t *sys, const double *theta,
                 const double *x, const double *u, double dt,
                 double *x_next) {
    if (!sys || !x || !u || !x_next || dt <= 0.0) return -1;
    int nx = sys->nx, nu = sys->nu;
    double A[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    lpv_evaluate(sys, theta, A, B, NULL, NULL);
    for (int i = 0; i < nx; i++) {
        double s1 = 0.0, s2 = 0.0;
        for (int j = 0; j < nx; j++) s1 += A[i*nx + j] * x[j];
        for (int j = 0; j < nu; j++) s2 += B[i*nu + j] * u[j];
        x_next[i] = x[i] + dt * (s1 + s2);
    }
    return 0;
}

/**
 * RK4: 4th-order Runge-Kutta integration for LPV systems.
 * k1 = f(x, theta, u)
 * k2 = f(x + dt*k1/2, theta, u)
 * k3 = f(x + dt*k2/2, theta, u)
 * k4 = f(x + dt*k3, theta, u)
 * x_next = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6
 * Complexity: 4 * cost(lpv_evaluate + mat-vec multiply)
 */
int lpv_sim_rk4(const lpv_system_t *sys, const double *theta,
                const double *x, const double *u, double dt,
                double *x_next) {
    if (!sys || !x || !u || !x_next || dt <= 0.0) return -1;
    int nx = sys->nx, nu = sys->nu;
    double A[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double B[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
    double xt[GS_MAX_STATE_DIM], k1[GS_MAX_STATE_DIM];
    double k2[GS_MAX_STATE_DIM], k3[GS_MAX_STATE_DIM], k4[GS_MAX_STATE_DIM];

    /* k1 */
    lpv_evaluate(sys, theta, A, B, NULL, NULL);
    for (int i = 0; i < nx; i++) {
        double s = 0.0;
        for (int j = 0; j < nx; j++) s += A[i*nx+j] * x[j];
        for (int j = 0; j < nu; j++) s += B[i*nu+j] * u[j];
        k1[i] = s;
    }
    /* k2 */
    for (int i = 0; i < nx; i++) xt[i] = x[i] + 0.5*dt*k1[i];
    for (int i = 0; i < nx; i++) {
        double s = 0.0;
        for (int j = 0; j < nx; j++) s += A[i*nx+j] * xt[j];
        for (int j = 0; j < nu; j++) s += B[i*nu+j] * u[j];
        k2[i] = s;
    }
    /* k3 */
    for (int i = 0; i < nx; i++) xt[i] = x[i] + 0.5*dt*k2[i];
    for (int i = 0; i < nx; i++) {
        double s = 0.0;
        for (int j = 0; j < nx; j++) s += A[i*nx+j] * xt[j];
        for (int j = 0; j < nu; j++) s += B[i*nu+j] * u[j];
        k3[i] = s;
    }
    /* k4 */
    for (int i = 0; i < nx; i++) xt[i] = x[i] + dt*k3[i];
    for (int i = 0; i < nx; i++) {
        double s = 0.0;
        for (int j = 0; j < nx; j++) s += A[i*nx+j] * xt[j];
        for (int j = 0; j < nu; j++) s += B[i*nu+j] * u[j];
        k4[i] = s;
    }
    for (int i = 0; i < nx; i++)
        x_next[i] = x[i] + dt*(k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i])/6.0;
    return 0;
}

int lpv_state_transition(const lpv_system_t *sys, const double *theta,
                         double dt, double *Phi_out) {
    if (!sys || !Phi_out || dt <= 0.0) return -1;
    int nx = sys->nx;
    double A[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    lpv_evaluate(sys, theta, A, NULL, NULL, NULL);
    double As[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_copy(A, As, nx, nx);
    mat_scale(As, dt, nx, nx);
    return mat_expm_scaling_squaring(As, Phi_out, nx, 1e-10);
}

/* ──── L5: Representation Conversion ──── */

int lpv_grid_to_affine(const lpv_system_t *grid_sys,
                       lpv_system_t *affine_sys) {
    if (!grid_sys || grid_sys->type != LPV_GRID_BASED || !affine_sys)
        return -1;
    int nx = grid_sys->nx, nu = grid_sys->nu, ny = grid_sys->ny;
    int nt = grid_sys->rep.grid.ntheta;
    int ng = grid_sys->rep.grid.n_grid;
    if (ng < nt + 1) return -2;

    lpv_affine_init(affine_sys, nx, nu, ny, nt);
    mat_copy(grid_sys->rep.grid.A_grid[0], affine_sys->rep.affine.A0, nx, nx);
    mat_copy(grid_sys->rep.grid.B_grid[0], affine_sys->rep.affine.B0, nx, nu);
    mat_copy(grid_sys->rep.grid.C_grid[0], affine_sys->rep.affine.C0, ny, nx);
    mat_copy(grid_sys->rep.grid.D_grid[0], affine_sys->rep.affine.D0, ny, nu);

    for (int p = 0; p < nt; p++) {
        int best_i = 0, best_j = 1;
        double max_diff = 0.0;
        for (int i = 0; i < ng; i++)
            for (int j = i+1; j < ng; j++) {
                double diff = grid_sys->rep.grid.theta_grid[j][p]
                            - grid_sys->rep.grid.theta_grid[i][p];
                double other = 0.0;
                for (int q = 0; q < nt; q++)
                    if (q != p) other += (grid_sys->rep.grid.theta_grid[j][q]
                                         - grid_sys->rep.grid.theta_grid[i][q])
                                         * (grid_sys->rep.grid.theta_grid[j][q]
                                         - grid_sys->rep.grid.theta_grid[i][q]);
                if (fabs(diff) > fabs(max_diff) && other < 1e-6) {
                    max_diff = diff; best_i = i; best_j = j;
                }
            }
        if (fabs(max_diff) < 1e-12) {
            mat_zero(affine_sys->rep.affine.A_i[p], nx, nx);
            mat_zero(affine_sys->rep.affine.B_i[p], nx, nu);
            mat_zero(affine_sys->rep.affine.C_i[p], ny, nx);
            mat_zero(affine_sys->rep.affine.D_i[p], ny, nu);
            continue;
        }
        double inv = 1.0 / max_diff;
        for (int k = 0; k < nx*nx; k++)
            affine_sys->rep.affine.A_i[p][k] =
                (grid_sys->rep.grid.A_grid[best_j][k]
               - grid_sys->rep.grid.A_grid[best_i][k]) * inv;
        for (int k = 0; k < nx*nu; k++)
            affine_sys->rep.affine.B_i[p][k] =
                (grid_sys->rep.grid.B_grid[best_j][k]
               - grid_sys->rep.grid.B_grid[best_i][k]) * inv;
        for (int k = 0; k < ny*nx; k++)
            affine_sys->rep.affine.C_i[p][k] =
                (grid_sys->rep.grid.C_grid[best_j][k]
               - grid_sys->rep.grid.C_grid[best_i][k]) * inv;
        for (int k = 0; k < ny*nu; k++)
            affine_sys->rep.affine.D_i[p][k] =
                (grid_sys->rep.grid.D_grid[best_j][k]
               - grid_sys->rep.grid.D_grid[best_i][k]) * inv;
    }
    return 0;
}

int lpv_affine_to_polytopic(const lpv_system_t *affine_sys,
                             lpv_system_t *polytopic_sys) {
    if (!affine_sys || affine_sys->type != LPV_AFFINE || !polytopic_sys)
        return -1;
    int nx = affine_sys->nx, nu = affine_sys->nu, ny = affine_sys->ny;
    int np = affine_sys->rep.affine.np;
    int nv = 1 << np;
    if (nv > LPV_MAX_VERTICES) return -2;

    lpv_polytopic_init(polytopic_sys, nx, nu, ny, nv);
    for (int v = 0; v < nv; v++) {
        double th[LPV_MAX_BASIS];
        for (int p = 0; p < np; p++)
            th[p] = (v & (1 << p))
                    ? affine_sys->rep.affine.theta_max[p]
                    : affine_sys->rep.affine.theta_min[p];
        double Av[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        double Bv[GS_MAX_STATE_DIM * GS_MAX_INPUT_DIM];
        double Cv[GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
        double Dv[GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
        lpv_evaluate(affine_sys, th, Av, Bv, Cv, Dv);
        lpv_polytopic_set_vertex(polytopic_sys, v, Av, Bv, Cv, Dv);
    }
    return 0;
}

void lpv_free(lpv_system_t *sys) {
    if (!sys) return;
    memset(sys, 0, sizeof(*sys));
}
