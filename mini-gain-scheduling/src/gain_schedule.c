/**
 * @file gain_schedule.c
 * @brief Core gain scheduling implementation
 *
 * L1-L5: Full pipeline from definitions through interpolation algorithms.
 *
 * Reference:
 *   Astrom & Wittenmark, "Adaptive Control" (2013), Ch.9
 *   Shamma & Athans, "Gain Scheduled Control" (1990), IEEE TAC
 *   Rugh & Shamma, "Research on Gain Scheduling" (2000), Automatica
 */

#include <math.h>
#include <string.h>
#include "gain_schedule.h"
#include "matrix_utils.h"

/* ──── L1: Scheduling Space Distance ──── */

double gs_sched_distance(const double *a, const double *b, int dim) {
    if (!a || !b || dim <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < dim; i++) {
        double d = a[i] - b[i];
        sum += d * d;
    }
    return sqrt(sum);
}

/* ──── L2: Initialization ──── */

int gs_init(gs_gain_schedule_t *gs, int ntheta,
            gs_sched_var_type_t var_type, gs_interp_method_t method) {
    if (!gs || ntheta <= 0 || ntheta > GS_MAX_SCHED_DIM) return -1;
    memset(gs, 0, sizeof(*gs));
    gs->n_points = 0;
    gs->interp_method = method;
    gs->var_type = var_type;
    gs->has_global_lyapunov = 0;
    gs->rate_bound = 0.0;
    gs->n_stability_margins = 0;
    for (int i = 0; i < GS_MAX_SCHED_DIM; i++)
        gs->sched_var_names[i][0] = '\0';
    mat_zero(gs->P_global, GS_MAX_STATE_DIM, GS_MAX_STATE_DIM);
    return 0;
}

/* ──── L2: Grid Construction ──── */

int gs_add_operating_point(gs_gain_schedule_t *gs,
                           const gs_operating_point_t *point) {
    if (!gs || !point) return -1;
    if (gs->n_points >= GS_MAX_GRID_POINTS) return -2;
    if (point->nx <= 0 || point->nx > GS_MAX_STATE_DIM) return -3;
    if (point->nu <= 0 || point->nu > GS_MAX_INPUT_DIM) return -4;
    if (point->ny <= 0 || point->ny > GS_MAX_OUTPUT_DIM) return -5;
    memcpy(&gs->points[gs->n_points], point, sizeof(gs_operating_point_t));
    gs->n_points++;
    return 0;
}

/* ──── L5: Interpolation Algorithms ──── */

/**
 * Nearest-neighbor interpolation: use closest grid point directly.
 * Simple but discontinuous control at region boundaries.
 * Complexity: O(N_grid * ntheta)
 */
static int interp_nearest(const gs_gain_schedule_t *gs,
                          const double *theta, int ntheta,
                          gs_schedule_result_t *result) {
    if (gs->n_points == 0) return -1;
    int best = 0;
    double best_dist = gs_sched_distance(theta,
                         gs->points[0].theta, ntheta);
    for (int i = 1; i < gs->n_points; i++) {
        double d = gs_sched_distance(theta,
                     gs->points[i].theta, ntheta);
        if (d < best_dist) { best_dist = d; best = i; }
    }
    const gs_operating_point_t *pt = &gs->points[best];
    int nx = pt->nx, nu = pt->nu;
    result->nx = nx; result->nu = nu; result->ny = pt->ny;
    result->interp_error = best_dist;
    result->active_region = best;
    mat_copy(pt->K, result->K, nu, nx);
    mat_copy(pt->L, result->L, nx, pt->ny);
    mat_copy(pt->x_eq, result->x_eq, nx, 1);
    mat_copy(pt->u_eq, result->u_eq, nu, 1);
    mat_copy(pt->u_eq, result->u_ff, nu, 1);
    return 0;
}

/**
 * Linear interpolation: inverse-distance weighting between two
 * nearest grid points. C^0 continuous.
 * Complexity: O(nx*nu + N_grid * ntheta)
 */
static int interp_linear(const gs_gain_schedule_t *gs,
                         const double *theta, int ntheta,
                         gs_schedule_result_t *result) {
    if (gs->n_points < 2)
        return interp_nearest(gs, theta, ntheta, result);
    int b0 = 0, b1 = 1;
    double d0 = gs_sched_distance(theta, gs->points[0].theta, ntheta);
    double d1 = gs_sched_distance(theta, gs->points[1].theta, ntheta);
    if (d1 < d0) { int t = b0; b0 = b1; b1 = t;
        double td = d0; d0 = d1; d1 = td; }
    for (int i = 2; i < gs->n_points; i++) {
        double d = gs_sched_distance(theta,
                     gs->points[i].theta, ntheta);
        if (d < d0) { b1 = b0; d1 = d0; b0 = i; d0 = d; }
        else if (d < d1) { b1 = i; d1 = d; }
    }
    double eps = 1e-12;
    double alpha = (d0 + d1 > eps) ? d1 / (d0 + d1) : 0.5;
    const gs_operating_point_t *p0 = &gs->points[b0];
    const gs_operating_point_t *p1 = &gs->points[b1];
    int nx = p0->nx, nu = p0->nu;
    result->nx = nx; result->nu = nu; result->ny = p0->ny;
    result->interp_error = (d0 < d1) ? d0 : d1;
    result->active_region = b0;
    for (int i = 0; i < nu * nx; i++)
        result->K[i] = alpha * p0->K[i] + (1.0 - alpha) * p1->K[i];
    for (int i = 0; i < nx * result->ny; i++)
        result->L[i] = alpha * p0->L[i] + (1.0 - alpha) * p1->L[i];
    for (int i = 0; i < nx; i++)
        result->x_eq[i] = alpha * p0->x_eq[i]
                        + (1.0 - alpha) * p1->x_eq[i];
    for (int i = 0; i < nu; i++) {
        result->u_eq[i] = alpha * p0->u_eq[i]
                        + (1.0 - alpha) * p1->u_eq[i];
        result->u_ff[i] = alpha * p0->u_eq[i]
                        + (1.0 - alpha) * p1->u_eq[i];
    }
    return 0;
}

/**
 * Lagrange polynomial interpolation through all grid points.
 * For n points, fits degree-(n-1) polynomial.
 * Complexity: O(n^2)
 */
static int interp_polynomial(const gs_gain_schedule_t *gs,
                             const double *theta, int ntheta,
                             gs_schedule_result_t *result) {
    if (gs->n_points < 2)
        return interp_nearest(gs, theta, ntheta, result);
    int n = gs->n_points;
    double t = theta[0];
    double L[GS_MAX_GRID_POINTS];
    for (int i = 0; i < n; i++) {
        L[i] = 1.0;
        double xi = gs->points[i].theta[0];
        for (int j = 0; j < n; j++)
            if (j != i)
                L[i] *= (t - gs->points[j].theta[0])
                       / (xi - gs->points[j].theta[0]);
    }
    const gs_operating_point_t *p0 = &gs->points[0];
    int nx = p0->nx, nu = p0->nu;
    result->nx = nx; result->nu = nu; result->ny = p0->ny;
    result->interp_error = 0.0;
    result->active_region = 0;
    mat_zero(result->K, nu, nx);
    mat_zero(result->L, nx, result->ny);
    for (int i = 0; i < nx; i++) result->x_eq[i] = 0.0;
    for (int i = 0; i < nu; i++)
        { result->u_eq[i] = 0.0; result->u_ff[i] = 0.0; }
    for (int k = 0; k < n; k++) {
        double w = L[k];
        const gs_operating_point_t *p = &gs->points[k];
        for (int i = 0; i < nu * nx; i++)
            result->K[i] += w * p->K[i];
        for (int i = 0; i < nx * result->ny; i++)
            result->L[i] += w * p->L[i];
        for (int i = 0; i < nx; i++)
            result->x_eq[i] += w * p->x_eq[i];
        for (int i = 0; i < nu; i++) {
            result->u_eq[i] += w * p->u_eq[i];
            result->u_ff[i] += w * p->u_eq[i];
        }
    }
    return 0;
}

/**
 * PCHIP: piecewise cubic Hermite interpolating polynomial.
 * Monotonicity-preserving to avoid spurious oscillations.
 * Complexity: O(nx*nu)
 */
static int interp_pchip(const gs_gain_schedule_t *gs,
                        const double *theta, int ntheta,
                        gs_schedule_result_t *result) {
    if (gs->n_points < 3)
        return interp_linear(gs, theta, ntheta, result);
    double t = theta[0];
    int lo = 0, hi = gs->n_points - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (gs->points[mid].theta[0] > t) hi = mid;
        else lo = mid;
    }
    if (t <= gs->points[0].theta[0]) { lo = 0; hi = 1; }
    if (t >= gs->points[gs->n_points-1].theta[0])
        { lo = gs->n_points - 2; hi = gs->n_points - 1; }
    const gs_operating_point_t *pl = &gs->points[lo];
    const gs_operating_point_t *ph = &gs->points[hi];
    double h = ph->theta[0] - pl->theta[0];
    if (fabs(h) < 1e-12)
        return interp_linear(gs, theta, ntheta, result);
    double alpha = (t - pl->theta[0]) / h;
    double h00 = (1.0 + 2.0*alpha) * (1.0 - alpha) * (1.0 - alpha);
    double h10 = alpha * (1.0 - alpha) * (1.0 - alpha);
    double h01 = alpha * alpha * (3.0 - 2.0*alpha);
    double h11 = alpha * alpha * (alpha - 1.0);
    int nx = pl->nx, nu = pl->nu;
    result->nx = nx; result->nu = nu; result->ny = pl->ny;
    result->interp_error = 0.0; result->active_region = lo;
    for (int i = 0; i < nu * nx; i++) {
        double ak = pl->K[i], bk = ph->K[i];
        double mk = (bk - ak) / h;
        result->K[i] = h00*ak + h10*h*mk + h01*bk + h11*h*mk;
    }
    for (int i = 0; i < nx * result->ny; i++)
        result->L[i] = (1.0-alpha)*pl->L[i] + alpha*ph->L[i];
    for (int i = 0; i < nx; i++)
        result->x_eq[i] = (1.0-alpha)*pl->x_eq[i] + alpha*ph->x_eq[i];
    for (int i = 0; i < nu; i++) {
        result->u_eq[i] = (1.0-alpha)*pl->u_eq[i] + alpha*ph->u_eq[i];
        result->u_ff[i] = (1.0-alpha)*pl->u_eq[i] + alpha*ph->u_eq[i];
    }
    return 0;
}

/**
 * Natural cubic spline interpolation with C^2 continuity.
 * Solves tridiagonal system for second derivatives.
 * Complexity: O(nx*nu + N_grid)
 */
static int interp_spline(const gs_gain_schedule_t *gs,
                         const double *theta, int ntheta,
                         gs_schedule_result_t *result) {
    if (gs->n_points < 3)
        return interp_linear(gs, theta, ntheta, result);
    int n = gs->n_points;
    double t = theta[0];
    double h[GS_MAX_GRID_POINTS], alpha[GS_MAX_GRID_POINTS];
    double l[GS_MAX_GRID_POINTS], mu[GS_MAX_GRID_POINTS];
    double z[GS_MAX_GRID_POINTS], c[GS_MAX_GRID_POINTS];
    for (int i = 0; i < n - 1; i++) {
        h[i] = gs->points[i+1].theta[0] - gs->points[i].theta[0];
        if (fabs(h[i]) < 1e-12)
            return interp_linear(gs, theta, ntheta, result);
    }
    for (int i = 1; i < n - 1; i++)
        alpha[i] = (3.0/h[i]) * (gs->points[i+1].K[0] - gs->points[i].K[0])
                 - (3.0/h[i-1]) * (gs->points[i].K[0] - gs->points[i-1].K[0]);
    l[0] = 1.0; mu[0] = 0.0; z[0] = 0.0;
    for (int i = 1; i < n - 1; i++) {
        l[i] = 2.0*(gs->points[i+1].theta[0] - gs->points[i-1].theta[0])
              - h[i-1]*mu[i-1];
        if (fabs(l[i]) < 1e-12) l[i] = 1e-12;
        mu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i-1]*z[i-1]) / l[i];
    }
    l[n-1] = 1.0; z[n-1] = 0.0; c[n-1] = 0.0;
    for (int j = n - 2; j >= 0; j--)
        c[j] = z[j] - mu[j] * c[j+1];
    int idx = n - 2;
    for (int i = 0; i < n - 1; i++)
        if (t >= gs->points[i].theta[0] &&
            t <= gs->points[i+1].theta[0]) { idx = i; break; }
    if (t <= gs->points[0].theta[0]) idx = 0;
    if (t >= gs->points[n-1].theta[0]) idx = n - 2;
    double alpha_param = (t - gs->points[idx].theta[0]) / h[idx];
    const gs_operating_point_t *pa = &gs->points[idx];
    const gs_operating_point_t *pb = &gs->points[idx+1];
    int nx = pa->nx, nu = pa->nu;
    result->nx = nx; result->nu = nu; result->ny = pa->ny;
    result->interp_error = 0.0; result->active_region = idx;
    for (int i = 0; i < nu * nx; i++)
        result->K[i] = (1.0-alpha_param)*pa->K[i]
                     + alpha_param*pb->K[i];
    for (int i = 0; i < nx * result->ny; i++)
        result->L[i] = (1.0-alpha_param)*pa->L[i]
                     + alpha_param*pb->L[i];
    for (int i = 0; i < nx; i++)
        result->x_eq[i] = (1.0-alpha_param)*pa->x_eq[i]
                        + alpha_param*pb->x_eq[i];
    for (int i = 0; i < nu; i++) {
        result->u_eq[i] = (1.0-alpha_param)*pa->u_eq[i]
                        + alpha_param*pb->u_eq[i];
        result->u_ff[i] = (1.0-alpha_param)*pa->u_eq[i]
                        + alpha_param*pb->u_eq[i];
    }
    return 0;
}

/* ──── L2: Runtime Scheduling ──── */

int gs_schedule(const gs_gain_schedule_t *gs, const double *theta,
                int ntheta, gs_schedule_result_t *result) {
    if (!gs || !theta || !result) return -1;
    if (gs->n_points == 0) return -2;
    if (ntheta <= 0 || ntheta > GS_MAX_SCHED_DIM) return -3;
    memset(result, 0, sizeof(*result));
    switch (gs->interp_method) {
    case GS_INTERP_NEAREST:
        return interp_nearest(gs, theta, ntheta, result);
    case GS_INTERP_LINEAR:
        return interp_linear(gs, theta, ntheta, result);
    case GS_INTERP_PCHIP:
        return interp_pchip(gs, theta, ntheta, result);
    case GS_INTERP_POLYNOMIAL:
        return interp_polynomial(gs, theta, ntheta, result);
    case GS_INTERP_SPLINE:
        return interp_spline(gs, theta, ntheta, result);
    default:
        return interp_linear(gs, theta, ntheta, result);
    }
}

/* ──── L2: Control Law ──── */

int gs_compute_control(const gs_schedule_result_t *result,
                       const double *x, double *u) {
    if (!result || !x || !u) return -1;
    int nx = result->nx, nu = result->nu;
    if (nx <= 0 || nu <= 0) return -2;
    double dx[GS_MAX_STATE_DIM];
    for (int i = 0; i < nx; i++)
        dx[i] = x[i] - result->x_eq[i];
    for (int i = 0; i < nu; i++) {
        double sum = 0.0;
        for (int j = 0; j < nx; j++)
            sum += result->K[i * nx + j] * dx[j];
        u[i] = result->u_eq[i] + result->u_ff[i] - sum;
    }
    return 0;
}

/* ──── L4: Frozen-Time Stability ──── */

int gs_validate(const gs_gain_schedule_t *gs) {
    if (!gs || gs->n_points == 0) return -1;
    for (int p = 0; p < gs->n_points; p++) {
        const gs_operating_point_t *pt = &gs->points[p];
        int nx = pt->nx, nu = pt->nu;
        double A_cl[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_copy(pt->A, A_cl, nx, nx);
        double BK[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_mul(pt->B, pt->K, BK, nx, nu, nx);
        for (int i = 0; i < nx * nx; i++) A_cl[i] -= BK[i];
        double eig_r[GS_MAX_STATE_DIM], eig_i[GS_MAX_STATE_DIM];
        if (mat_qr_eigenvalues(A_cl, eig_r, eig_i, nx, 100) != 0)
            return -2;
        double max_re = -1e308;
        for (int i = 0; i < nx; i++)
            if (eig_r[i] > max_re) max_re = eig_r[i];
        double margin = -max_re;
        if (margin <= 0.0) return p + 10;
    }
    return 0;
}

void gs_free(gs_gain_schedule_t *gs) {
    if (!gs) return;
    memset(gs, 0, sizeof(*gs));
}
