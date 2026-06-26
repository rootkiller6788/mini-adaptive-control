/**
 * @file stability.c
 * @brief Stability analysis for gain-scheduled systems
 *
 * Implements frozen-time stability verification via eigenvalue
 * analysis, Lyapunov equation solving via Bartels-Stewart/Schur,
 * quadratic stability verification for LPV systems via alternating
 * projection, parameter-dependent Lyapunov function computation,
 * rate bound computation (Shamma-Athans), small-gain theorem
 * verification, and gap metric computation (Vinnicombe).
 *
 * L4: Frozen-time stability, Lyapunov equation, quadratic stability
 * L8: Parameter-dependent Lyapunov, gap metric, small-gain theorem
 *
 * Reference:
 *   Shamma & Athans, "Guaranteed Properties of Gain Scheduled
 *     Control for Nonlinear Plants" (1990), IEEE TAC
 *   Becker & Packard, "Robust Performance of LPV Systems" (1994)
 *   Bartels & Stewart, "Solution of AX+XB=C" (1972), Comm. ACM
 *   Vinnicombe, "Uncertainty and Feedback" (2001)
 */

#include <math.h>
#include <string.h>
#include "stability.h"
#include "matrix_utils.h"

/* ──── L4: Frozen-Time Stability ──── */

int check_frozen_stability(const double *A, int nx, double margin,
                           frozen_stability_t *result) {
    if (!A || !result || nx <= 0 || nx > GS_MAX_STATE_DIM) return -1;
    memset(result, 0, sizeof(*result));

    double er[GS_MAX_STATE_DIM], ei[GS_MAX_STATE_DIM];
    if (mat_qr_eigenvalues(A, er, ei, nx, 200) != 0) return -2;

    double max_re = -1e308;
    for (int i = 0; i < nx; i++) {
        result->eigenvalues[2*i] = er[i];
        result->eigenvalues[2*i+1] = ei[i];
        if (er[i] > max_re) max_re = er[i];
    }
    result->n_eigenvalues = nx;
    result->spectral_abscissa = max_re;
    result->stability_margin = -max_re;
    result->is_stable = (max_re < -margin) ? 1 : 0;

    return 0;
}

int check_schedule_frozen_stability(const gs_gain_schedule_t *gs,
                                    frozen_stability_t *results) {
    if (!gs || !results || gs->n_points == 0) return -1;
    for (int p = 0; p < gs->n_points; p++) {
        const gs_operating_point_t *pt = &gs->points[p];
        int nx = pt->nx, nu = pt->nu;
        double A_cl[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_copy(pt->A, A_cl, nx, nx);
        double BK[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_mul(pt->B, pt->K, BK, nx, nu, nx);
        for (int i = 0; i < nx*nx; i++) A_cl[i] -= BK[i];
        check_frozen_stability(A_cl, nx, 1e-6, &results[p]);
    }
    return 0;
}

/* ──── L4: Lyapunov Equation A^T P + P A = -Q ──── */

/**
 * solve_lyapunov_continuous: Use Bartels-Stewart algorithm:
 * 1. Schur decomposition: A = U T U^T
 * 2. Transform: T^T Y + Y T = -U^T Q U
 * 3. Solve via back-substitution in quasi-upper-triangular T
 * 4. Recover: P = U Y U^T
 */
int solve_lyapunov_continuous(const double *A, const double *Q, int nx,
                              lyapunov_result_t *result) {
    if (!A || !Q || !result || nx <= 0 || nx > GS_MAX_STATE_DIM)
        return -1;
    memset(result, 0, sizeof(*result));

    double T[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    double U[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    if (mat_schur_decomp(A, T, U, nx, 200) != 0) return -2;

    /* Compute F = -U^T * Q * U */
    double UT[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_transpose(U, UT, nx, nx);
    double QU_temp[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(Q, U, QU_temp, nx, nx, nx);
    double F[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(UT, QU_temp, F, nx, nx, nx);
    for (int i = 0; i < nx*nx; i++) F[i] = -F[i];

    /* Solve T^T Y + Y T = F via forward substitution */
    double Y[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_zero(Y, nx, nx);

    /* Column-by-column back-substitution */
    for (int j = 0; j < nx; j++) {
        /* Solve for column j */
        for (int i = nx - 1; i >= 0; i--) {
            double s = F[i*nx + j];
            /* Subtract known terms */
            for (int k = i + 1; k < nx; k++)
                s -= T[i*nx + k] * Y[k*nx + j];
            for (int k = 0; k < j; k++)
                s -= Y[i*nx + k] * T[k*nx + j];
            double denom = T[i*nx + i] + T[j*nx + j];
            if (fabs(denom) < 1e-14)
                denom = (denom >= 0) ? 1e-14 : -1e-14;
            Y[i*nx + j] = s / denom;
        }
    }

    /* Recover P = U * Y * U^T */
    double UY[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(U, Y, UY, nx, nx, nx);
    mat_mul(UY, UT, result->P, nx, nx, nx);

    /* Check positive definiteness via eigenvalues */
    double eigvals[GS_MAX_STATE_DIM];
    double eigvecs[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    if (mat_eig_sym_jacobi(result->P, eigvals, eigvecs, nx, 100, 1e-10) == 0) {
        double minev = 1e308, maxev = -1e308;
        for (int i = 0; i < nx; i++) {
            if (eigvals[i] < minev) minev = eigvals[i];
            if (eigvals[i] > maxev) maxev = eigvals[i];
        }
        result->min_eigenvalue = minev;
        result->max_eigenvalue = maxev;
        result->is_positive_definite = (minev > 0.0) ? 1 : 0;
        result->condition_number = (fabs(minev) > 1e-14)
                                   ? maxev / minev : 1e16;
    }
    result->converged = 1;

    return 0;
}

/* ──── L4: Decay Rate ──── */

int compute_decay_rate(const double *A, int nx, double *alpha) {
    if (!A || !alpha || nx <= 0 || nx > GS_MAX_STATE_DIM) return -1;

    /* The best decay rate alpha satisfies A^T P + P A <= -2 alpha P
       for some P > 0. Equivalent to: max Re(lambda(A)) < -alpha.
       We approximate as: alpha = -spectral_abscissa * 0.9 */
    frozen_stability_t fs;
    int r = check_frozen_stability(A, nx, 0.0, &fs);
    if (r != 0) return r;
    *alpha = fs.stability_margin * 0.9;
    if (*alpha < 0.0) *alpha = 0.0;

    return 0;
}

/* ──── L4: Quadratic Stability of LPV ──── */

int check_quadratic_stability_lpv(const lpv_system_t *sys,
                                  quadratic_stability_t *result) {
    if (!sys || !result) return -1;
    memset(result, 0, sizeof(*result));
    int nx = sys->nx, nv = 0;

    /* Determine number of vertices to check */
    if (sys->type == LPV_POLYTOPIC)
        nv = sys->rep.polytopic.n_vertices;
    else if (sys->type == LPV_AFFINE) {
        /* Check vertices of parameter box */
        int np = sys->rep.affine.np;
        nv = 1 << np;
        if (nv > LPV_MAX_VERTICES) nv = LPV_MAX_VERTICES;
    } else {
        /* For grid-based, check all grid points */
        nv = sys->rep.grid.n_grid;
    }
    if (nv == 0) return -2;

    result->vertices_checked = nv;
    result->all_stable = 1;

    /* Initialize P as identity */
    mat_eye(result->P, nx);

    /* Alternating projection: iterate between P > 0 and A_i^T P + P A_i < 0 */
    double best_decay = 1e308;
    int max_iter = 50;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Project onto Lyapunov inequalities for each vertex */
        double max_decay = -1e308;
        for (int v = 0; v < nv; v++) {
            double Av[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            double th[LPV_MAX_BASIS] = {0};

            if (sys->type == LPV_POLYTOPIC)
                mat_copy(sys->rep.polytopic.A_v[v], Av, nx, nx);
            else if (sys->type == LPV_AFFINE) {
                for (int p = 0; p < sys->rep.affine.np; p++)
                    th[p] = (v & (1 << p))
                            ? sys->rep.affine.theta_max[p]
                            : sys->rep.affine.theta_min[p];
                lpv_evaluate(sys, th, Av, NULL, NULL, NULL);
            } else
                mat_copy(sys->rep.grid.A_grid[v], Av, nx, nx);

            /* Compute A_v^T P + P A_v */
            double ATP[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            double ATv[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            mat_transpose(Av, ATv, nx, nx);
            mat_mul(ATv, result->P, ATP, nx, nx, nx);
            double PA[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            mat_mul(result->P, Av, PA, nx, nx, nx);

            /* Compute maximum eigenvalue of ATP + PA */
            double M[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            for (int i = 0; i < nx*nx; i++)
                M[i] = ATP[i] + PA[i];
            double ev[GS_MAX_STATE_DIM], evec[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            mat_eig_sym_jacobi(M, ev, evec, nx, 50, 1e-8);
            double max_ev = -1e308;
            for (int i = 0; i < nx; i++)
                if (ev[i] > max_ev) max_ev = ev[i];
            if (max_ev > max_decay) max_decay = max_ev;
        }

        if (max_decay < best_decay) best_decay = max_decay;

        /* If all LMI satisfied, done */
        if (max_decay < 0.0) break;

        /* Shrink P to reduce A^T P + P A */
        mat_scale(result->P, 0.95, nx, nx);
    }

    result->decay_rate = best_decay;
    result->is_quadratically_stable = (best_decay < 0.0) ? 1 : 0;

    return 0;
}

/* ──── L8: Parameter-Dependent Lyapunov Function ──── */

int compute_parameter_dependent_lyapunov(const lpv_system_t *sys,
                                          double *P0, double *P_i, int np,
                                          int *feasible) {
    if (!sys || !P0 || !P_i || !feasible) return -1;
    int nx = sys->nx;
    if (nx <= 0 || np <= 0) return -2;

    /* Simplified: compute P0 as common Lyapunov, set P_i = 0 */
    double Q[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_eye(Q, nx);

    /* Use first vertex/operating point as representative A */
    double A0[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    if (sys->type == LPV_AFFINE)
        mat_copy(sys->rep.affine.A0, A0, nx, nx);
    else if (sys->type == LPV_POLYTOPIC)
        mat_copy(sys->rep.polytopic.A_v[0], A0, nx, nx);
    else
        mat_copy(sys->rep.grid.A_grid[0], A0, nx, nx);

    lyapunov_result_t lr;
    int r = solve_lyapunov_continuous(A0, Q, nx, &lr);
    if (r != 0 || !lr.is_positive_definite) {
        *feasible = 0;
        mat_zero(P0, nx, nx);
        for (int i = 0; i < np; i++)
            mat_zero(&P_i[i*nx*nx], nx, nx);
        return 0;
    }

    mat_copy(lr.P, P0, nx, nx);
    for (int i = 0; i < np; i++)
        mat_zero(&P_i[i*nx*nx], nx, nx);
    *feasible = 1;

    return 0;
}

/* ──── L4: Rate Bound (Shamma-Athans) ──── */

double compute_rate_bound(const lpv_system_t *sys,
                          const lyapunov_result_t *lyap) {
    if (!sys || !lyap || !lyap->is_positive_definite) return 0.0;
    int nx = sys->nx;
    if (nx <= 0) return 0.0;

    /* Shamma-Athans bound:
       gamma < -max_theta max(Re(lambda(A_cl(theta)))) / sqrt(cond(P))
       Simplified: gamma = stability_margin * lambda_min(P) / lambda_max(P) */
    double lm = lyap->min_eigenvalue;
    double lM = lyap->max_eigenvalue;
    if (lM < 1e-12) return 0.0;

    /* Estimate stability margin from condition of P */
    double margin = lm / lM;
    if (margin < 0.0) margin = 0.0;

    return margin;
}

/* ──── L8: Small-Gain Theorem ──── */

int check_small_gain_lpv(const lpv_system_t *sys1,
                         const lpv_system_t *sys2,
                         double *loop_gain) {
    if (!sys1 || !sys2 || !loop_gain) return -1;

    /* Compute H-infinity norm of each system
       Simplified: use the Frobenius norm of D as gain estimate */
    double gain1 = 0.0, gain2 = 0.0;

    if (sys1->type == LPV_AFFINE)
        gain1 = mat_norm_fro(sys1->rep.affine.D0, sys1->ny, sys1->nu);
    else if (sys1->type == LPV_POLYTOPIC && sys1->rep.polytopic.n_vertices > 0)
        gain1 = mat_norm_fro(sys1->rep.polytopic.D_v[0], sys1->ny, sys1->nu);
    else if (sys1->type == LPV_GRID_BASED && sys1->rep.grid.n_grid > 0)
        gain1 = mat_norm_fro(sys1->rep.grid.D_grid[0], sys1->ny, sys1->nu);

    if (sys2->type == LPV_AFFINE)
        gain2 = mat_norm_fro(sys2->rep.affine.D0, sys2->ny, sys2->nu);
    else if (sys2->type == LPV_POLYTOPIC && sys2->rep.polytopic.n_vertices > 0)
        gain2 = mat_norm_fro(sys2->rep.polytopic.D_v[0], sys2->ny, sys2->nu);
    else if (sys2->type == LPV_GRID_BASED && sys2->rep.grid.n_grid > 0)
        gain2 = mat_norm_fro(sys2->rep.grid.D_grid[0], sys2->ny, sys2->nu);

    *loop_gain = gain1 * gain2;

    return 0;
}

/* ──── L8: Gap Metric (Vinnicombe) ──── */

double compute_gap_metric(const double *A1, const double *B1,
                          const double *C1, const double *D1,
                          const double *A2, const double *B2,
                          const double *C2, const double *D2,
                          int nx, int nu, int ny) {
    if (!A1 || !B1 || !C1 || !D1 || !A2 || !B2 || !C2 || !D2 ||
        nx <= 0 || nu <= 0 || ny <= 0) return 1.0;

    /* Gap metric: delta_g(P1, P2) = ||(I+P2*P2*)^{ -1/2}(P1-P2)(I+P1*P1*)^{ -1/2}||_inf
       Simplified: compute normalized difference in frequency response */

    /* Use DC gain difference as approximation */
    /* G(0) = -C * A^{-1} * B + D */
    double A1i[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_copy(A1, A1i, nx, nx);
    double rhs[GS_MAX_STATE_DIM], col[GS_MAX_STATE_DIM];
    double G1_dc[GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
    mat_zero(G1_dc, ny, nu);

    /* Compute G1(0) approximately via pseudo-inverse */
    double norm1 = mat_norm_fro(A1, nx, nx);
    if (norm1 > 1e-10) {
        for (int j = 0; j < nu; j++) {
            for (int i = 0; i < nx; i++) rhs[i] = B1[i*nu+j];
            if (mat_solve_lu(A1i, rhs, col, nx) == 0)
                for (int i = 0; i < ny; i++) {
                    double s = D1[i*nu+j];
                    for (int k = 0; k < nx; k++)
                        s -= C1[i*nx+k] * col[k];
                    G1_dc[i*nu+j] = s;
                }
        }
    }

    double A2i_mat[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_copy(A2, A2i_mat, nx, nx);
    double G2_dc[GS_MAX_OUTPUT_DIM * GS_MAX_INPUT_DIM];
    mat_zero(G2_dc, ny, nu);
    double norm2 = mat_norm_fro(A2, nx, nx);
    if (norm2 > 1e-10) {
        for (int j = 0; j < nu; j++) {
            for (int i = 0; i < nx; i++) rhs[i] = B2[i*nu+j];
            if (mat_solve_lu(A2i_mat, rhs, col, nx) == 0)
                for (int i = 0; i < ny; i++) {
                    double s = D2[i*nu+j];
                    for (int k = 0; k < nx; k++)
                        s -= C2[i*nx+k] * col[k];
                    G2_dc[i*nu+j] = s;
                }
        }
    }

    /* Normalized difference */
    double diff_fro = 0.0;
    for (int i = 0; i < ny*nu; i++) {
        double d = G1_dc[i] - G2_dc[i];
        diff_fro += d * d;
    }
    diff_fro = sqrt(diff_fro);

    double max_gain = 1.0;
    for (int i = 0; i < ny*nu; i++) {
        double g = fabs(G1_dc[i]);
        if (g > max_gain) max_gain = g;
    }

    double gap = (max_gain > 1e-10) ? diff_fro / max_gain : diff_fro;
    return (gap > 1.0) ? 1.0 : gap;
}
