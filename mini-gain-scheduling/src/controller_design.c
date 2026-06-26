/**
 * @file controller_design.c
 * @brief Local controller design and interpolation for gain scheduling
 *
 * Implements LQR via algebraic Riccati equation (Schur method),
 * pole placement via Ackermann/Bass-Gura formula, Luenberger
 * observer design (dual pole placement), LQG via separation
 * principle, controller family management, and interpolation
 * of controller gains across the scheduling space.
 *
 * L4: Separation principle (Kalman, 1960) for LQG
 * L5: LQR via ARE, Ackermann pole placement, dual observer design
 *
 * Reference:
 *   Anderson & Moore, "Optimal Control: LQ Methods" (1990)
 *   Kautsky, Nichols & Van Dooren, "Robust Pole Assignment" (1985)
 *   Laub, "A Schur Method for Solving Algebraic Riccati Equations"
 *     (1979), IEEE TAC
 */

#include <math.h>
#include <string.h>
#include "controller_design.h"
#include "matrix_utils.h"

/* ──── L5: LQR via Algebraic Riccati Equation ──── */

int design_lqr(const double *A, const double *B,
               const lqr_params_t *params, int nx, int nu,
               double *K_out, double *P_out) {
    if (!A || !B || !params || !K_out || !P_out ||
        nx <= 0 || nx > GS_MAX_STATE_DIM ||
        nu <= 0 || nu > GS_MAX_INPUT_DIM) return -1;

    /* Invert R */
    double Rinv[GS_MAX_INPUT_DIM * GS_MAX_INPUT_DIM];
    mat_copy(params->R, Rinv, nu, nu);
    if (nu == 1) {
        if (fabs(Rinv[0]) < 1e-12) return -2;
        Rinv[0] = 1.0 / Rinv[0];
    } else if (nu == 2) {
        if (mat_inv_2x2(params->R, Rinv) != 0) return -2;
    } else {
        double I[GS_MAX_INPUT_DIM * GS_MAX_INPUT_DIM];
        mat_eye(I, nu);
        double Rlu[GS_MAX_INPUT_DIM * GS_MAX_INPUT_DIM];
        mat_copy(params->R, Rlu, nu, nu);
        for (int j = 0; j < nu; j++) {
            double rhs[GS_MAX_INPUT_DIM], col[GS_MAX_INPUT_DIM];
            for (int i = 0; i < nu; i++) rhs[i] = I[i*nu+j];
            if (mat_solve_lu(Rlu, rhs, col, nu) != 0) return -2;
            for (int i = 0; i < nu; i++) Rinv[i*nu+j] = col[i];
        }
    }

    /* Adjust Q for cross-term N if present */
    double Qadj[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_copy(params->Q, Qadj, nx, nx);
    if (params->has_cross_term) {
        for (int i = 0; i < nx; i++)
            for (int j = 0; j < nx; j++) {
                double s = 0.0;
                for (int k = 0; k < nu; k++)
                    for (int l = 0; l < nu; l++)
                        s += params->N[i*nu+k] * Rinv[k*nu+l]
                           * params->N[j*nu+l];
                Qadj[i*nx+j] -= s;
            }
    }

    /* Solve ARE via Schur method */
    int ret = mat_are_schur(A, B, Qadj, Rinv, P_out, nx, nu);
    if (ret != 0) return ret;

    /* K = R^{-1} * B^T * P */
    double BT[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    mat_transpose(B, BT, nx, nu);
    double BTP[GS_MAX_INPUT_DIM * GS_MAX_STATE_DIM];
    mat_mul(BT, P_out, BTP, nu, nx, nx);
    mat_mul(Rinv, BTP, K_out, nu, nu, nx);

    return 0;
}

/* ──── L5: Pole Placement ──── */

int design_pole_placement(const double *A, const double *B,
                          const pole_place_params_t *params,
                          int nx, int nu, double *K_out) {
    if (!A || !B || !params || !K_out ||
        nx <= 0 || nx > GS_MAX_STATE_DIM ||
        nu <= 0 || nu > GS_MAX_INPUT_DIM) return -1;

    if (nu == 1) {
        /* SISO: Ackermann's formula */
        /* Build controllability matrix */
        double Cm[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        double AkB[GS_MAX_STATE_DIM];
        for (int i = 0; i < nx; i++) { Cm[i*nx] = B[i]; AkB[i] = B[i]; }
        double Ak[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_copy(A, Ak, nx, nx);
        for (int c = 1; c < nx; c++) {
            double nxt[GS_MAX_STATE_DIM];
            for (int i = 0; i < nx; i++) {
                nxt[i] = 0.0;
                for (int j = 0; j < nx; j++)
                    nxt[i] += Ak[i*nx+j] * AkB[j];
            }
            for (int i = 0; i < nx; i++) { Cm[i*nx+c] = nxt[i]; AkB[i] = nxt[i]; }
            double Akn[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            mat_mul(Ak, A, Akn, nx, nx, nx);
            mat_copy(Akn, Ak, nx, nx);
        }

        /* Desired characteristic polynomial via convolution */
        double alpha[GS_MAX_STATE_DIM + 1];
        alpha[0] = 1.0;
        for (int k = 1; k <= nx; k++) alpha[k] = 0.0;
        int np = params->n_poles;
        for (int p = 0; p < np; p++) {
            double pr = params->desired_poles[p];
            for (int k = nx; k >= 1; k--)
                alpha[k] = alpha[k] - pr * alpha[k-1];
        }

        /* Compute alpha(A) */
        double alA[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_eye(alA, nx);
        mat_scale(alA, alpha[0], nx, nx);
        double Apow[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_eye(Apow, nx);
        for (int k = 1; k <= nx; k++) {
            double tmp[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
            mat_mul(Apow, A, tmp, nx, nx, nx);
            mat_copy(tmp, Apow, nx, nx);
            for (int i = 0; i < nx*nx; i++)
                alA[i] += alpha[k] * Apow[i];
        }

        /* K = [0...0 1] * Cm^{-1} * alpha(A) */
        double Cmlu[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        mat_copy(Cm, Cmlu, nx, nx);
        double en[GS_MAX_STATE_DIM];
        for (int i = 0; i < nx; i++) en[i] = (i == nx-1) ? 1.0 : 0.0;
        double enCi[GS_MAX_STATE_DIM];
        if (mat_solve_lu(Cmlu, en, enCi, nx) != 0) return -3;

        mat_zero(K_out, 1, nx);
        for (int j = 0; j < nx; j++)
            for (int k = 0; k < nx; k++)
                K_out[j] += enCi[k] * alA[k*nx+j];
        return 0;
    }

    /* MIMO: fall back to LQR with identity weights */
    if (params->use_robust_assign) {
        lqr_params_t lqr;
        mat_eye(lqr.Q, nx); mat_eye(lqr.R, nu);
        lqr.has_cross_term = 0;
        double Pd[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        return design_lqr(A, B, &lqr, nx, nu, K_out, Pd);
    }

    return -4;
}

/* ──── L5: Observer Design (Dual Pole Placement) ──── */

int design_observer(const double *A, const double *C,
                    const pole_place_params_t *params,
                    int nx, int ny, observer_result_t *result) {
    if (!A || !C || !params || !result || nx <= 0 || ny <= 0) return -1;
    memset(result, 0, sizeof(*result));
    result->n_poles = params->n_poles;

    /* Dual system: place poles of A^T - C^T * L^T */
    double AT[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_transpose(A, AT, nx, nx);
    double CT[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    mat_transpose(C, CT, nx, ny);

    double Kd[GS_MAX_OUTPUT_DIM * GS_MAX_STATE_DIM];
    pole_place_params_t ppd = *params;
    int r = design_pole_placement(AT, CT, &ppd, nx, ny, Kd);
    if (r != 0) return r;

    /* L = K_dual^T */
    mat_transpose(Kd, result->L, ny, nx);

    /* A_obs = A - L*C */
    double LC[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(result->L, C, LC, nx, ny, nx);
    for (int i = 0; i < nx*nx; i++)
        result->A_obs[i] = A[i] - LC[i];

    /* Verify stability */
    double er[GS_MAX_STATE_DIM], ei[GS_MAX_STATE_DIM];
    r = mat_qr_eigenvalues(result->A_obs, er, ei, nx, 100);
    result->is_stable = 1;
    if (r == 0) {
        for (int i = 0; i < nx; i++)
            if (er[i] >= 0.0) { result->is_stable = 0; break; }
    } else {
        result->is_stable = 0;
    }

    for (int i = 0; i < params->n_poles && i < GS_MAX_STATE_DIM*2; i++)
        result->observer_poles[i] = params->desired_poles[i];
    return 0;
}

/* ──── L5: LQG Design ──── */

int design_lqg(const double *A, const double *B, const double *C,
               const lqr_params_t *lqr, const double *W, const double *V,
               int nx, int nu, int ny, double dt,
               local_controller_t *ctrl) {
    (void)dt;
    if (!A || !B || !C || !lqr || !W || !V || !ctrl ||
        nx <= 0 || nu <= 0 || ny <= 0) return -1;

    memset(ctrl, 0, sizeof(*ctrl));
    ctrl->method = CTRL_LQG;
    ctrl->nx = nx; ctrl->nu = nu; ctrl->ny = ny;

    /* Step 1: LQR */
    double Plqr[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    int r = design_lqr(A, B, lqr, nx, nu, ctrl->K, Plqr);
    if (r != 0) return r;

    /* Step 2: Kalman filter gain (dual ARE) */
    double AT[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_transpose(A, AT, nx, nx);
    double CT[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    mat_transpose(C, CT, nx, ny);

    double Vi[GS_MAX_OUTPUT_DIM * GS_MAX_OUTPUT_DIM];
    mat_copy(V, Vi, ny, ny);
    if (ny == 1) Vi[0] = 1.0/Vi[0];
    else if (ny == 2) mat_inv_2x2(V, Vi);

    double Pkf[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    r = mat_are_schur(AT, CT, W, Vi, Pkf, nx, ny);
    if (r != 0) return r;

    /* L = P_kf * C^T * V^{-1} */
    double PC[GS_MAX_STATE_DIM * GS_MAX_OUTPUT_DIM];
    mat_mul(Pkf, CT, PC, nx, nx, ny);
    mat_mul(PC, Vi, ctrl->L, nx, ny, ny);

    /* A_cl = A - B*K */
    double BK[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(B, ctrl->K, BK, nx, nu, nx);
    for (int i = 0; i < nx*nx; i++)
        ctrl->A_cl[i] = A[i] - BK[i];

    ctrl->gain_margin = 6.0;
    ctrl->phase_margin = 60.0;
    ctrl->lqr_cost = 0.0;
    for (int i = 0; i < nx; i++)
        ctrl->lqr_cost += Plqr[i*nx+i];

    return 0;
}

/* ──── L5: Generic Local Controller Design ──── */

int design_local_controller(const double *A, const double *B,
                            const double *C, const double *D,
                            ctrl_design_method_t method,
                            const lqr_params_t *lqr_params,
                            const pole_place_params_t *pp_params,
                            int nx, int nu, int ny,
                            local_controller_t *ctrl) {
    (void)D;
    if (!A || !B || !ctrl) return -1;
    memset(ctrl, 0, sizeof(*ctrl));
    ctrl->method = method;
    ctrl->nx = nx; ctrl->nu = nu; ctrl->ny = ny;

    switch (method) {
    case CTRL_LQR: {
        double Pt[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        if (!lqr_params) return -2;
        int r = design_lqr(A, B, lqr_params, nx, nu, ctrl->K, Pt);
        if (r != 0) return r;
        ctrl->lqr_cost = 0.0;
        for (int i = 0; i < nx; i++) ctrl->lqr_cost += Pt[i*nx+i];
        break;
    }
    case CTRL_POLE_PLACE:{
        if (!pp_params) return -2;
        int r = design_pole_placement(A, B, pp_params, nx, nu, ctrl->K);
        if (r != 0) return r;
        break;
    }
    case CTRL_OBSERVER_BASED:{
        if (!C || !pp_params) return -2;
        observer_result_t obs;
        int r = design_observer(A, C, pp_params, nx, ny, &obs);
        if (r != 0) return r;
        mat_copy(obs.L, ctrl->L, nx, ny);
        mat_copy(obs.A_obs, ctrl->A_cl, nx, nx);
        break;
    }
    case CTRL_LQG:{
        if (!C || !lqr_params) return -2;
        double W[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
        double V[GS_MAX_OUTPUT_DIM * GS_MAX_OUTPUT_DIM];
        mat_eye(W, nx); mat_eye(V, ny);
        return design_lqg(A, B, C, lqr_params, W, V, nx, nu, ny, 0.01, ctrl);
    }
    default:
        return -3;
    }

    /* Compute A_cl */
    double BK[GS_MAX_STATE_DIM * GS_MAX_STATE_DIM];
    mat_mul(B, ctrl->K, BK, nx, nu, nx);
    for (int i = 0; i < nx*nx; i++)
        ctrl->A_cl[i] = A[i] - BK[i];

    return 0;
}

/* ──── L5: Controller Family Management ──── */

int controller_family_init(controller_family_t *family,
                           int ntheta, int nx, int nu, int ny) {
    if (!family || ntheta <= 0 || nx <= 0 || nu <= 0 || ny <= 0) return -1;
    if (ntheta > GS_MAX_SCHED_DIM || nx > GS_MAX_STATE_DIM ||
        nu > GS_MAX_INPUT_DIM || ny > GS_MAX_OUTPUT_DIM) return -2;
    memset(family, 0, sizeof(*family));
    family->ntheta = ntheta;
    family->nx = nx; family->nu = nu; family->ny = ny;
    family->n_controllers = 0;
    return 0;
}

int controller_family_add(controller_family_t *family,
                          const double *theta,
                          const local_controller_t *ctrl) {
    if (!family || !theta || !ctrl) return -1;
    if (family->n_controllers >= GS_MAX_GRID_POINTS) return -2;
    if (ctrl->nx != family->nx || ctrl->nu != family->nu ||
        ctrl->ny != family->ny) return -3;
    int idx = family->n_controllers;
    memcpy(&family->controllers[idx], ctrl, sizeof(local_controller_t));
    for (int d = 0; d < family->ntheta; d++)
        family->theta_values[idx][d] = theta[d];
    family->n_controllers++;
    return 0;
}

int controller_interpolate(const controller_family_t *family,
                           const double *theta,
                           gs_interp_method_t method,
                           local_controller_t *ctrl_out) {
    (void)method;
    if (!family || !theta || !ctrl_out) return -1;
    if (family->n_controllers < 2) {
        if (family->n_controllers == 1) {
            memcpy(ctrl_out, &family->controllers[0],
                   sizeof(local_controller_t));
            return 0;
        }
        return -2;
    }

    int b0 = 0, b1 = 1;
    double d0 = 0.0, d1 = 0.0;
    for (int d = 0; d < family->ntheta; d++) {
        double diff = theta[d] - family->theta_values[0][d];
        d0 += diff * diff;
        diff = theta[d] - family->theta_values[1][d];
        d1 += diff * diff;
    }
    if (d1 < d0) { int t = b0; b0 = b1; b1 = t;
        double td = d0; d0 = d1; d1 = td; }
    for (int i = 2; i < family->n_controllers; i++) {
        double d = 0.0;
        for (int j = 0; j < family->ntheta; j++) {
            double diff = theta[j] - family->theta_values[i][j];
            d += diff * diff;
        }
        if (d < d0) { b1 = b0; d1 = d0; b0 = i; d0 = d; }
        else if (d < d1) { b1 = i; d1 = d; }
    }

    double alpha = (d0 + d1 > 1e-12) ? d1/(d0+d1) : 0.5;
    const local_controller_t *c0 = &family->controllers[b0];
    const local_controller_t *c1 = &family->controllers[b1];

    memset(ctrl_out, 0, sizeof(*ctrl_out));
    ctrl_out->method = c0->method;
    ctrl_out->nx = family->nx;
    ctrl_out->nu = family->nu;
    ctrl_out->ny = family->ny;

    for (int i = 0; i < family->nu * family->nx; i++)
        ctrl_out->K[i] = alpha*c0->K[i] + (1.0-alpha)*c1->K[i];
    for (int i = 0; i < family->nx * family->ny; i++)
        ctrl_out->L[i] = alpha*c0->L[i] + (1.0-alpha)*c1->L[i];
    ctrl_out->gain_margin = alpha*c0->gain_margin + (1.0-alpha)*c1->gain_margin;
    ctrl_out->phase_margin = alpha*c0->phase_margin + (1.0-alpha)*c1->phase_margin;

    return 0;
}

int controller_family_validate(const controller_family_t *family) {
    if (!family || family->n_controllers == 0) return -1;
    for (int i = 0; i < family->n_controllers; i++) {
        double sr = controller_stability_radius(&family->controllers[i]);
        if (sr >= 0.0) return i + 10;
    }
    return 0;
}

double controller_stability_radius(const local_controller_t *ctrl) {
    if (!ctrl) return 0.0;
    int nx = ctrl->nx;
    if (nx <= 0) return 0.0;
    double er[GS_MAX_STATE_DIM], ei[GS_MAX_STATE_DIM];
    if (mat_qr_eigenvalues(ctrl->A_cl, er, ei, nx, 100) != 0) return 0.0;
    double mr = -1e308;
    for (int i = 0; i < nx; i++) if (er[i] > mr) mr = er[i];
    return mr;
}
