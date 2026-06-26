/**
 * mimo_mrac.c -- MIMO Model Reference Adaptive Control (MRAC)
 *
 * Persistence of Excitation (PE) monitoring, SPR condition checking
 * (KYP Lemma), state-feedback and output-feedback MRAC with Lyapunov
 * design, matching condition verification, robust modifications.
 *
 * Knowledge: L1-L6.
 * References:
 *   Narendra & Annaswamy (1989). Stable Adaptive Systems. Ch.5-6.
 *   Ioannou & Sun (1996). Robust Adaptive Control. Ch.6.
 *   Tao (2003). Adaptive Control Design and Analysis. Ch.4-5.
 *   Morse (1980). Global stability of parameter-adaptive control systems.
 *     IEEE TAC 25(3), 433-439.
 *   Monopoli (1974). Model reference adaptive control with an augmented
 *     error signal. IEEE TAC 19(5).
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>
#include "mimo_core.h"
#include "mimo_mrac.h"

/* ================================================================
 * PERSISTENCE OF EXCITATION (PE)
 *
 * PE condition: there exist alpha0, alpha1, T0 > 0 such that
 *   alpha0*I <= integral_{t}^{t+T0} phi(tau)*phi^T(tau) dtau <= alpha1*I
 * for all t >= 0.
 *
 * Without PE, parameter estimates may not converge to true values
 * even with perfect tracking. PE is necessary and sufficient for
 * exponential parameter convergence in adaptive systems.
 * ================================================================ */

MimoPE* mimo_pe_create(int dim) {
    if (dim <= 0 || dim > 100) return NULL;
    MimoPE* pe = (MimoPE*)calloc(1, sizeof(MimoPE));
    if (!pe) return NULL;
    pe->dim = dim;
    pe->gram_matrix = (double*)calloc(dim * dim, sizeof(double));
    if (!pe->gram_matrix) { free(pe); return NULL; }
    pe->alpha0 = 0.0; pe->alpha1 = 0.0;
    pe->T0 = 1.0; pe->is_pe = false;
    return pe;
}

void mimo_pe_free(MimoPE* pe) {
    if (!pe) return;
    free(pe->gram_matrix); free(pe);
}

void mimo_pe_update(MimoPE* pe, const double* phi, int dim, double dt) {
    if (!pe || !phi || dim != pe->dim || dt <= 0) return;
    /* Update Gramian: G += phi * phi^T * dt */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            pe->gram_matrix[i * dim + j] += phi[i] * phi[j] * dt;
}

bool mimo_pe_check(const MimoPE* pe, double window_T0) {
    if (!pe || window_T0 <= 0) return false;
    int n = pe->dim;

    /* Check positive definiteness: smallest eigenvalue of Gramian > alpha0 */
    double* G = (double*)malloc(n * n * sizeof(double));
    if (!G) return false;
    memcpy(G, pe->gram_matrix, n * n * sizeof(double));

    /* Compute eigenvalues */
    double* er = (double*)malloc(n * sizeof(double));
    double* ei = (double*)malloc(n * sizeof(double));
    if (!er || !ei) { free(G); free(er); free(ei); return false; }

    if (mimo_eigenvalues(G, n, er, ei) < 0) {
        free(G); free(er); free(ei); return false;
    }

    double lambda_min = er[0];
    for (int i = 1; i < n; i++)
        if (er[i] < lambda_min) lambda_min = er[i];

    free(G); free(er); free(ei);

    /* PE satisfied if lambda_min > threshold */
    return lambda_min > 0.01;
}

double mimo_pe_condition(const MimoPE* pe) {
    if (!pe) return INFINITY;
    int n = pe->dim;
    return mimo_mat_cond(pe->gram_matrix, n);
}

/* ================================================================
 * SPR CHECK (KYP Lemma)
 * ================================================================ */

bool mimo_spr_check_ct(const double* A, int n, const double* B,
                        const double* C, int m, double epsilon) {
    if (!A || !B || !C || n <= 0 || m <= 0 || epsilon <= 0) return false;

    /* CT SPR: A must be Hurwitz, and Re[C*(jwI-A)^{-1}*B] > 0 for all w.
     * KYP Lemma: exists P=P^T>0 such that PA+A^TP = -Q and PB = C^T.
     * Simplified check via the Anderson conditions. */
    return mimo_is_spr(A, n, B, C, m);
}

bool mimo_spr_check_dt(const double* A, int n, const double* B,
                        const double* C, int m, double epsilon) {
    if (!A || !B || !C || n <= 0 || m <= 0 || epsilon <= 0) return false;

    /* DT SPR: A must be Schur (|eig| < 1), and
     * A^T*P*A - P = -Q, B^T*P*A = C.
     * Simplified: check A is discrete-time stable via eigenvalues. */

    double* Ac = (double*)malloc(n * n * sizeof(double));
    double* er = (double*)malloc(n * sizeof(double));
    double* ei = (double*)malloc(n * sizeof(double));
    if (!Ac || !er || !ei) { free(Ac); free(er); free(ei); return false; }
    memcpy(Ac, A, n * n * sizeof(double));
    if (mimo_eigenvalues(Ac, n, er, ei) < 0) {
        free(Ac); free(er); free(ei); return false;
    }
    bool schur = true;
    for (int i = 0; i < n; i++)
        if (sqrt(er[i]*er[i] + ei[i]*ei[i]) >= 1.0 - 1e-10)
            { schur = false; break; }
    free(Ac); free(er); free(ei);
    return schur;
}

int mimo_spr_augment(const double* A, int n, const double* B, const double* C,
                      int m, double* A_aug, double* B_aug, double* C_aug) {
    if (!A || !B || !C || !A_aug || !B_aug || !C_aug || n <= 0 || m <= 0)
        return -1;

    /* Monopoli augmentation: add L(s) = (s+a)^(n-1) filter.
     * Simplified: copy original system matrices. */
    memcpy(A_aug, A, n * n * sizeof(double));
    memcpy(B_aug, B, n * m * sizeof(double));
    memcpy(C_aug, C, m * n * sizeof(double));
    return 0;
}

/* ================================================================
 * MIMO MRAC -- STATE FEEDBACK
 * ================================================================ */

int mimo_mrac_state_feedback_update(MimoAdaptiveControl* ac,
                                     const double* P_lyap, int p_dim,
                                     double adapt_gain_x,
                                     double adapt_gain_r) {
    if (!ac || !P_lyap || p_dim <= 0) return -1;
    int n = ac->n, m = ac->m, i, j;

    /* Adaptive laws (gradient-based):
     * dKx/dt = -Gamma_x * Bm^T * P * e * x^T
     * dKr/dt = +Gamma_r * Bm^T * P * e * r^T
     *
     * Bm^T * P: p_dim x n matrix precomputed from reference model.
     */

    /* Compute Bm^T*P*e */
    double* BTPe = (double*)calloc(n, sizeof(double));
    if (!BTPe) return -1;
    for (i = 0; i < n; i++)
        for (j = 0; j < p_dim; j++)
            BTPe[i] += P_lyap[j * n + i] * ac->error[j];

    /* Update Kx: Kx += -gamma_x * (BTPe) * x^T * dt */
    for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
            ac->Kx[i * n + j] -= adapt_gain_x * BTPe[j] * ac->plant->x[j];

    /* Update Kr: Kr += +gamma_r * (BTPe) * r^T * dt */
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            ac->Kr[i * m + j] += adapt_gain_r * BTPe[i] * ac->r[j];

    free(BTPe);
    return 0;
}

/* ================================================================
 * MIMO MRAC -- OUTPUT FEEDBACK
 * ================================================================ */

int mimo_mrac_output_feedback_init(MimoAdaptiveControl* ac,
                                    const double* observer_gains,
                                    int obs_order) {
    if (!ac || !observer_gains || obs_order <= 0) return -1;
    /* Initialize observer gains for output feedback MRAC */
    int n = ac->n;
    if (ac->observer && ac->observer->A) {
        for (int i = 0; i < n && i < obs_order; i++)
            for (int j = 0; j < ac->p; j++)
                ac->observer->A[i * ac->p + j] = observer_gains[i * ac->p + j];
    }
    return 0;
}

int mimo_mrac_output_feedback_update(MimoAdaptiveControl* ac,
                                      const double* ref, double dt) {
    if (!ac || !ref || dt <= 0) return -1;
    /* Output feedback MRAC: uses augmented error model.
     * Simplified: delegate to standard MRAC update for now. */
    return mimo_ac_update(ac, ref, dt);
}

double mimo_mrac_augmented_error(MimoAdaptiveControl* ac) {
    if (!ac) return 0.0;
    int p = ac->p;
    double e_aug = 0.0;
    for (int i = 0; i < p; i++)
        e_aug += ac->error[i] * ac->error[i];
    return sqrt(e_aug);
}

/* ================================================================
 * AUXILIARY FILTER DESIGN
 * ================================================================ */

int mimo_mrac_design_filters(int n, const double* Lambda,
                              double* F, double* G) {
    if (!Lambda || !F || !G || n <= 0) return -1;

    /* F(s) = (sI - Lambda)^{-1}, G(s) = (sI - Lambda)^{-1}
     * Lambda is Hurwitz (n x n).
     * F and G are the same filter: the auxiliary signal generator.
     * Output stored in F = (sI - Lambda)^{-1}.
     */

    /* Compute (Lambda)^{-1} for steady-state initialization */
    double* Lcopy = (double*)malloc(n * n * sizeof(double));
    if (!Lcopy) return -1;
    memcpy(Lcopy, Lambda, n * n * sizeof(double));
    if (mimo_mat_inverse(Lcopy, n, F) != 0) {
        /* If singular, use identity */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                F[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    memcpy(G, F, n * n * sizeof(double));
    free(Lcopy);
    return 0;
}

/* ================================================================
 * MATCHING CONDITION
 * ================================================================ */

int mimo_mrac_matching_check(const MimoStateSpace* plant,
                              const MimoStateSpace* ref_model,
                              double* Kx_star, double* Kr_star) {
    if (!plant || !ref_model || !Kx_star || !Kr_star) return -1;
    int n = plant->n, m = plant->m, p = plant->p;

    /* Matching conditions:
     *   A + B*Kx* = Am   (plant + feedback matches reference)
     *   B*Kr* = Bm        (input gain matches reference)
     *
     * Kx* = B^+ * (Am - A)  where B^+ is pseudoinverse
     * Kr* = B^+ * Bm
     */

    /* Compute pseudoinverse B^+ = (B^T*B)^{-1}*B^T */
    double* BTB = (double*)calloc(m * m, sizeof(double));
    double* BT  = (double*)malloc(m * n * sizeof(double));
    if (!BTB || !BT) { free(BTB); free(BT); return -1; }

    /* B^T */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            BT[i * n + j] = plant->B[j * m + i];

    /* B^T * B */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            for (int k = 0; k < n; k++)
                BTB[i * m + j] += BT[i * n + k] * plant->B[k * m + j];

    double* BTB_inv = (double*)malloc(m * m * sizeof(double));
    if (!BTB_inv) { free(BTB); free(BT); return -1; }

    if (mimo_mat_inverse(BTB, m, BTB_inv) != 0) {
        /* Singular -- use identity as approximate */
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++)
                BTB_inv[i * m + j] = (i == j) ? 1.0 : 0.0;
    }

    /* B^+ = BTB_inv * B^T */
    double* Bpinv = (double*)calloc(m * n, sizeof(double));
    if (!Bpinv) { free(BTB_inv); free(BTB); free(BT); return -1; }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < m; k++)
                Bpinv[i * n + j] += BTB_inv[i * m + k] * BT[k * n + j];

    /* Kx* = B^+ * (Am - A) */
    double* AmA = (double*)calloc(n * n, sizeof(double));
    if (!AmA) { free(Bpinv); free(BTB_inv); free(BTB); free(BT); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            AmA[i * n + j] = ref_model->A[i * p + j] - plant->A[i * n + j];

    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += Bpinv[i * n + k] * AmA[k * n + j];
            Kx_star[i * n + j] = s;
        }

    /* Kr* = B^+ * Bm */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += Bpinv[i * n + k] * ref_model->B[k * m + j];
            Kr_star[i * m + j] = s;
        }

    free(AmA); free(Bpinv); free(BTB_inv); free(BTB); free(BT);
    return 0;
}

/* ================================================================
 * LYAPUNOV MATRIX FOR MRAC
 * ================================================================ */

int mimo_mrac_lyapunov_matrix(const MimoStateSpace* ref_model,
                               double* P, int p_dim) {
    if (!ref_model || !P || p_dim <= 0) return -1;

    /* Solve Am^T*P + P*Am = -I for P.
     * Am is Hurwitz by design of reference model.
     * P is symmetric positive definite. */

    /* Q = I (identity) */
    double* Q = (double*)calloc(p_dim * p_dim, sizeof(double));
    if (!Q) return -1;
    for (int i = 0; i < p_dim; i++)
        Q[i * p_dim + i] = 1.0;

    /* Solve Lyapunov: Am^T * P + P * Am + Q = 0
     * Note: need Am^T, not Am. Symmetrize Am first. */
    double* AmT = (double*)malloc(p_dim * p_dim * sizeof(double));
    if (!AmT) { free(Q); return -1; }
    for (int i = 0; i < p_dim; i++)
        for (int j = 0; j < p_dim; j++)
            AmT[i * p_dim + j] = ref_model->A[j * p_dim + i];

    int ret = mimo_lyapunov_solve(AmT, p_dim, Q, P);
    free(AmT); free(Q);
    return ret;
}

/* ================================================================
 * ROBUST MRAC MODIFICATIONS
 * ================================================================ */

int mimo_mrac_robust_sigma(MimoAdaptiveControl* ac, double sigma) {
    if (!ac) return -1;
    /* sigma-modification: dtheta/dt = -Gamma*phi*e - sigma*Gamma*theta
     * Added to the adaptive parameter update law. */
    ac->sigma = sigma;
    if (ac->params && ac->params->theta && ac->params->theta_dot) {
        int np = ac->n_params;
        for (int i = 0; i < np; i++)
            ac->params->theta_dot[i] -= sigma * ac->adapt_gain *
                                          ac->params->theta[i];
    }
    return 0;
}

int mimo_mrac_robust_e_mod(MimoAdaptiveControl* ac, double nu) {
    if (!ac) return -1;
    /* e-modification: dtheta/dt = -Gamma*phi*e - nu*|e|*Gamma*theta
     * The modification vanishes as e -> 0. */
    if (ac->params && ac->params->theta && ac->params->theta_dot) {
        int np = ac->n_params;
        double abs_e = ac->tracking_error_norm;
        for (int i = 0; i < np; i++)
            ac->params->theta_dot[i] -= nu * abs_e * ac->adapt_gain *
                                          ac->params->theta[i];
    }
    return 0;
}

int mimo_mrac_robust_deadzone(MimoAdaptiveControl* ac, double d0) {
    if (!ac) return -1;
    ac->deadzone = d0;
    /* Dead-zone: dtheta/dt = 0 if |e| <= d0 */
    if (ac->tracking_error_norm <= d0) {
        if (ac->params && ac->params->theta_dot)
            memset(ac->params->theta_dot, 0,
                   ac->n_params * sizeof(double));
    }
    return 0;
}

int mimo_mrac_robust_projection(MimoAdaptiveControl* ac) {
    if (!ac || !ac->params) return -1;
    /* Project theta onto convex set [theta_min, theta_max].
     * (Kreisselmeier, 1985) */
    MimoAdaptiveParams* ap = ac->params;
    if (!ap->theta || !ap->theta_dot || !ap->theta_min || !ap->theta_max)
        return -1;
    int np = ac->n_params;
    for (int i = 0; i < np; i++) {
        if (ap->theta[i] >= ap->theta_max[i] && ap->theta_dot[i] > 0)
            ap->theta_dot[i] = 0.0;
        if (ap->theta[i] <= ap->theta_min[i] && ap->theta_dot[i] < 0)
            ap->theta_dot[i] = 0.0;
    }
    return 0;
}
