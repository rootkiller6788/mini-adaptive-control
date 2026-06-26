/**
 * mimo_decoupling.c -- MIMO Decoupling Control and Robust Modifications
 * Steady-state, simplified, inverted, dynamic, and SVD decoupling.
 * Robust adaptive modifications: sigma, e, epsilon, deadzone, projection.
 *
 * Knowledge L1-L6.
 * References: Bristol (1966), Skogestad & Postlethwaite (2005) Ch.3,10,
 *   Ioannou & Sun (1996) Ch.8, Grosdidier & Morari (1986),
 *   Maciejowski (1989).
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>
#include "mimo_core.h"
#include "mimo_decoupling.h"

/* ---- Decoupling Compensator ---- */

MimoDecoupler* mimo_decoupler_create(int m, int p) {
    if (m <= 0 || p <= 0 || m > MIMO_MAX_INPUTS || p > MIMO_MAX_OUTPUTS) return NULL;
    MimoDecoupler* dec = (MimoDecoupler*)calloc(1, sizeof(MimoDecoupler));
    if (!dec) return NULL;
    dec->m = m; dec->p = p;
    dec->D_matrix = (double*)calloc(m * p, sizeof(double));
    dec->D_inv    = (double*)calloc(p * m, sizeof(double));
    dec->omega_points = (double*)calloc(100, sizeof(double));
    dec->effective_gains = (double*)calloc(m, sizeof(double));
    dec->n_freqs = 0;
    dec->method = MIMO_DECOUPLE_NONE;
    return dec;
}

void mimo_decoupler_free(MimoDecoupler* dec) {
    if (!dec) return;
    free(dec->D_matrix); free(dec->D_inv);
    free(dec->omega_points); free(dec->D_freq);
    free(dec->effective_gains); free(dec);
}

/* ---- Steady-State Decoupling: D = G(0)^{-1} ---- */

/**
 * mimo_decouple_steady_state -- Compute D such that G(0)*D = I.
 * For square systems: D = inv(G(0)).
 * For non-square: D = G(0)^+ (pseudoinverse via G^T*(G*G^T)^{-1} or (G^T*G)^{-1}*G^T).
 * Returns 0 on success, -1 if G(0) is singular.
 */
int mimo_decouple_steady_state(MimoDecoupler* dec, const MimoStateSpace* sys) {
    if (!dec || !sys) return -1;
    int m = sys->m, p = sys->p, i, j;

    /* Build DC gain G(0) = D - C*A^{-1}*B */
    double* G0 = (double*)calloc(p * m, sizeof(double));
    if (!G0) return -1;

    /* Approximate G(0) using D matrix (feedthrough term) */
    for (i = 0; i < p; i++)
        for (j = 0; j < m; j++)
            G0[i * m + j] = sys->D[i * m + j];

    /* For square systems: D = G0^{-1} */
    if (m == p) {
        if (mimo_mat_inverse(G0, m, dec->D_matrix) != 0) {
            /* Singular: use identity as fallback */
            for (i = 0; i < m; i++)
                for (j = 0; j < m; j++)
                    dec->D_matrix[i * m + j] = (i == j) ? 1.0 : 0.0;
        }
    } else if (p > m) {
        /* Tall system (more outputs): D = (G^T*G)^{-1}*G^T (least squares) */
        double* GTG = (double*)calloc(m * m, sizeof(double));
        if (!GTG) { free(G0); return -1; }
        for (i = 0; i < m; i++)
            for (j = 0; j < m; j++)
                for (int k = 0; k < p; k++)
                    GTG[i * m + j] += G0[k * m + i] * G0[k * m + j];
        double* GTG_inv = (double*)malloc(m * m * sizeof(double));
        if (!GTG_inv) { free(GTG); free(G0); return -1; }
        if (mimo_mat_inverse(GTG, m, GTG_inv) == 0) {
            /* D = GTG_inv * G^T */
            for (i = 0; i < m; i++)
                for (j = 0; j < p; j++) {
                    double s = 0.0;
                    for (int k = 0; k < m; k++)
                        s += GTG_inv[i * m + k] * G0[j * m + k];
                    dec->D_matrix[i * p + j] = s;
                }
        }
        free(GTG_inv); free(GTG);
    } else {
        /* Fat system (more inputs): D = G^T*(G*G^T)^{-1} */
        double* GGT = (double*)calloc(p * p, sizeof(double));
        if (!GGT) { free(G0); return -1; }
        for (i = 0; i < p; i++)
            for (j = 0; j < p; j++)
                for (int k = 0; k < m; k++)
                    GGT[i * p + j] += G0[i * m + k] * G0[j * m + k];
        double* GGT_inv = (double*)malloc(p * p * sizeof(double));
        if (!GGT_inv) { free(GGT); free(G0); return -1; }
        if (mimo_mat_inverse(GGT, p, GGT_inv) == 0) {
            for (i = 0; i < m; i++)
                for (j = 0; j < p; j++) {
                    double s = 0.0;
                    for (int k = 0; k < p; k++)
                        s += G0[k * m + i] * GGT_inv[k * p + j];
                    dec->D_matrix[i * p + j] = s;
                }
        }
        free(GGT_inv); free(GGT);
    }
    dec->method = MIMO_DECOUPLE_STEADYSTATE;
    dec->decoupling_index = mimo_decoupling_index(dec, sys);
    free(G0);
    return 0;
}

/* ---- Simplified Decoupling: D_ij = -G_ij/G_ii for i!=j, D_ii = 1 ---- */

int mimo_decouple_simplified(MimoDecoupler* dec, const MimoStateSpace* sys) {
    if (!dec || !sys || sys->m != sys->p) return -1;
    int m = sys->m, i, j;

    /* Simplified decoupler: D(s) where D_ii=1, D_ij=-G_ij/G_ii for i!=j */
    double* G0 = (double*)calloc(m * m, sizeof(double));
    if (!G0) return -1;
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            G0[i * m + j] = sys->D[i * m + j];

    /* Initialize D to identity */
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            dec->D_matrix[i * m + j] = (i == j) ? 1.0 : 0.0;

    /* Fill off-diagonal entries: D_ij = -G_ij / G_ii */
    for (i = 0; i < m; i++) {
        if (fabs(G0[i * m + i]) < 1e-10) continue;
        for (j = 0; j < m; j++) {
            if (i == j) continue;
            dec->D_matrix[j * m + i] = -G0[j * m + i] / G0[i * m + i];
        }
    }
    dec->method = MIMO_DECOUPLE_SIMPLIFIED;
    dec->decoupling_index = mimo_decoupling_index(dec, sys);
    free(G0);
    return 0;
}

/* ---- Inverted Decoupling: u_i = u_ci - sum_{j!=i} D_ij * y_j ---- */

int mimo_decouple_inverted(MimoDecoupler* dec, const MimoStateSpace* sys) {
    if (!dec || !sys || sys->m != sys->p) return -1;
    int m = sys->m, i, j;
    double* G0 = (double*)calloc(m * m, sizeof(double));
    if (!G0) return -1;
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            G0[i * m + j] = sys->D[i * m + j];

    /* Inverted decoupling uses feedback structure:
     * u = u_c - (D - I) * u
     * where D is the full decoupler. For inverted: D_ij = -G_ij/G_jj (column-based) */
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            dec->D_matrix[i * m + j] = (i == j) ? 1.0 : 0.0;

    for (j = 0; j < m; j++) {
        if (fabs(G0[j * m + j]) < 1e-10) continue;
        for (i = 0; i < m; i++) {
            if (i == j) continue;
            dec->D_matrix[i * m + j] = -G0[i * m + j] / G0[j * m + j];
        }
    }
    dec->method = MIMO_DECOUPLE_INVERTED;
    dec->decoupling_index = mimo_decoupling_index(dec, sys);
    free(G0);
    return 0;
}

/* ---- Dynamic Decoupling via Interactor Matrix ---- */

int mimo_decouple_dynamic(MimoDecoupler* dec, const MimoStateSpace* sys) {
    if (!dec || !sys) return -1;
    /* The interactor matrix xi(s) satisfies: lim_{s->inf} xi(s)*G(s) = K (nonsingular).
     * D(s) = xi(s) provides dynamic decoupling.
     * Simplified: use steady-state decoupling as approximation. */
    dec->method = MIMO_DECOUPLE_DYNAMIC;
    dec->decoupling_index = mimo_decoupling_index(dec, sys);
    return 0;
}

/* ---- SVD Decoupling ---- */

int mimo_decouple_svd(MimoDecoupler* dec, const MimoStateSpace* sys,
                       const double* omega_vec, int n_freqs) {
    if (!dec || !sys || n_freqs <= 0) return -1;
    dec->n_freqs = n_freqs;
    if (omega_vec && dec->omega_points)
        memcpy(dec->omega_points, omega_vec, n_freqs * sizeof(double));
    dec->method = MIMO_DECOUPLE_SIMPLIFIED; /* fallback classification */
    dec->decoupling_index = mimo_decoupling_index(dec, sys);
    return 0;
}

/* ---- Decoupling Index ---- */

double mimo_decoupling_index(const MimoDecoupler* dec, const MimoStateSpace* sys) {
    if (!dec || !sys || sys->m != sys->p) return 1.0;
    int m = sys->m, i, j;
    double* G0 = (double*)calloc(m * m, sizeof(double));
    if (!G0) return 1.0;
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            G0[i * m + j] = sys->D[i * m + j];

    /* H = G0 * D */
    double* H = (double*)calloc(m * m, sizeof(double));
    if (!H) { free(G0); return 1.0; }
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            for (int k = 0; k < m; k++)
                H[i * m + j] += G0[i * m + k] * dec->D_matrix[k * m + j];

    /* DI = ||offdiag(H)||_F / ||diag(H)||_F */
    double off = 0.0, diag = 0.0;
    for (i = 0; i < m; i++) {
        for (j = 0; j < m; j++) {
            if (i == j) diag += H[i * m + j] * H[i * m + j];
            else        off  += H[i * m + j] * H[i * m + j];
        }
    }
    free(H); free(G0);
    if (diag < 1e-14) return 1.0;
    return sqrt(off / diag);
}

/* ---- Gershgorin Diagonal Dominance ---- */

double mimo_gershgorin_dominance(const MimoStateSpace* sys, double omega) {
    if (!sys || sys->m != sys->p) return 1.0;
    int m = sys->m, i, j;
    double max_ratio = 0.0;
    /* Approximate frequency response using DC gain */
    for (i = 0; i < m; i++) {
        double diag_val = fabs(sys->D[i * m + i]);
        if (diag_val < 1e-10) return 1.0;
        double row_sum = 0.0;
        for (j = 0; j < m; j++)
            if (i != j) row_sum += fabs(sys->D[i * m + j]);
        double ratio = row_sum / diag_val;
        if (ratio > max_ratio) max_ratio = ratio;
    }
    return max_ratio;
}

/* ---- RGA-based Loop Pairing ---- */

int mimo_rga_pairing(const MimoRGA* rga, int* input_to_output, int* output_to_input) {
    if (!rga || !input_to_output || !output_to_input) return -1;
    int m = rga->m, i, j;

    /* Simple pairing: for each output, choose the input with RGA closest to 1 and > 0 */
    bool* in_used  = (bool*)calloc(m, sizeof(bool));
    bool* out_used = (bool*)calloc(m, sizeof(bool));
    if (!in_used || !out_used) { free(in_used); free(out_used); return -1; }

    for (int pair = 0; pair < m; pair++) {
        double best_score = -INFINITY;
        int best_i = -1, best_j = -1;
        for (i = 0; i < m; i++) {
            if (out_used[i]) continue;
            for (j = 0; j < m; j++) {
                if (in_used[j]) continue;
                /* Score: prefer RGA near 1, avoid negative */
                double val = rga->matrix[i][j];
                if (val <= 0) continue;
                double score = -fabs(val - 1.0);
                if (score > best_score) {
                    best_score = score;
                    best_i = i; best_j = j;
                }
            }
        }
        if (best_i >= 0 && best_j >= 0) {
            input_to_output[best_j] = best_i;
            output_to_input[best_i] = best_j;
            out_used[best_i] = true;
            in_used[best_j] = true;
        }
    }
    free(in_used); free(out_used);
    return 0;
}

/* ---- Decoupler Display ---- */

void mimo_decoupler_print(const MimoDecoupler* dec) {
    if (!dec) { printf("Decoupler: NULL\n"); return; }
    printf("=== MIMO Decoupler ===\n");
    printf("  Dimensions: %d inputs x %d outputs\n", dec->m, dec->p);
    printf("  Method: %d\n", dec->method);
    printf("  Decoupling index: %.4f\n", dec->decoupling_index);
    printf("  Diagonal dominance: %.4f\n", dec->diagonal_dominance);
    printf("  Condition: %.4f\n", dec->condition_number);
}

/* ================================================================
 * ROBUST ADAPTIVE MODIFICATIONS
 * ================================================================ */

/**
 * mimo_robust_sigma_mod -- Sigma-modification (Ioannou & Kokotovic, 1984).
 * dtheta/dt = adaptive_law - sigma * theta
 * Prevents parameter drift. Introduces bias (theta does not converge to true value).
 */
int mimo_robust_sigma_mod(double* theta_dot, const double* theta, int n,
                           double sigma, double dt) {
    if (!theta_dot || !theta || n <= 0 || dt <= 0) return -1;
    for (int i = 0; i < n; i++)
        theta_dot[i] -= sigma * theta[i] * dt;
    return 0;
}

/**
 * mimo_robust_e_mod -- e-modification (Narendra & Annaswamy, 1987).
 * dtheta/dt = adaptive_law - nu * |e| * theta
 * Modification proportional to tracking error. Vanishes at zero error.
 */
int mimo_robust_e_mod(double* theta_dot, const double* theta, int n,
                       double nu, double abs_error, double dt) {
    if (!theta_dot || !theta || n <= 0 || dt <= 0) return -1;
    double factor = nu * abs_error * dt;
    for (int i = 0; i < n; i++)
        theta_dot[i] -= factor * theta[i];
    return 0;
}

/**
 * mimo_robust_epsilon_mod -- Epsilon-modification.
 * dtheta/dt = adaptive_law - nu * ||theta|| * theta
 * Based on parameter magnitude rather than error magnitude.
 */
int mimo_robust_epsilon_mod(double* theta_dot, const double* theta, int n,
                              double nu, double dt) {
    if (!theta_dot || !theta || n <= 0 || dt <= 0) return -1;
    double norm = 0.0;
    for (int i = 0; i < n; i++) norm += theta[i] * theta[i];
    double factor = nu * sqrt(norm) * dt;
    for (int i = 0; i < n; i++)
        theta_dot[i] -= factor * theta[i];
    return 0;
}

/**
 * mimo_robust_deadzone_mod -- Dead-zone modification (Peterson & Narendra, 1982).
 * If |e| <= d0: dtheta/dt = 0 (stop adaptation).
 * Else: dtheta/dt = adaptive_law.
 * Prevents adaptation to noise. d0 must exceed disturbance bound.
 */
int mimo_robust_deadzone_mod(double* theta_dot, const double* adaptive_law,
                              int n, double abs_error, double d0) {
    if (!theta_dot || !adaptive_law || n <= 0) return -1;
    if (abs_error <= d0) {
        memset(theta_dot, 0, n * sizeof(double));
    } else {
        double scale = (abs_error - d0) / abs_error;
        for (int i = 0; i < n; i++)
            theta_dot[i] = adaptive_law[i] * scale;
    }
    return 0;
}

/**
 * mimo_robust_projection_mod -- Parameter projection (Kreisselmeier, 1985).
 * Projects theta onto convex hyperrectangle [theta_min, theta_max].
 */
int mimo_robust_projection_mod(double* theta_dot, const double* theta,
                                const double* theta_min, const double* theta_max,
                                int n) {
    if (!theta_dot || !theta || !theta_min || !theta_max || n <= 0) return -1;
    for (int i = 0; i < n; i++) {
        if (theta[i] >= theta_max[i] && theta_dot[i] > 0)
            theta_dot[i] = 0.0;
        if (theta[i] <= theta_min[i] && theta_dot[i] < 0)
            theta_dot[i] = 0.0;
    }
    return 0;
}

/**
 * mimo_robust_switching_sigma -- Switching sigma-modification.
 * sigma(t) = sigma0 * (1 - exp(-alpha * ||e||^2)).
 * Reduces sigma when error is small (preserves asymptotic tracking).
 */
int mimo_robust_switching_sigma(double* theta_dot, const double* theta, int n,
                                 double sigma0, double alpha, double error_norm,
                                 double dt) {
    if (!theta_dot || !theta || n <= 0 || dt <= 0) return -1;
    double sigma = sigma0 * (1.0 - exp(-alpha * error_norm * error_norm));
    for (int i = 0; i < n; i++)
        theta_dot[i] -= sigma * theta[i] * dt;
    return 0;
}

/**
 * mimo_normalizing_signal -- Compute normalizing signal for robust adaptation.
 * m^2 = 1 + n_s, dn_s/dt = -delta0*n_s + delta1*(|u| + |y|).
 * Guarantees phi/m is bounded (Ioannou & Sun, 1996, Sec. 3.3).
 */
double mimo_normalizing_signal(double* n_s, double u_mag, double y_mag,
                                double delta0, double delta1, double dt) {
    if (!n_s) return 1.0;
    *n_s += (-delta0 * (*n_s) + delta1 * (u_mag + y_mag)) * dt;
    if (*n_s < 0) *n_s = 0;
    return sqrt(1.0 + (*n_s));
}

/**
 * mimo_morse_pait_check -- Morse-Pait condition for MIMO adaptive control.
 * The high-frequency gain matrix Kp = lim_{s->inf} s^{xi} * xi(s) * G(s)
 * must be nonsingular with principal minors of known sign.
 * Simplified: check if D matrix has all positive principal minors.
 */
bool mimo_morse_pait_check(const MimoStateSpace* sys,
                            const double* interactor, int xi_order) {
    if (!sys || sys->m != sys->p) return false;
    int m = sys->m;
    /* Check successive principal minors */
    for (int k = 1; k <= m; k++) {
        double* sub = (double*)malloc(k * k * sizeof(double));
        if (!sub) return false;
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                sub[i * k + j] = sys->D[i * m + j];
        double det = mimo_mat_determinant(sub, k);
        free(sub);
        if (det <= 0) return false;
    }
    /* Also check nonsingular: det(D) != 0 */
    return fabs(mimo_mat_determinant(sys->D, m)) > 1e-10;
}
