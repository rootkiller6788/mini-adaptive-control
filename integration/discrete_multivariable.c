/**
 * discrete_multivariable_integration.c -- Discrete x Multivariable Adaptive Integration
 *
 * Cross-module integration between:
 *   - mini-discrete-adaptive (module 1): Discrete-time adaptive control theory
 *   - mini-multivariable-adaptive (module 5): MIMO state-space, decoupling
 *
 * Core concept: Discrete-time MIMO adaptive control for sampled-data systems.
 * Most real-world MIMO systems are implemented digitally, requiring:
 *   1. Discretization of continuous-time MIMO plant models
 *   2. Discrete-time parameter estimation for MIMO systems
 *   3. Digital implementation of MIMO adaptive control laws
 *   4. Sampling rate analysis for MIMO adaptive stability
 *
 * Architecture:
 *   Sampled MIMO Plant -> Discrete RLS Estimation -> MIMO STR Design
 *   -> Decoupling Compensator -> Control Allocation -> Zero-Order Hold
 *
 * Theorem (Goodwin & Sin, 1984):
 *   For minimum-phase MIMO systems, the discrete-time STR with d-step-ahead
 *   predictor achieves asymptotic tracking if the estimated parameters converge.
 *
 * Key insight:
 *   Input-output interaction in MIMO systems creates coupling that affects
 *   parameter estimation convergence. The interaction measure (RGA) quantifies
 *   which input-output pairs should be paired for decentralized adaptation.
 *
 * References:
 *   - Goodwin & Sin (1984). Adaptive Filtering, Prediction and Control.
 *   - Astrom & Wittenmark (1995). Adaptive Control. Ch. 10, 14.
 *   - Skogestad & Postlethwaite (2005). Multivariable Feedback Control.
 *   - Bristol (1966). On a new measure of interaction for multivariable
 *     process control. IEEE Trans. Auto. Control.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>

/* ---- Types ---- */

#define MIMO_MAX 4
#define DT_HISTORY 100

/* Discrete-time MIMO state-space model: x[k+1] = A x[k] + B u[k]; y[k] = C x[k] */
typedef struct {
    int     n, m, p;              /* States, inputs, outputs */
    double  A[MIMO_MAX*MIMO_MAX];
    double  B[MIMO_MAX*MIMO_MAX];
    double  C[MIMO_MAX*MIMO_MAX];
    double  x[MIMO_MAX];
    double  u[MIMO_MAX];
    double  y[MIMO_MAX];
    double  Ts;                   /* Sampling period */
} DiscreteMIMOPlant;

/* RLS parameter estimation for MIMO (equation-error form) */
typedef struct {
    int     n_params;             /* Total parameters per output */
    int     n_outputs;
    double  theta[MIMO_MAX * MIMO_MAX*2];  /* Parameter estimates */
    double  P[MIMO_MAX * MIMO_MAX*2 * MIMO_MAX * MIMO_MAX*2];  /* Covariance */
    double  lambda;               /* Forgetting factor */
    double  phi[MIMO_MAX * MIMO_MAX*2];  /* Regressor */
    bool    initialized;
} DiscreteMIMORLS;

/* MIMO Interaction measure (RGA - Relative Gain Array) */
typedef struct {
    double  RGA[MIMO_MAX*MIMO_MAX];   /* RGA matrix Lambda = G .* (G^{-1})^T */
    double  NI;                       /* Niederlinski index */
    int     n_io;                     /* Number of inputs = outputs */
    int     pairing[MIMO_MAX];        /* Recommended IO pairing */
} MIMOInteraction;

/* Discrete-time decentralized adaptive controller */
typedef struct {
    int     n_loops;              /* Number of control loops */
    /* Per-loop parameters */
    double  A1[MIMO_MAX], A2[MIMO_MAX];   /* Controller polynomials */
    double  B0[MIMO_MAX], B1[MIMO_MAX];
    double  R[MIMO_MAX], S0[MIMO_MAX], S1[MIMO_MAX];
    int     delay[MIMO_MAX];
    /* History */
    double  u_hist[MIMO_MAX][DT_HISTORY];
    double  y_hist[MIMO_MAX][DT_HISTORY];
    int     hist_idx;
    double  Ts;
} DiscreteMIMOController;

/* ---- Discrete MIMO Plant ---- */

/* Create discrete MIMO plant from continuous-time matrices via Euler discretization */
DiscreteMIMOPlant* dmimo_plant_create(int n, int m, int p, double Ts) {
    if (n < 1 || n > MIMO_MAX || m < 1 || m > MIMO_MAX || p < 1 || p > MIMO_MAX || Ts <= 0)
        return NULL;
    DiscreteMIMOPlant* plant = (DiscreteMIMOPlant*)calloc(1, sizeof(*plant));
    if (!plant) return NULL;
    plant->n = n; plant->m = m; plant->p = p; plant->Ts = Ts;
    return plant;
}

/* Set plant matrices (A, B continuous -> A_d = I + Ts*A, B_d = Ts*B for Euler) */
void dmimo_plant_set_ct(DiscreteMIMOPlant* plant, const double* Ac, const double* Bc, const double* Cc) {
    if (!plant || !Ac || !Bc || !Cc) return;
    int n = plant->n, m = plant->m, p = plant->p;

    /* A_d = I + Ts * A_c (Euler) */
    for (int i = 0; i < n*n; i++) plant->A[i] = (i % (n+1) == 0) ? 1.0 : 0.0;
    for (int i = 0; i < n*n; i++) plant->A[i] += plant->Ts * Ac[i];

    /* B_d = Ts * B_c */
    for (int i = 0; i < n*m; i++) plant->B[i] = plant->Ts * Bc[i];

    /* C_d = C_c */
    for (int i = 0; i < p*n; i++) plant->C[i] = Cc[i];
}

/* Plant step: x[k+1] = A x[k] + B u[k]; y[k] = C x[k] */
void dmimo_plant_step(DiscreteMIMOPlant* plant) {
    if (!plant) return;
    int n = plant->n, m = plant->m, p = plant->p;

    /* y = C * x */
    for (int i = 0; i < p; i++) {
        plant->y[i] = 0.0;
        for (int j = 0; j < n; j++)
            plant->y[i] += plant->C[i*n + j] * plant->x[j];
    }

    /* x_next = A * x + B * u */
    double x_next[MIMO_MAX] = {0};
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) x_next[i] += plant->A[i*n + j] * plant->x[j];
        for (int j = 0; j < m; j++) x_next[i] += plant->B[i*m + j] * plant->u[j];
    }
    memcpy(plant->x, x_next, n * sizeof(double));
}

void dmimo_plant_free(DiscreteMIMOPlant* plant) { free(plant); }

/* ---- MIMO Interaction Analysis (RGA) ---- */

/* Compute RGA = G .* (G^{-1})^T at steady state (G = -C A^{-1} B or DC gain).
 * For discrete-time: G = C (I-A)^{-1} B (steady-state gain) */
MIMOInteraction* mimo_rga_compute(const DiscreteMIMOPlant* plant) {
    if (!plant || plant->p != plant->m) return NULL;
    MIMOInteraction* rga = (MIMOInteraction*)calloc(1, sizeof(*rga));
    if (!rga) return NULL;

    int n = plant->p;  /* Square system */
    rga->n_io = n;

    /* Compute steady-state gain G = C * (I-A)^{-1} * B */
    /* First invert (I-A) */
    double IA[MIMO_MAX*MIMO_MAX];
    for (int i = 0; i < n*n; i++) {
        IA[i] = (i % (n+1) == 0) ? 1.0 - plant->A[i] : -plant->A[i];
    }

    /* Solve (I-A) * X = B for X via Gaussian elimination */
    double G[MIMO_MAX*MIMO_MAX] = {0};
    /* Form augmented matrix [IA | B] */
    double aug[MIMO_MAX * (2*MIMO_MAX)];
    memset(aug, 0, sizeof(aug));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) aug[i*(2*n) + j] = IA[i*n + j];
        for (int j = 0; j < n; j++) aug[i*(2*n) + n + j] = plant->B[i*n + j];
    }

    /* Gaussian elimination with partial pivoting */
    for (int col = 0; col < n; col++) {
        int max_row = col;
        double max_val = fabs(aug[col*(2*n) + col]);
        for (int row = col+1; row < n; row++) {
            if (fabs(aug[row*(2*n) + col]) > max_val) {
                max_val = fabs(aug[row*(2*n) + col]);
                max_row = row;
            }
        }
        if (max_val < 1e-10) continue;
        if (max_row != col) {
            for (int j = 0; j < 2*n; j++) {
                double tmp = aug[col*(2*n) + j];
                aug[col*(2*n) + j] = aug[max_row*(2*n) + j];
                aug[max_row*(2*n) + j] = tmp;
            }
        }
        double pivot = aug[col*(2*n) + col];
        for (int j = 0; j < 2*n; j++) aug[col*(2*n) + j] /= pivot;
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = aug[row*(2*n) + col];
            for (int j = 0; j < 2*n; j++)
                aug[row*(2*n) + j] -= factor * aug[col*(2*n) + j];
        }
    }

    /* Extract G = (I-A)^{-1} * B, then G = C * (I-A)^{-1} * B */
    double IAinv_B[MIMO_MAX*MIMO_MAX];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            IAinv_B[i*n + j] = aug[i*(2*n) + n + j];

    /* G = C * IAinv_B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            G[i*n + j] = 0.0;
            for (int k = 0; k < n; k++)
                G[i*n + j] += plant->C[i*plant->n + k] * IAinv_B[k*n + j];
        }

    /* Compute RGA: lambda_ij = g_ij * (G^{-1})_ji */
    /* Inverse G via same Gaussian elimination approach */
    double Ginv[MIMO_MAX*MIMO_MAX];
    double work[MIMO_MAX*(2*MIMO_MAX)];
    memset(work, 0, sizeof(work));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) work[i*(2*n) + j] = G[i*n + j];
        work[i*(2*n) + n + i] = 1.0;
    }

    for (int col = 0; col < n; col++) {
        int max_row = col;
        double max_v = fabs(work[col*(2*n) + col]);
        for (int row = col+1; row < n; row++)
            if (fabs(work[row*(2*n) + col]) > max_v) {
                max_v = fabs(work[row*(2*n) + col]); max_row = row;
            }
        if (max_v < 1e-10) continue;
        if (max_row != col)
            for (int j = 0; j < 2*n; j++) {
                double t = work[col*(2*n) + j];
                work[col*(2*n) + j] = work[max_row*(2*n) + j];
                work[max_row*(2*n) + j] = t;
            }
        double piv = work[col*(2*n) + col];
        for (int j = 0; j < 2*n; j++) work[col*(2*n) + j] /= piv;
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double f = work[row*(2*n) + col];
            for (int j = 0; j < 2*n; j++) work[row*(2*n) + j] -= f * work[col*(2*n) + j];
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Ginv[i*n + j] = work[i*(2*n) + n + j];

    /* RGA: Lambda_ij = G_ij * (G^{-1})_ji */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            rga->RGA[i*n + j] = G[i*n + j] * Ginv[j*n + i];

    /* Niederlinski index: NI = det(G) / prod(g_ii) */
    double detG = 0.0;
    if (n == 2) detG = G[0]*G[3] - G[1]*G[2];
    else if (n == 1) detG = G[0];
    double prod_diag = 1.0;
    for (int i = 0; i < n; i++) prod_diag *= G[i*n + i];
    rga->NI = (fabs(prod_diag) > 1e-10) ? detG / prod_diag : 0.0;

    /* Simple pairing: select largest magnitude RGA element per row (greedy) */
    bool used[MIMO_MAX] = {false};
    for (int i = 0; i < n; i++) {
        double best_val = -1.0;
        int best_j = -1;
        for (int j = 0; j < n; j++) {
            if (used[j]) continue;
            double val = fabs(rga->RGA[i*n + j]);
            if (val > best_val) { best_val = val; best_j = j; }
        }
        if (best_j >= 0) {
            rga->pairing[i] = best_j;
            used[best_j] = true;
        }
    }

    return rga;
}

void mimo_rga_free(MIMOInteraction* rga) { free(rga); }

/* ---- Discrete-time Decentralized Adaptive Controller ---- */

DiscreteMIMOController* dmimo_ctrl_create(int n_loops, double Ts,
                                            const int* delays) {
    if (n_loops < 1 || n_loops > MIMO_MAX || Ts <= 0) return NULL;
    DiscreteMIMOController* ctrl = (DiscreteMIMOController*)calloc(1, sizeof(*ctrl));
    if (!ctrl) return NULL;
    ctrl->n_loops = n_loops;
    ctrl->Ts = Ts;
    for (int i = 0; i < n_loops; i++) {
        ctrl->delay[i] = delays ? delays[i] : 1;
        /* Default: deadbeat controller */
        ctrl->B0[i] = 0.5; ctrl->B1[i] = 0.0;
        ctrl->A1[i] = -0.8; ctrl->A2[i] = 0.0;
        ctrl->R[i] = 1.0; ctrl->S0[i] = 0.0; ctrl->S1[i] = 0.0;
    }
    return ctrl;
}

/* Compute decentralized control: u_i[k] = (r_i - S0*y_i - S1*y_i[k-1]) / R_i */
void dmimo_ctrl_step(DiscreteMIMOController* ctrl, const double* r,
                      const double* y, double* u) {
    if (!ctrl || !r || !y || !u) return;

    for (int i = 0; i < ctrl->n_loops; i++) {
        /* Deadbeat with adaptive feedforward */
        u[i] = (r[i] - ctrl->S0[i] * y[i]) / ctrl->R[i];
        if (ctrl->hist_idx > 0) {
            int prev = (ctrl->hist_idx - 1 + DT_HISTORY) % DT_HISTORY;
            u[i] -= ctrl->S1[i] * ctrl->y_hist[i][prev] / ctrl->R[i];
        }
        /* Saturate */
        if (u[i] > 10.0) u[i] = 10.0;
        if (u[i] < -10.0) u[i] = -10.0;
    }

    /* Store history */
    for (int i = 0; i < ctrl->n_loops; i++) {
        ctrl->u_hist[i][ctrl->hist_idx] = u[i];
        ctrl->y_hist[i][ctrl->hist_idx] = y[i];
    }
    ctrl->hist_idx = (ctrl->hist_idx + 1) % DT_HISTORY;
}

/* Update controller based on RGA pairing recommendations */
void dmimo_ctrl_update_from_rga(DiscreteMIMOController* ctrl,
                                 const MIMOInteraction* rga,
                                 const double* estimated_gains) {
    if (!ctrl || !rga) return;
    for (int i = 0; i < ctrl->n_loops && i < rga->n_io; i++) {
        int paired = rga->pairing[i];
        double g = (estimated_gains && paired >= 0) ? estimated_gains[paired] : 1.0;
        /* Deadbeat: R = B0, S0 = A1*B0/B1 */
        ctrl->R[i] = fmax(fabs(g), 0.1);
        ctrl->B0[i] = g;
    }
}

void dmimo_ctrl_free(DiscreteMIMOController* ctrl) { free(ctrl); }

/* ---- Discrete MIMO RLS Estimator ---- */

DiscreteMIMORLS* dmimo_rls_create(int n_params_total, int n_outputs, double lambda) {
    if (n_params_total < 1 || n_outputs < 1 || lambda <= 0.0 || lambda > 1.0)
        return NULL;
    DiscreteMIMORLS* rls = (DiscreteMIMORLS*)calloc(1, sizeof(*rls));
    if (!rls) return NULL;
    rls->n_params = n_params_total;
    rls->n_outputs = n_outputs;
    rls->lambda = lambda;
    /* Initialize P = 1000 * I */
    for (int i = 0; i < n_params_total; i++)
        rls->P[i * n_params_total + i] = 1000.0;
    rls->initialized = true;
    return rls;
}

/* RLS update: theta[k+1] = theta[k] + P[k]*phi[k]*e[k] / (lambda + phi^T P phi) */
void dmimo_rls_update(DiscreteMIMORLS* rls, const double* phi, int phi_dim,
                       double y_meas, double y_pred, int out_idx) {
    if (!rls || !phi || phi_dim != rls->n_params) return;

    double e = y_meas - y_pred;
    int n = rls->n_params;

    /* P * phi */
    double Pphi[MIMO_MAX * MIMO_MAX*2];
    for (int i = 0; i < n; i++) {
        Pphi[i] = 0.0;
        for (int j = 0; j < n; j++)
            Pphi[i] += rls->P[i*n + j] * phi[j];
    }

    /* phi^T * P * phi */
    double phi_P_phi = 0.0;
    for (int i = 0; i < n; i++) phi_P_phi += phi[i] * Pphi[i];

    double denom = rls->lambda + phi_P_phi;
    if (denom < 1e-10) return;

    /* Update theta */
    int offset = out_idx * n;
    for (int i = 0; i < n; i++)
        rls->theta[offset + i] += Pphi[i] * e / denom;

    /* Update P = (P - P*phi*phi^T*P / denom) / lambda */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            rls->P[i*n + j] = (rls->P[i*n + j] - Pphi[i] * Pphi[j] / denom) / rls->lambda;
}

void dmimo_rls_free(DiscreteMIMORLS* rls) { free(rls); }

/* ---- Integration Demo ---- */

int main(void) {
    printf("=== Discrete-Time x Multivariable Adaptive Control Integration ===\n\n");

    double Ts = 0.1;
    int n_steps = 200;

    /* Test 1: 2x2 MIMO system with RGA-based pairing */
    printf("--- Test 1: 2x2 MIMO System with Interaction Analysis ---\n");

    /* Create plant: 2-state, 2-input, 2-output */
    DiscreteMIMOPlant* plant = dmimo_plant_create(2, 2, 2, Ts);
    if (!plant) { printf("ERROR: Plant creation failed\n"); return 1; }

    /* Continuous-time matrices for an interacting 2x2 system */
    double Ac[4] = {-1.0, 0.2, 0.1, -0.8};   /* Coupled dynamics */
    double Bc[4] = {1.0, 0.3, 0.2, 0.8};     /* Coupled inputs */
    double Cc[4] = {1.0, 0.0, 0.0, 1.0};     /* Identity output */
    dmimo_plant_set_ct(plant, Ac, Bc, Cc);

    /* Initial state */
    plant->x[0] = 0.5; plant->x[1] = -0.3;

    /* Compute RGA for interaction analysis */
    MIMOInteraction* rga = mimo_rga_compute(plant);
    if (rga) {
        printf("RGA Matrix (Lambda):\n");
        for (int i = 0; i < rga->n_io; i++) {
            printf("  Row %d: ", i);
            for (int j = 0; j < rga->n_io; j++)
                printf("%8.4f ", rga->RGA[i * rga->n_io + j]);
            printf(" -> paired with u%d\n", rga->pairing[i]);
        }
        printf("Niederlinski Index: %.4f %s\n",
               rga->NI,
               (rga->NI > 0) ? "(stable pairing possible)" : "(WARNING: unstable pairing)");
        printf("Recommended pairings: y0-u%d, y1-u%d\n\n", rga->pairing[0], rga->pairing[1]);
    }

    /* Create decentralized adaptive controller */
    int delays[2] = {1, 1};
    DiscreteMIMOController* ctrl = dmimo_ctrl_create(2, Ts, delays);

    /* Simulation */
    printf("Step  t      r[0]  y[0]    u[0]    r[1]  y[1]    u[1]    ||e||\n");
    printf("----  ----   ----  ------  ------   ----  ------  ------  -----\n");

    int print_int = n_steps / 10;
    if (print_int < 1) print_int = 1;

    for (int k = 0; k < n_steps; k++) {
        double t = k * Ts;

        /* References: step change at t=5 */
        double r[2] = {1.0, 0.5};
        if (t > 8.0) { r[0] = 0.5; r[1] = 1.0; }

        /* Read outputs */
        double y[2];
        dmimo_plant_step(plant);  /* y = C*x, then x_next = A*x + B*u */
        memcpy(y, plant->y, 2 * sizeof(double));

        /* Compute control */
        double u[2] = {0, 0};
        dmimo_ctrl_step(ctrl, r, y, u);

        /* Apply control */
        plant->u[0] = u[0]; plant->u[1] = u[1];

        if (k % print_int == 0) {
            double e_norm = sqrt((r[0]-y[0])*(r[0]-y[0]) + (r[1]-y[1])*(r[1]-y[1]));
            printf("%4d  %5.1f  %4.1f  %6.4f  %6.4f   %4.1f  %6.4f  %6.4f  %6.4f\n",
                   k, t, r[0], y[0], u[0], r[1], y[1], u[1], e_norm);
        }
    }

    mimo_rga_free(rga);
    dmimo_ctrl_free(ctrl);
    dmimo_plant_free(plant);

    /* Test 2: Sampling rate stability analysis */
    printf("\n--- Test 2: Sampling Rate Stability Analysis ---\n");
    printf("Analyzing maximum allowable sampling period for MIMO adaptive stability.\n");
    printf("Rule of thumb: Ts_max < pi / (5 * max_eigenvalue(Ac))\n\n");

    double max_eig = 0.0;
    double A_test[4] = {-1.0, 0.2, 0.1, -0.8};
    /* Estimate spectral radius via Gershgorin circles */
    for (int i = 0; i < 2; i++) {
        double radius = 0.0;
        for (int j = 0; j < 2; j++)
            if (i != j) radius += fabs(A_test[i*2 + j]);
        double center = fabs(A_test[i*2 + i]);
        if (center + radius > max_eig) max_eig = center + radius;
    }
    double Ts_max = 3.14159 / (5.0 * max_eig);
    printf("Spectral radius bound: %.4f\n", max_eig);
    printf("Recommended max Ts: %.4f s\n", Ts_max);
    printf("Actual Ts used: %.3f s ", Ts);

    if (Ts <= Ts_max) printf("(SAFE - below stability bound)\n");
    else printf("(WARNING - may cause instability!)\n");

    printf("\n=== Discrete x Multivariable Adaptive Control Complete ===\n");
    return 0;
}
