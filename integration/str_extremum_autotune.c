/**
 * str_extremum_autotune.c -- STR x Extremum Seeking Integration
 *
 * Cross-module integration between:
 *   - mini-self-tuning-regulator (module 8): STR design (MV, GMV, pole-place)
 *   - mini-extremum-seeking (module 2): Extremum seeking for auto-tuning
 *
 * Core concept: Use extremum seeking to auto-tune STR hyperparameters.
 * The STR requires design choices (control horizon, penalty weights, pole
 * locations) that are typically tuned by expert engineers. Extremum seeking
 * automates this by treating closed-loop performance as an objective function
 * and using perturbation-based gradient estimation to find optimal parameters.
 *
 * Architecture:
 *   Outer loop (ES): Perturbs STR design parameter theta
 *   Inner loop (STR): Self-tuning regulator with given parameter
 *   Objective: Minimize J = sum(e^2 + rho*u^2) over evaluation window
 *
 * Theorem (Astrom & Wittenmark, 1973):
 *   The minimum variance STR minimizes E[y^2(t+d)] given past data.
 *   Extremum seeking converges to a local minimum of J(theta) under
 *   time-scale separation between ES dynamics and STR dynamics.
 *
 * References:
 *   - Astrom & Wittenmark (1973). On self-tuning regulators. Automatica.
 *   - Krstic & Wang (2000). Stability of extremum seeking.
 *   - Ariyur & Krstic (2003). Real-Time Optimization by Extremum-Seeking.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>

/* ---- Types ---- */

#define STR_MAX_ORDER 8

/* Simple ARX model: A(q) y(t) = B(q) u(t-d) + e(t) */
typedef struct {
    double A[STR_MAX_ORDER+1];  /* A polynomial: a0=1 */
    double B[STR_MAX_ORDER+1];  /* B polynomial */
    int    na, nb;              /* Orders */
    int    delay;               /* Input delay d */
} ARXModel;

/* STR Controller: R(q) u(t) = T(q) r(t) - S(q) y(t) */
typedef struct {
    double R[STR_MAX_ORDER+1];  /* R polynomial */
    double S[STR_MAX_ORDER+1];  /* S polynomial */
    double T[STR_MAX_ORDER+1];  /* T polynomial */
    int    nr, ns, nt;
    double u_history[STR_MAX_ORDER+1];
    double y_history[STR_MAX_ORDER+1];
    int    hist_idx;
} STRController;

/* Extremum Seeking parameters */
typedef struct {
    double  theta;          /* Current parameter estimate */
    double  theta_hat;      /* Optimized parameter */
    double  a;              /* Perturbation amplitude */
    double  omega;          /* Perturbation frequency [rad/s] */
    double  k;              /* Integrator gain */
    double  hpf_cutoff;     /* High-pass filter cutoff */
    double  lpf_cutoff;     /* Low-pass filter cutoff */
    double  hpf_state;      /* HPF state */
    double  lpf_state;      /* LPF state */
    double  xi;             /* Current cost measurement */
    double  best_theta;     /* Best parameter found */
    double  best_cost;      /* Best cost achieved */
} ExtremumSeeker;

/* ---- ARX Plant Simulation ---- */

/* Simulate ARX plant: A(q) y(t) = B(q) u(t-d) */
double arx_simulate(const ARXModel* plant, double u,
                     double* u_hist, double* y_hist, int* hist_idx) {
    if (!plant || !u_hist || !y_hist) return 0.0;

    int d = plant->delay;
    int idx = *hist_idx;

    /* Store current input */
    u_hist[idx] = u;

    /* Compute A(q) y(t) contribution: y(t) = -sum_{i=1}^{na} a_i y(t-i) */
    double y = 0.0;
    for (int i = 1; i <= plant->na; i++) {
        int past_idx = (idx - i + STR_MAX_ORDER + 1) % (STR_MAX_ORDER + 1);
        y -= plant->A[i] * y_hist[past_idx];
    }

    /* Compute B(q) u(t-d) contribution */
    for (int i = 1; i <= plant->nb; i++) {
        int past_idx = (idx - d - i + 1 + STR_MAX_ORDER + 1) % (STR_MAX_ORDER + 1);
        y += plant->B[i] * u_hist[past_idx];
    }

    /* Store output and advance */
    y_hist[idx] = y;
    *hist_idx = (idx + 1) % (STR_MAX_ORDER + 1);

    return y;
}

/* ---- STR Design ---- */

/* Design Minimum Variance (MV) controller.
 * Solves Diophantine: A*E + z^{-d}*F = 1  (simplified).
 * MV control: u(t) = -F/B_e * y(t) where B_e = E*B */
void str_minvar_design(const ARXModel* plant, STRController* ctrl) {
    if (!plant || !ctrl) return;
    memset(ctrl, 0, sizeof(*ctrl));

    /* Simplified MV: R = B, S = A - 1, T = 1 */
    ctrl->nr = plant->nb;
    for (int i = 0; i <= plant->nb; i++) ctrl->R[i] = plant->B[i];
    /* Make R[0] non-zero to avoid algebraic loop */
    if (fabs(ctrl->R[0]) < 1e-6) ctrl->R[0] = 1.0;

    ctrl->ns = plant->na;
    ctrl->S[0] = plant->A[0] - 1.0;  /* A0=1 => S0=0 */
    for (int i = 1; i <= plant->na; i++) ctrl->S[i] = plant->A[i];

    ctrl->nt = 0;
    ctrl->T[0] = 1.0;
}

/* Design Generalized Minimum Variance (GMV) controller.
 * Cost: J = E[y^2(t+d) + lambda * u^2(t)]
 * lambda: control penalty weight (the parameter we auto-tune) */
void str_gmv_design(const ARXModel* plant, STRController* ctrl, double lambda) {
    if (!plant || !ctrl) return;
    memset(ctrl, 0, sizeof(*ctrl));

    /* GMV: R = B + lambda/A0, S = A - 1, T = 1 (simplified) */
    ctrl->nr = plant->nb;
    for (int i = 0; i <= plant->nb; i++) ctrl->R[i] = plant->B[i];

    /* Add penalty to R(0): R(0) += lambda */
    ctrl->R[0] += lambda;
    if (fabs(ctrl->R[0]) < 1e-6) ctrl->R[0] = 1.0;

    ctrl->ns = plant->na;
    ctrl->S[0] = plant->A[0] - 1.0;
    for (int i = 1; i <= plant->na; i++) ctrl->S[i] = plant->A[i];

    ctrl->nt = 0;
    ctrl->T[0] = 1.0;
}

/* Design Pole-Placement controller with desired pole p_des */
void str_poleplace_design(const ARXModel* plant, STRController* ctrl, double p_des) {
    if (!plant || !ctrl || p_des >= 0.0 || p_des <= -2.0) return;
    memset(ctrl, 0, sizeof(*ctrl));

    /* Pole placement: move open-loop pole p_ol to p_des
     * Controller: R*u = T*r - S*y
     * Simplified: S = (p_ol - p_des)/B, R = 1, T = S(1) */
    double p_ol = -plant->A[1];  /* First-order approximation */
    double B0 = (plant->nb >= 0) ? plant->B[1] : 1.0;
    if (fabs(B0) < 1e-6) B0 = 1.0;

    ctrl->nr = 0; ctrl->R[0] = 1.0;
    ctrl->ns = 1;
    ctrl->S[0] = 0.0;
    ctrl->S[1] = (p_ol - p_des) / B0;
    ctrl->nt = 0; ctrl->T[0] = ctrl->S[0] + ctrl->S[1];
}

/* STR control computation: u(t) = (T*r - S*y - R'*u_past) / R0 */
double str_compute_control(const STRController* ctrl, double r,
                            double y, const double* u_hist,
                            const double* y_hist, int hist_idx) {
    if (!ctrl) return 0.0;

    double u = ctrl->T[0] * r - ctrl->S[0] * y;

    for (int i = 1; i <= ctrl->ns; i++) {
        int idx = (hist_idx - i + STR_MAX_ORDER + 1) % (STR_MAX_ORDER + 1);
        u -= ctrl->S[i] * y_hist[idx];
    }
    for (int i = 1; i <= ctrl->nr; i++) {
        int idx = (hist_idx - i + STR_MAX_ORDER + 1) % (STR_MAX_ORDER + 1);
        u -= ctrl->R[i] * u_hist[idx];
    }

    if (fabs(ctrl->R[0]) > 1e-10) u /= ctrl->R[0];
    return u;
}

/* ---- Extremum Seeking ---- */

/* Initialize extremum seeker */
void es_init(ExtremumSeeker* es, double theta0, double a, double omega,
              double k, double hpf_cut, double lpf_cut) {
    if (!es) return;
    memset(es, 0, sizeof(*es));
    es->theta = theta0;
    es->theta_hat = theta0;
    es->a = a;
    es->omega = omega;
    es->k = k;
    es->hpf_cutoff = hpf_cut;
    es->lpf_cutoff = lpf_cut;
    es->best_cost = 1e10;
}

/* Extremum seeking update step.
 * Classic scheme (Krstic & Wang, 2000):
 *   y = f(theta + a*sin(w*t))           // measure cost
 *   y_hp = HPF(y)                       // remove DC
 *   xi = y_hp * sin(w*t)                // demodulate
 *   theta_hat_dot = k * LPF(xi)         // gradient descent */
void es_step(ExtremumSeeker* es, double cost, double t, double dt) {
    if (!es || dt <= 0.0) return;

    /* Perturbation signal */
    double dither = es->a * sin(es->omega * t);

    /* HPF: dy_hp/dt = -hpf_cutoff * y_hp + dy/dt */
    double y_deriv = (cost - es->xi) / dt;
    double hpf_dot = -es->hpf_cutoff * es->hpf_state + y_deriv;
    es->hpf_state += hpf_dot * dt;

    /* Demodulation */
    double demod = es->hpf_state * sin(es->omega * t);

    /* LPF: dxi/dt = -lpf_cutoff * xi + lpf_cutoff * demod */
    double lpf_dot = -es->lpf_cutoff * es->lpf_state + es->lpf_cutoff * demod;
    es->lpf_state += lpf_dot * dt;

    /* Gradient update */
    es->theta_hat += es->k * es->lpf_state * dt;

    /* Update actual parameter (with dither) */
    es->theta = es->theta_hat + dither;

    /* Track best */
    es->xi = cost;
    if (cost < es->best_cost) {
        es->best_cost = cost;
        es->best_theta = es->theta_hat;
    }
}

/* ---- Integrated STR-ES Auto-Tuner ---- */

typedef struct {
    ARXModel        plant;
    STRController   str_ctrl;
    ExtremumSeeker  es;
    double          u_hist[STR_MAX_ORDER+1];
    double          y_hist[STR_MAX_ORDER+1];
    int             hist_idx;
    double          y, u, r;
    int             design_type;  /* 0=MV, 1=GMV, 2=PolePlace */
} STRESAutoTuner;

STRESAutoTuner* stres_create(int design_type) {
    STRESAutoTuner* at = (STRESAutoTuner*)calloc(1, sizeof(*at));
    if (!at) return NULL;

    /* Plant: y(t) - 0.9*y(t-1) = 0.5*u(t-2) + e(t) */
    at->plant.A[0] = 1.0;  at->plant.A[1] = -0.9;
    at->plant.B[0] = 0.0;  at->plant.B[1] = 0.5;
    at->plant.na = 1; at->plant.nb = 1; at->plant.delay = 2;
    at->design_type = design_type;
    at->r = 1.0;

    /* Initialize ES: search for optimal lambda in [0, 5] */
    es_init(&at->es, 1.0, 0.3, 10.0, 2.0, 5.0, 2.0);

    return at;
}

void stres_free(STRESAutoTuner* at) { free(at); }

/* Run STR-ES auto-tuning for given number of steps */
void stres_run(STRESAutoTuner* at, int n_steps, double dt) {
    if (!at) return;

    printf("Step     t       lambda   y        u        cost     best_lambda\n");
    printf("----  -------   ------   -----    -----    ------   -----------\n");

    double cum_cost = 0.0;
    int print_int = n_steps / 15;
    if (print_int < 1) print_int = 1;

    for (int k = 0; k < n_steps; k++) {
        double t = k * dt;

        /* Design STR based on current ES parameter */
        double lambda = at->es.theta;
        if (lambda < 0.01) lambda = 0.01;
        if (lambda > 10.0) lambda = 10.0;

        switch (at->design_type) {
            case 1:  str_gmv_design(&at->plant, &at->str_ctrl, lambda); break;
            case 2:  str_poleplace_design(&at->plant, &at->str_ctrl, -0.2 - lambda); break;
            default: str_minvar_design(&at->plant, &at->str_ctrl); break;
        }

        /* Compute control */
        at->u = str_compute_control(&at->str_ctrl, at->r, at->y,
                                     at->u_hist, at->y_hist, at->hist_idx);

        /* Saturate control */
        if (at->u > 5.0) at->u = 5.0;
        if (at->u < -5.0) at->u = -5.0;

        /* Simulate plant */
        at->y = arx_simulate(&at->plant, at->u, at->u_hist, at->y_hist, &at->hist_idx);

        /* Compute cost: J = y^2 + 0.1*u^2 */
        double cost = at->y * at->y + 0.1 * at->u * at->u;
        cum_cost += cost * dt;

        /* Extremum seeking update */
        es_step(&at->es, cost, t, dt);

        /* Print periodically */
        if (k % print_int == 0 || k == n_steps - 1) {
            printf("%4d  %7.3f  %7.4f  %7.4f  %7.4f  %7.4f  %7.4f\n",
                   k, t, lambda, at->y, at->u, cost, at->es.best_theta);
        }
    }

    printf("\n--- Auto-Tuning Results ---\n");
    printf("Total accumulated cost: %.4f\n", cum_cost);
    printf("Best lambda found: %.4f (cost=%.6f)\n",
           at->es.best_theta, at->es.best_cost);
    printf("Final lambda: %.4f\n", at->es.theta_hat);
    printf("Convergence: %s\n",
           fabs(at->es.theta_hat - at->es.best_theta) < 0.1 ? "STABLE" : "STILL CONVERGING");
}

/* ---- Demo Main ---- */

int main(void) {
    printf("=== STR x Extremum Seeking Auto-Tuning Integration ===\n\n");

    double dt = 0.01;
    int n_steps = 5000;

    /* Test 1: GMV auto-tuning (search for optimal control penalty lambda) */
    printf("--- Test 1: GMV Lambda Auto-Tuning ---\n");
    printf("Objective: Find optimal lambda minimizing J = y^2 + 0.1*u^2\n");
    printf("ES: a=0.3, w=10 rad/s, k=2.0\n\n");

    STRESAutoTuner* at1 = stres_create(1);  /* GMV */
    if (at1) {
        stres_run(at1, n_steps, dt);
        stres_free(at1);
    }

    printf("\n");

    /* Test 2: Pole-placement auto-tuning */
    printf("--- Test 2: Pole-Placement Auto-Tuning ---\n");
    printf("Objective: Find optimal pole location balancing speed vs control effort\n\n");

    STRESAutoTuner* at2 = stres_create(2);  /* Pole placement */
    if (at2) {
        /* Re-init ES with different search range */
        es_init(&at2->es, 0.5, 0.2, 8.0, 1.5, 4.0, 1.5);
        stres_run(at2, n_steps, dt);
        stres_free(at2);
    }

    printf("\n=== STR x Extremum Seeking Integration Complete ===\n");
    return 0;
}
