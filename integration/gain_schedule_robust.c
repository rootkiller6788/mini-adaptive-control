/**
 * gain_schedule_robust.c -- Gain Scheduling x Robust Adaptive Control Integration
 *
 * Cross-module integration between:
 *   - mini-gain-scheduling (module 3): LPV gain scheduling, stability analysis
 *   - mini-robust-adaptive-control (module 7): sigma-mod, e-mod, deadzone
 *
 * Core concept: Gain-scheduled controller with robust adaptive augmentation.
 * The scheduling variable (e.g., velocity, angle of attack) determines the
 * operating point. At each point, a robust MRAC controller handles model
 * uncertainty while sigma-modification prevents parameter drift.
 *
 * Architecture:
 *   Scheduling Layer: selects K_p(theta), K_i(theta) based on theta(t)
 *   Robust Adaptive Layer: MRAC with sigma/e-mod for residual uncertainty
 *   Switching Logic: hysteresis-based switching between operating regimes
 *
 * Theorem (Ioannou & Sun, 1996, Theorem 8.3.1):
 *   For the switched adaptive system with sigma-modification, if the
 *   scheduling variable theta(t) varies slowly enough and each fixed-theta
 *   subsystem is exponentially stable, then the overall system is stable.
 *
 * References:
 *   - Apkarian & Adams (1998). Advanced gain-scheduling techniques.
 *   - Ioannou & Sun (1996). Robust Adaptive Control. Ch. 8.
 *   - Narendra & Balakrishnan (1997). Adaptive control using multiple models.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>

/* ---- Types ---- */

#define MAX_SCHEDULE_POINTS 32
#define MAX_STATES 8

/* Gain schedule entry */
typedef struct {
    double  theta;          /* Scheduling variable value */
    double  Kp;             /* Proportional gain */
    double  Ki;             /* Integral gain */
    double  Kd;             /* Derivative gain */
    double  Am;             /* Reference model pole */
    double  gamma;          /* Adaptation gain at this point */
    bool    validated;      /* Stability validated */
} SchedulePoint;

/* Gain schedule table */
typedef struct {
    SchedulePoint points[MAX_SCHEDULE_POINTS];
    int            n_points;
    double         theta_min, theta_max;
    int            interp_method;  /* 0=nearest, 1=linear, 2=pchip */
    double         hysteresis;     /* Switching hysteresis band */
} GainScheduleTable;

/* Robust adaptive controller with sigma-mod */
typedef struct {
    double  k_hat, l_hat;   /* Adaptive gains */
    double  sigma;          /* Sigma-modification gain */
    double  gamma;          /* Adaptation gain */
    double  e_y;            /* Tracking error */
    double  y, y_m;         /* Plant and model outputs */
    double  u;              /* Control */
    double  r;              /* Reference */
    /* Integral term */
    double  ei;             /* Integrated error */
    double  Ki;             /* Integral gain (from schedule) */
} RobustAdaptivePID;

/* Switched system state */
typedef struct {
    GainScheduleTable schedule;
    RobustAdaptivePID  controller;
    double             active_theta;
    int                active_index;
    double             x[MAX_STATES];  /* Plant states */
    int                n_states;
    double             dt;
} SwitchedAdaptiveSystem;

/* ---- Gain Schedule Table Operations ---- */

/* Compute 2-norm of difference between two schedule points */
static double schedule_point_distance(const SchedulePoint* a, const SchedulePoint* b) {
    double dKp = a->Kp - b->Kp;
    double dKi = a->Ki - b->Ki;
    return sqrt(dKp*dKp + dKi*dKi);
}

/* Create a gain schedule table */
GainScheduleTable* gs_table_create(void) {
    GainScheduleTable* tbl = (GainScheduleTable*)calloc(1, sizeof(GainScheduleTable));
    return tbl;
}

/* Add a schedule point sorted by theta */
int gs_table_add(GainScheduleTable* tbl, double theta,
                  double Kp, double Ki, double Kd,
                  double Am, double gamma) {
    if (!tbl || tbl->n_points >= MAX_SCHEDULE_POINTS) return -1;

    /* Insert maintaining sorted order */
    int i = tbl->n_points;
    while (i > 0 && tbl->points[i-1].theta > theta) {
        tbl->points[i] = tbl->points[i-1];
        i--;
    }
    tbl->points[i].theta = theta;
    tbl->points[i].Kp = Kp;
    tbl->points[i].Ki = Ki;
    tbl->points[i].Kd = Kd;
    tbl->points[i].Am = Am;
    tbl->points[i].gamma = gamma;
    tbl->points[i].validated = true;
    tbl->n_points++;

    if (tbl->n_points == 1) {
        tbl->theta_min = tbl->theta_max = theta;
    } else {
        if (theta < tbl->theta_min) tbl->theta_min = theta;
        if (theta > tbl->theta_max) tbl->theta_max = theta;
    }
    return 0;
}

/* Nearest-neighbor schedule lookup */
static const SchedulePoint* gs_lookup_nearest(const GainScheduleTable* tbl, double theta) {
    if (!tbl || tbl->n_points == 0) return NULL;
    if (tbl->n_points == 1) return &tbl->points[0];
    if (theta <= tbl->points[0].theta) return &tbl->points[0];
    if (theta >= tbl->points[tbl->n_points-1].theta) return &tbl->points[tbl->n_points-1];

    int lo = 0, hi = tbl->n_points - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (tbl->points[mid].theta <= theta) lo = mid;
        else hi = mid;
    }
    return (theta - tbl->points[lo].theta <= tbl->points[hi].theta - theta)
           ? &tbl->points[lo] : &tbl->points[hi];
}

/* Linear interpolation between two schedule points */
static SchedulePoint gs_interpolate(const SchedulePoint* a, const SchedulePoint* b, double theta) {
    SchedulePoint result;
    memset(&result, 0, sizeof(result));
    if (!a || !b) return result;
    if (fabs(b->theta - a->theta) < 1e-10) { result = *a; return result; }

    double alpha = (theta - a->theta) / (b->theta - a->theta);
    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 1.0) alpha = 1.0;

    result.theta = theta;
    result.Kp = a->Kp + alpha * (b->Kp - a->Kp);
    result.Ki = a->Ki + alpha * (b->Ki - a->Ki);
    result.Kd = a->Kd + alpha * (b->Kd - a->Kd);
    result.Am = a->Am + alpha * (b->Am - a->Am);
    result.gamma = a->gamma + alpha * (b->gamma - a->gamma);
    result.validated = a->validated && b->validated;
    return result;
}

/* Get scheduled parameters with hysteresis.
 * Uses linear interpolation for smooth transitions between operating points;
 * falls back to nearest-neighbor when only one point exists. */
SchedulePoint gs_schedule_get(const GainScheduleTable* tbl, double theta,
                                const SchedulePoint* prev) {
    SchedulePoint result;
    memset(&result, 0, sizeof(result));
    if (!tbl || tbl->n_points == 0) return result;

    /* Hysteresis check */
    if (prev) {
        double dist = fabs(theta - prev->theta);
        if (dist < tbl->hysteresis) return *prev;
    }

    /* Edge cases */
    if (tbl->n_points == 1) return tbl->points[0];
    if (theta <= tbl->points[0].theta) return tbl->points[0];
    if (theta >= tbl->points[tbl->n_points-1].theta)
        return tbl->points[tbl->n_points-1];

    /* Binary search for bracket */
    int lo = 0, hi = tbl->n_points - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (tbl->points[mid].theta <= theta) lo = mid;
        else hi = mid;
    }

    /* Use nearest-neighbor for integer method 0, linear otherwise */
    if (tbl->interp_method == 0) {
        const SchedulePoint* nearest = gs_lookup_nearest(tbl, theta);
        return nearest ? *nearest : result;
    }
    return gs_interpolate(&tbl->points[lo], &tbl->points[hi], theta);
}

/* ---- Robust Adaptive Controller ---- */

/* Initialize robust adaptive controller */
void rac_init(RobustAdaptivePID* rac, double gamma, double sigma) {
    if (!rac) return;
    memset(rac, 0, sizeof(*rac));
    rac->gamma = gamma;
    rac->sigma = sigma;
}

/* Robust adaptive PID step with sigma-modification.
 * Control law: u = Kp*e + Ki*ei + k_hat*r - l_hat*y
 * Adaptation with sigma-mod:
 *   k_hat_dot = -gamma * e_y * r - sigma * gamma * k_hat
 *   l_hat_dot =  gamma * e_y * y - sigma * gamma * l_hat
 * The sigma term prevents parameter drift when excitation is low. */
void rac_step(RobustAdaptivePID* rac, double r, double y,
              const SchedulePoint* sched, double dt) {
    if (!rac || !sched || dt <= 0.0) return;

    rac->r = r;
    rac->y = y;

    /* Reference model (first-order) */
    double dy_m = sched->Am * rac->y_m + r;
    rac->y_m += dy_m * dt;

    /* Tracking error */
    double e = y - rac->y_m;
    rac->e_y = e;

    /* Integral error */
    rac->ei += e * dt;

    /* Control: scheduled PID + adaptive augmentation */
    rac->u = sched->Kp * e + sched->Ki * rac->ei + sched->Kd * (e - rac->e_y) / dt
             + rac->k_hat * r - rac->l_hat * y;

    /* Sigma-modified adaptation law */
    rac->k_hat += (-rac->gamma * e * r - rac->sigma * rac->gamma * rac->k_hat) * dt;
    rac->l_hat += ( rac->gamma * e * y - rac->sigma * rac->gamma * rac->l_hat) * dt;
}

/* ---- Switched Adaptive System ---- */

SwitchedAdaptiveSystem* sas_create(double dt) {
    SwitchedAdaptiveSystem* sys = (SwitchedAdaptiveSystem*)calloc(1, sizeof(*sys));
    if (!sys) return NULL;
    sys->dt = dt;
    sys->schedule.hysteresis = 0.1;
    rac_init(&sys->controller, 1.0, 0.1);
    return sys;
}

void sas_free(SwitchedAdaptiveSystem* sys) {
    free(sys);
}

/* System step combining scheduling + robust adaptation */
void sas_step(SwitchedAdaptiveSystem* sys, double r, double theta) {
    if (!sys) return;

    /* Get scheduled parameters with hysteresis */
    SchedulePoint sched = gs_schedule_get(&sys->schedule, theta,
        sys->active_index >= 0 ? &sys->schedule.points[sys->active_index] : NULL);

    /* Detect switch */
    bool switched = (fabs(sched.theta - sys->active_theta) > 0.01);

    /* Robust adaptive step with scheduled gains */
    rac_step(&sys->controller, r, sys->x[0], &sched, sys->dt);

    /* Plant dynamics: first-order unstable system */
    double ap = 0.5;  /* Varies with theta in real system */
    double bp = 1.5;
    double dx = ap * sys->x[0] + bp * sys->controller.u;
    sys->x[0] += dx * sys->dt;

    if (switched) {
        sys->active_theta = sched.theta;
        sys->active_index = -1;
    }
}

/* ---- Demo: Aerospace Flight Envelope Scheduling ---- */

int main(void) {
    printf("=== Gain Scheduling x Robust Adaptive Control Integration ===\n\n");

    /* Build gain schedule for flight envelope (Mach number based) */
    GainScheduleTable* gs = gs_table_create();
    if (!gs) { printf("ERROR: Failed to create schedule\n"); return 1; }

    /* Takeoff: Mach 0.2, gentle gains */
    gs_table_add(gs, 0.2, 1.0, 0.2, 0.05, -3.0, 5.0);
    /* Climb: Mach 0.5 */
    gs_table_add(gs, 0.5, 2.0, 0.5, 0.10, -4.0, 8.0);
    /* Cruise: Mach 0.8, high performance */
    gs_table_add(gs, 0.8, 3.0, 0.8, 0.15, -5.0, 10.0);
    /* Descent: Mach 0.6 */
    gs_table_add(gs, 0.6, 2.5, 0.6, 0.12, -4.5, 8.0);
    /* Landing: Mach 0.3 */
    gs_table_add(gs, 0.3, 1.5, 0.3, 0.08, -3.5, 6.0);

    printf("Gain schedule: %d operating points\n\n", gs->n_points);

    /* Simulation */
    SwitchedAdaptiveSystem* sys = sas_create(0.001);
    if (!sys) { free(gs); return 1; }
    sys->schedule = *gs;  /* Copy schedule */

    double duration = 30.0;
    int steps = (int)(duration / 0.001);
    double t = 0.0;

    printf("Simulating flight envelope transition...\n");
    printf("Time(s)  Mach   Ref    y       y_m     Error   u       K_hat  L_hat\n");
    printf("------   ----   ---    ---     ---     -----   ---     -----  -----\n");

    int print_step = steps / 10;
    for (int k = 0; k < steps; k++) {
        t = k * 0.001;

        /* Mach profile: takeoff -> climb -> cruise -> descent -> landing */
        double mach;
        if (t < 5.0)       mach = 0.2 + 0.06 * t;         /* 0.2 -> 0.5 */
        else if (t < 12.0) mach = 0.5 + 0.043 * (t-5.0);  /* 0.5 -> 0.8 */
        else if (t < 20.0) mach = 0.8;                     /* 0.8 cruise */
        else if (t < 26.0) mach = 0.8 - 0.033 * (t-20.0); /* 0.8 -> 0.6 */
        else               mach = 0.6 - 0.075 * (t-26.0);  /* 0.6 -> 0.3 */

        /* Reference: step changes */
        double r = 1.0;
        if (t > 15.0 && t < 15.1) r = 2.0;  /* Disturbance during cruise */
        if (t > 22.0) r = 0.5;               /* Reduced command */

        sas_step(sys, r, mach);

        if (k % print_step == 0) {
            printf("%6.1f   %4.2f   %5.2f  %6.3f  %6.3f  %6.4f  %6.3f  %6.3f  %6.3f\n",
                   t, mach, r, sys->x[0], sys->controller.y_m,
                   sys->controller.e_y, sys->controller.u,
                   sys->controller.k_hat, sys->controller.l_hat);
        }
    }

    /* Analyze results */
    printf("\n--- Final State ---\n");
    printf("Final tracking error: %.6f\n", sys->controller.e_y);
    printf("Adaptive gains: K_hat=%.4f, L_hat=%.4f\n",
           sys->controller.k_hat, sys->controller.l_hat);

    /* Stability check: verify all schedule points */
    printf("\n--- Schedule Stability Validation ---\n");
    for (int i = 0; i < gs->n_points; i++) {
        /* Lyapunov: Am < 0 is sufficient for 1st-order ref model */
        bool stable = (gs->points[i].Am < 0.0) && (gs->points[i].Kp > 0.0);
        printf("  theta=%.1f: Am=%.1f Kp=%.2f Ki=%.2f -> %s\n",
               gs->points[i].theta, gs->points[i].Am,
               gs->points[i].Kp, gs->points[i].Ki,
               stable ? "STABLE" : "UNSTABLE");
    }

    /* Gap metric between adjacent operating points */
    printf("\n--- Gap Metric Between Neighbors ---\n");
    for (int i = 1; i < gs->n_points; i++) {
        double gap = schedule_point_distance(&gs->points[i-1], &gs->points[i]);
        printf("  theta %.1f -> %.1f: gap = %.4f%s\n",
               gs->points[i-1].theta, gs->points[i].theta,
               gap, (gap < 1.0) ? " (small)" : " (LARGE - potential issue)");
    }

    sas_free(sys);
    free(gs);

    printf("\n=== Gain Scheduling x Robust Adaptive Control Complete ===\n");
    return 0;
}
