/**
 * ex1_basic_schedule.c — Basic gain scheduling pipeline
 *
 * Demonstrates: init → add operating points → schedule → control.
 * L1-L2: Core gain scheduling data flow.
 * L6: Canonical example with inverted pendulum.
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "gain_schedule.h"
#include "linearization.h"
#include "matrix_utils.h"

static void pendulum_dyn(const double *x, const double *u,
                         double *dx, void *ud) {
    (void)ud;
    double g = 9.81, l = 1.0, m = 1.0;
    dx[0] = x[1];
    dx[1] = (g/l)*sin(x[0]) + u[0]/(m*l*l);
}

int main(void) {
    printf("=== Example 1: Basic Gain Scheduling Pipeline ===\n\n");

    /* Define 5 operating points along theta (angle) from -0.5 to 0.5 rad */
    #define NP 5
    double theta_vals[NP] = {-0.5, -0.25, 0.0, 0.25, 0.5};

    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);

    /* Step 1: Linearize and design controllers at each operating point */
    nonlinear_system_t plant;
    plant.nx = 2; plant.nu = 1; plant.ny = 1;
    plant.f = pendulum_dyn; plant.h = NULL; plant.user_data = NULL;

    for (int i = 0; i < NP; i++) {
        /* Find equilibrium at this theta */
        double u_eq_val = -9.81 * sin(theta_vals[i]);
        double u_fixed[] = {u_eq_val};
        double x_guess[] = {theta_vals[i], 0.0};
        double x_eq[2];
        find_equilibrium_newton(&plant, x_guess, u_fixed, 1e-6, 50, x_eq);

        /* Linearize at equilibrium */
        linearization_result_t lin;
        linearize_at_point(&plant, x_eq, u_fixed, 1e-4, &lin);

        /* Use pole placement heuristic for simplicity */
        double K[2];
        K[0] = 10.0 + 5.0*fabs(theta_vals[i]);
        K[1] = 4.0;

        /* Build operating point */
        gs_operating_point_t op;
        memset(&op, 0, sizeof(op));
        op.nx = 2; op.nu = 1; op.ny = 1; op.ntheta = 1;
        op.theta[0] = theta_vals[i];
        mat_copy(x_eq, op.x_eq, 2, 1);
        mat_copy(u_fixed, op.u_eq, 1, 1);
        mat_copy(lin.A, op.A, 2, 2);
        mat_copy(lin.B, op.B, 2, 1);
        mat_copy(K, op.K, 1, 2);
        gs_add_operating_point(&gs, &op);
    }

    printf("Schedule: %d operating points\n", gs.n_points);
    printf("Num points: %d\n", gs.n_points);

    /* Step 2: Simulate closed loop with scheduling */
    double x[2] = {0.3, 0.0};  /* start at 0.3 rad */
    double dt = 0.01;
    printf("\nSimulation (30 steps):\n");
    printf("%8s %10s %10s %10s\n", "Step", "theta", "omega", "torque");
    for (int step = 0; step < 30; step++) {
        double theta_now = x[0];
        /* Schedule controller at current theta */
        gs_schedule_result_t sched;
        gs_schedule(&gs, &theta_now, 1, &sched);
        double u[1];
        gs_compute_control(&sched, x, u);
        /* Simulate one step with Euler */
        double dx[2];
        pendulum_dyn(x, u, dx, NULL);
        x[0] += dt * dx[0];
        x[1] += dt * dx[1];
        printf("%8d %10.4f %10.4f %10.4f\n", step, x[0], x[1], u[0]);
    }

    /* Validate */
    int val = gs_validate(&gs);
    printf("\nValidation: %s\n", (val == 0) ? "ALL STABLE" : "UNSTABLE FOUND");

    gs_free(&gs);
    return 0;
}
