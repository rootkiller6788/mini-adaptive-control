/**
 * example_first_order.c - First-order MRAC tracking demonstration (L6)
 *
 * Problem: Track a square-wave reference using MRAC for a first-order plant.
 *
 * Plant:      G_p(s) = 2 / (s + 1)        (unknown to controller)
 * Reference:  G_m(s) = 3 / (s + 3)        (desired behavior)
 * Control:    u = -K_hat * x_p + L_hat * r  (adaptive state feedback)
 * Adaptation: Lyapunov-based with sigma-modification
 *
 * This demonstrates the core MRAC loop: the plant output converges to
 * the reference model output despite unknown plant parameters.
 *
 * Reference:
 *   - Astrom & Wittenmark (2013), "Adaptive Control", Ch 5.4
 *   - Slotine & Li (1991), "Applied Nonlinear Control", Ch 8.3
 *   - MIT course 6.245: Multivariable Control Systems - Lecture 18
 *   - Stanford AA271A: Adaptive Control - MRAC Design Example
 */

#include "mrac_core.h"
#include "mrac_reference_model.h"
#include "mrac_adaptation_laws.h"
#include "mrac_lyapunov.h"
#include "mrac_error_model.h"
#include "mrac_robust.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== First-Order MRAC Tracking Demonstration ===\n");
    printf("Plant:     dx_p/dt = -x_p + 2*u\n");
    printf("Reference: dx_m/dt = -3*x_m + 3*r\n");
    printf("Adaptation: Lyapunov-based with sigma-modification\n\n");

    /* Create MRAC system (n=1, m=1, p=1) */
    mrac_system_t* sys = mrac_system_alloc(1, 1, 1);
    if (!sys) { printf("Allocation failed\n"); return 1; }

    /* Setup reference model: first-order, omega_n = 3 rad/s */
    mrac_ref_create_first_order(sys->ref_model, 3.0);

    /* Setup plant: A_p = -1, B_p = 2 (unknown to controller) */
    sys->plant->A_p[0] = -1.0;
    sys->plant->B_p[0] = 2.0;
    sys->plant->C_p[0] = 1.0;

    /* Configure adaptation */
    sys->config->gamma = 5.0;
    sys->config->sigma = 0.01;
    sys->config->dt = 0.001;
    sys->config->robust_type = MRAC_ROBUST_SIGMA_MOD;
    sys->config->adapt_type = MRAC_ADAPT_LYAPUNOV;

    /* Simulation parameters */
    double t_final = 10.0;
    int n_steps = (int)(t_final / sys->config->dt);
    int print_interval = n_steps / 100;
    if (print_interval < 1) print_interval = 1;

    printf("Time(s)   x_p      x_m      e        K_hat    L_hat    u\n");
    printf("--------  -------  -------  -------  -------  -------  -------\n");

    for (int k = 0; k <= n_steps; k++) {
        /* Square wave reference: amplitude 1, period 4s */
        double r = (sin(2.0 * 3.14159 * sys->t / 4.0) > 0.0) ? 1.0 : -1.0;

        /* Execute one MRAC iteration */
        mrac_system_step(sys, r);

        /* Print every print_interval steps */
        if (k % print_interval == 0) {
            printf("%8.3f  %7.4f  %7.4f  %7.4f  %7.4f  %7.4f  %7.4f\n",
                   sys->t,
                   sys->plant->x_p[0],
                   sys->ref_model->x_m[0],
                   sys->error->e_state[0],
                   sys->control_law->K_hat[0],
                   sys->control_law->L_hat[0],
                   sys->control_law->u[0]);
        }
    }

    /* Final performance summary */
    printf("\n=== Performance Summary ===\n");
    printf("Final tracking error:     %e\n", sys->error->e_state[0]);
    printf("Final K_hat:              %f\n", sys->control_law->K_hat[0]);
    printf("Final L_hat:              %f\n", sys->control_law->L_hat[0]);
    printf("Total steps:              %llu\n",
           (unsigned long long)sys->step_count);

    /* Compute analytical matching gains */
    double K_star = -(sys->ref_model->A_m[0] - sys->plant->A_p[0])
                     / sys->plant->B_p[0];
    double L_star = sys->ref_model->B_m[0] / sys->plant->B_p[0];
    printf("\nTrue matching gains:\n");
    printf("  K* = %f  (K_hat error = %e)\n", K_star,
           fabs(sys->control_law->K_hat[0] - K_star));
    printf("  L* = %f  (L_hat error = %e)\n", L_star,
           fabs(sys->control_law->L_hat[0] - L_star));

    mrac_system_free(sys);
    printf("\nDemonstration complete.\n");
    return 0;
}
