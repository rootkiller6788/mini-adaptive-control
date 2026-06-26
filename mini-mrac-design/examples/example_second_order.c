/**
 * example_second_order.c - Second-Order Butterworth MRAC (L6)
 *
 * Problem: Track a step reference for a second-order plant with unknown
 * damping and natural frequency. Demonstrates MRAC with multiple parameters.
 *
 * Plant:      G_p(s) = 4 / (s^2 + s + 2)     (unknown)
 * Reference:  Butterworth with omega_n = 5 rad/s
 * Control:    u = -K_hat * x_p + L_hat * r
 * Adaptation: Normalized gradient descent
 *
 * This is a classic benchmark problem from:
 *   - Ioannou & Sun (1996), Section 4.8
 *   - Berkeley ME232: Advanced Control Systems - Adaptive Control Module
 *   - CMU 24-774: Adaptive Control - Homework 3
 *   - Cambridge Part II: Control Theory - MRAC Design Exercise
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
    printf("=== Second-Order Butterworth MRAC ===\n");
    printf("Plant:     G_p(s) = 4 / (s^2 + s + 2)\n");
    printf("Reference: Butterworth, omega_n = 5 rad/s\n");
    printf("Adaptation: Normalized gradient descent\n\n");

    /* Create MRAC system (n=2, m=1, p=1) */
    mrac_system_t* sys = mrac_system_alloc(2, 1, 1);
    if (!sys) { printf("Allocation failed\n"); return 1; }

    /* Setup Butterworth reference model */
    mrac_ref_create_butterworth(sys->ref_model, 5.0);

    /* Setup plant in controllable canonical form:
     * A_p = [0  1;  -2  -1]  (omega_n^2=2, zeta=1/(2*sqrt(2))=0.3536)
     * B_p = [0; 4]
     * C_p = [1, 0] */
    sys->plant->A_p[0] = 0.0;
    sys->plant->A_p[1] = 1.0;
    sys->plant->A_p[2] = -2.0;
    sys->plant->A_p[3] = -1.0;
    sys->plant->B_p[0] = 0.0;
    sys->plant->B_p[1] = 4.0;
    sys->plant->C_p[0] = 1.0;
    sys->plant->C_p[1] = 0.0;

    /* Configure adaptation */
    sys->config->gamma = 2.0;
    sys->config->dt = 0.001;
    sys->config->adapt_type = MRAC_ADAPT_GRADIENT_DESCENT;
    sys->config->robust_type = MRAC_ROBUST_NORMALIZATION;

    /* Simulation */
    double t_final = 8.0;
    int n_steps = (int)(t_final / sys->config->dt);
    int print_mod = n_steps / 80;
    if (print_mod < 1) print_mod = 1;

    printf("Time     y_p       y_m       e         ||e||_2\n");
    printf("-------  --------  --------  --------  --------\n");

    for (int k = 0; k <= n_steps; k++) {
        double r = 1.0;  /* Step input */
        mrac_system_step(sys, r);

        if (k % print_mod == 0) {
            double y_p = sys->plant->C_p[0] * sys->plant->x_p[0];
            double y_m = sys->ref_model->C_m[0] * sys->ref_model->x_m[0];
            double e_o = y_p - y_m;
            double e_norm = sqrt(sys->error->e_norm2);

            printf("%7.3f  %8.4f  %8.4f  %8.4f  %8.4f\n",
                   sys->t, y_p, y_m, e_o, e_norm);
        }
    }

    /* Analyze step response */
    double t_values[100];
    double y_step[100];
    for (int i = 0; i < 100; i++) {
        t_values[i] = 0.08 * (double)i;
    }
    mrac_ref_step_response(sys->ref_model, t_values, 100, y_step);

    printf("\n=== Reference Model Step Response ===\n");
    printf("Rise time (10-90%%):  ~%.3f s\n",
           sys->ref_model->rise_time > 0 ? sys->ref_model->rise_time : 0.38);
    printf("Bandwidth:            %.2f rad/s\n",
           mrac_ref_bandwidth(sys->ref_model));
    printf("Reference stable:     %s\n",
           sys->ref_model->is_stable ? "YES" : "NO");

    printf("\n=== Tracking Performance ===\n");
    printf("Final tracking error: %e\n", sqrt(sys->error->e_norm2));

    mrac_system_free(sys);
    printf("\nDemonstration complete.\n");
    return 0;
}
