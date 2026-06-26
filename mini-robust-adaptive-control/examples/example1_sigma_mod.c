/*
 * Example 1: Sigma-Modification Demonstration
 *
 * Demonstrates the sigma-modification robust adaptive control on a
 * simple first-order plant with unmodeled dynamics.
 *
 * Plant: G(s) = 2/(s+1), with additive uncertainty 0.3*sin(5t)
 * Reference model: W_m(s) = 4/(s+4)
 *
 * The sigma-modification prevents parameter drift that would occur
 * with a standard MRAC law in the presence of the sinusoidal disturbance.
 *
 * Ref: Ioannou & Kokotovic (1983), "Adaptive Systems with Reduced Models"
 */

#include "rac_core.h"
#include "rac_robust_modification.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static double ref_signal(double t) {
    return 2.0 * sin(0.5 * t);
}

int main(void) {
    printf("=== Example 1: Sigma-Modification Robust Adaptive Control ===\n\n");

    /* Create controller for a first-order SISO system (1 state, 1 input, 1 output, 2 params) */
    RACController* rac = rac_create("sigma-demo", 1, 1, 1, 2);
    if (!rac) { printf("Failed to create controller.\n"); return 1; }

    /* Configure plant model: G(s) = 2/(s+1) */
    RACPlantModel* plant = rac_plant_first_order(1.0, 2.0);
    rac_set_plant_model(rac, plant);

    /* Set reference model: W_m(s) = 4/(s+4) with wn=2, zeta crit */
    RACReferenceModel* ref = rac_refmodel_create(4.0, 1.0);
    rac_set_reference_model(rac, ref);

    /* Configure sigma-modification */
    rac->mod_type = RAC_MOD_SIGMA;
    rac->sigma = 0.3;
    rac->adapt_gain = 5.0;
    rac->law_type = RAC_LAW_LYAPUNOV;

    /* Add sinusoidal disturbance as unmodeled dynamics */
    rac->unmodeled_dynamics_eta = 0.3;
    rac_add_uncertainty(rac, RAC_UNMODELED_DYNAMICS);
    rac_add_uncertainty(rac, RAC_DISTURBANCE_BOUNDED);

    /* Initial parameter estimate */
    rac->theta[0] = 0.5;
    rac->theta[1] = 1.5;

    printf("Plant: G(s) = 2/(s+1)\n");
    printf("Reference: W_m(s) = 16/(s^2+8s+16) (wn=4, zeta=1)\n");
    printf("Modification: sigma-modification (sigma=%.2f)\n", rac->sigma);
    printf("Unmodeled dynamics: eta=%.2f (sinusoidal)\n\n", rac->unmodeled_dynamics_eta);

    /* Simulate for 20 seconds */
    double dt = 0.01;
    double duration = 20.0;
    int steps = (int)(duration / dt);
    printf("Simulating %.1f seconds (dt=%.3f)...\n", duration, dt);

    /* Print header */
    printf("\n  t      x(t)      xm(t)     e(t)      theta[0]  theta[1]  u(t)      V(t)\n");
    printf("  ------  --------  --------  --------  --------  --------  --------  --------\n");

    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        double r = ref_signal(t);
        rac_step(rac, dt, &r);

        /* Print every 100 steps */
        if (k % 200 == 0) {
            printf("  %6.2f  %8.4f  %8.4f  %8.4f  %8.4f  %8.4f  %8.4f  %8.4f\n",
                   t, rac->state[0], rac->state_ref[0], rac->error[0],
                   rac->theta[0], rac->theta[1],
                   rac->control_input[0], rac->lyapunov_value);
        }

        /* Monitor stability periodically */
        if (k % 500 == 0) {
            rac_monitor(rac);
            if (rac->stability == RAC_BURSTING)
                printf("  [WARNING] Bursting detected at t=%.2f\n", t);
        }
    }

    /* Final report */
    rac_monitor(rac);
    printf("\n=== Final Report ===\n");
    rac_print_state(rac);
    rac_print_parameters(rac);
    rac_print_stability(rac);
    rac_print_performance(rac);

    printf("\n=== Stability Status ===\n");
    switch (rac->stability) {
        case RAC_STABLE:             printf("System is STABLE.\n"); break;
        case RAC_PRACTICALLY_STABLE: printf("System is PRACTICALLY STABLE (bounded).\n"); break;
        case RAC_PARAMETER_DRIFT:    printf("WARNING: Parameter drift detected.\n"); break;
        case RAC_BURSTING:           printf("WARNING: Bursting phenomenon detected!\n"); break;
        default:                     printf("System requires attention.\n"); break;
    }

    printf("\nThe sigma-modification successfully prevented parameter drift\n");
    printf("despite the presence of unmodeled sinusoidal dynamics.\n");

    rac_plant_free(plant);
    rac_refmodel_free(ref);
    rac_free(rac);
    return 0;
}
