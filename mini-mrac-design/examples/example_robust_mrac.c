/**
 * example_robust_mrac.c - Robust MRAC under Disturbances (L7/L8)
 *
 * Problem: Track a sine reference with measurement noise and unmodeled
 * dynamics. Compares sigma-modification, e-modification, and dead-zone.
 *
 * This demonstrates robust adaptive control for real-world scenarios
 * (aerospace, robotics, process control) where disturbances and noise
 * would cause parameter drift in standard MRAC.
 *
 * Reference:
 *   - Ioannou & Sun (1996), "Robust Adaptive Control", Ch 8
 *   - Ioannou & Kokotovic (1983), "Adaptive Systems with Reduced Models"
 *   - Caltech CDS110: Robust Adaptive Control Lecture
 *   - ETH 263-4650: Advanced Topics in Control - Robustness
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

/** Simple PRNG for reproducible noise */
static double lcg_random(unsigned int* seed) {
    *seed = *seed * 1103515245u + 12345u;
    return (double)(*seed % 10000u) / 10000.0;
}

/** Simulate one strategy and return final tracking error */
static double run_strategy(mrac_robust_type_t robust_type,
                            const char* name,
                            unsigned int noise_seed) {
    printf("\n--- %s ---\n", name);

    mrac_system_t* sys = mrac_system_alloc(1, 1, 1);
    if (!sys) return -1.0;

    /* Reference model */
    mrac_ref_create_first_order(sys->ref_model, 3.0);

    /* Plant */
    sys->plant->A_p[0] = -1.0;
    sys->plant->B_p[0] = 2.0;
    sys->plant->C_p[0] = 1.0;

    /* Configuration */
    sys->config->gamma = 3.0;
    sys->config->sigma = 0.05;
    sys->config->deadzone = 0.02;
    sys->config->dt = 0.001;
    sys->config->robust_type = robust_type;
    sys->config->adapt_type = MRAC_ADAPT_LYAPUNOV;

    double t_final = 15.0;
    int n_steps = (int)(t_final / sys->config->dt);
    int print_mod = n_steps / 50;
    if (print_mod < 1) print_mod = 1;

    double max_param_drift = 0.0;
    double final_error = 0.0;
    unsigned int seed = noise_seed;

    printf("Time     e         K_hat     noise\n");
    printf("-------  --------  --------  --------\n");

    for (int k = 0; k <= n_steps; k++) {
        /* Sine reference with disturbance */
        double r = sin(0.5 * sys->t);

        /* Add measurement noise (0.02 std) */
        double noise = 0.02 * (lcg_random(&seed) - 0.5);

        /* Inject disturbance into plant state (simulate unmodeled dynamics) */
        sys->plant->x_p[0] += noise * 0.1;

        mrac_system_step(sys, r);

        double drift = fabs(sys->control_law->K_hat[0]);
        if (drift > max_param_drift) max_param_drift = drift;

        if (k % print_mod == 0) {
            printf("%7.3f  %8.4f  %8.4f  %8.4f\n",
                   sys->t, sys->error->e_state[0],
                   sys->control_law->K_hat[0], noise);
        }
    }

    final_error = fabs(sys->error->e_state[0]);

    printf("\n  Max parameter magnitude: %.4f\n", max_param_drift);
    printf("  Final tracking error:     %.6f\n", final_error);

    mrac_system_free(sys);
    return final_error;
}

int main(void) {
    printf("=== Robust MRAC Comparison ===\n");
    printf("Scenario: sine tracking with measurement noise + unmodeled dynamics\n");
    printf("Comparing 3 robust strategies with identical plant and noise.\n");

    /* Run all three strategies with the same noise sequence */
    double e_sigma  = run_strategy(MRAC_ROBUST_SIGMA_MOD,
                                    "Sigma-Modification", 42u);
    double e_emod   = run_strategy(MRAC_ROBUST_E_MOD,
                                    "E-Modification", 42u);
    double e_dz     = run_strategy(MRAC_ROBUST_DEADZONE,
                                    "Dead-Zone", 42u);

    printf("\n=== Comparison Summary (same noise seed) ===\n");
    printf("  Sigma-mod  final |e|: %.6f\n", e_sigma);
    printf("  E-mod      final |e|: %.6f\n", e_emod);
    printf("  Dead-zone  final |e|: %.6f\n", e_dz);

    /* Discuss results */
    printf("\n=== Analysis ===\n");
    printf("Sigma-modification: best parameter drift prevention with constant\n");
    printf("  leakage, but introduces steady-state bias proportional to sigma.\n");
    printf("E-modification: stronger damping during large errors, near-zero\n");
    printf("  leakage at small errors - best overall performance.\n");
    printf("Dead-zone: simplest approach, freezes adaptation within threshold,\n");
    printf("  but may not converge error below dead-zone width.\n");

    printf("\nRecommendation: Use hybrid sigma+e for production systems.\n");
    return 0;
}
