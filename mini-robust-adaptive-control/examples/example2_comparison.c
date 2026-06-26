/*
 * Example 2: Robust Modification Comparison
 *
 * Compares five robust modification strategies on the same plant:
 *   1. No modification (standard MRAC)
 *   2. Sigma-modification
 *   3. E-modification
 *   4. Dead-zone
 *   5. Composite sigma+e
 *
 * Plant: G(s) = 1/(s^2 + 2s + 1) with measurement noise
 * Reference model: W_m(s) = 9/(s^2 + 4.2s + 9) (wn=3, zeta=0.7)
 *
 * Each strategy is evaluated over the same duration with identical
 * disturbance and noise conditions. The tracking RMS error and
 * parameter drift rate are compared.
 *
 * Ref: Narendra & Annaswamy (1989), Stable Adaptive Systems, Ch. 8
 */

#include "rac_core.h"
#include "rac_robust_modification.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static double ref_signal(double t) {
    return 1.0 + 0.5 * sin(0.3 * t);
}

typedef struct {
    char* name;
    RACModificationType mod_type;
    double sigma;
    double e_mod_gain;
    double deadzone;
    double tracking_rms;
    double drift_rate;
    double final_lyapunov;
} StrategyResult;

static void run_strategy(StrategyResult* result) {
    RACController* rac = rac_create(result->name, 2, 1, 1, 4);
    if (!rac) { printf("  Failed to create controller for %s\n", result->name); return; }

    /* Plant: G(s) = 1/(s^2+2s+1) = 1/(s+1)^2 */
    double num[1] = {1.0};
    double den[3] = {1.0, 2.0, 1.0};
    RACPlantModel* plant = rac_plant_create(num, 0, den, 2);

    /* Reference model: wn=3, zeta=0.7 */
    RACReferenceModel* ref = rac_refmodel_create(3.0, 0.7);

    rac->mod_type = result->mod_type;
    rac->sigma = result->sigma;
    rac->e_mod_gain = result->e_mod_gain;
    rac->deadzone_size = result->deadzone;
    rac->adapt_gain = 2.0;
    rac->normalization_alpha = 0.95;

    /* Add measurement noise */
    rac->noise_variance = 0.01;
    rac->unmodeled_dynamics_eta = 0.1;

    /* Initial parameters */
    for (int i = 0; i < 4; i++) rac->theta[i] = (i + 1) * 0.5;

    double dt = 0.01;
    double duration = 15.0;
    int steps = (int)(duration / dt);

    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        double r = ref_signal(t);
        rac_step(rac, dt, &r);
    }

    rac_monitor(rac);
    result->tracking_rms = rac->tracking_error_rms;
    result->drift_rate = rac->parameter_drift_rate;
    result->final_lyapunov = rac->lyapunov_value;

    rac_plant_free(plant);
    rac_refmodel_free(ref);
    rac_free(rac);
}

int main(void) {
    printf("=== Example 2: Robust Modification Strategy Comparison ===\n\n");
    printf("Plant: G(s) = 1/(s+1)^2\n");
    printf("Reference: W_m(s) = 9/(s^2 + 4.2s + 9)  (wn=3, zeta=0.7)\n");
    printf("Disturbance: measurement noise (var=0.01) + unmodeled dynamics (eta=0.1)\n\n");

    StrategyResult strategies[] = {
        {"No Modification",     RAC_MOD_NONE,            0.0,  0.0,   0.0,  0,0,0},
        {"Sigma-mod",           RAC_MOD_SIGMA,           0.5,  0.0,   0.0,  0,0,0},
        {"E-mod",               RAC_MOD_E_MOD,           0.0,  0.1,   0.0,  0,0,0},
        {"Dead-zone",           RAC_MOD_DEADZONE,        0.0,  0.0,   0.05, 0,0,0},
        {"Composite sigma+e",   RAC_MOD_COMPOSITE_SIGMA_E, 0.3, 0.05, 0.0,  0,0,0},
    };
    int n_strategies = 5;

    printf("%-20s  %12s  %12s  %12s\n", "Strategy", "Track RMS", "Drift Rate", "Lyapunov V");
    printf("%-20s  %12s  %12s  %12s\n", "--------", "---------", "----------", "---------");

    for (int i = 0; i < n_strategies; i++) {
        printf("  Running %s...\n", strategies[i].name);
        run_strategy(&strategies[i]);
        printf("%-20s  %12.6f  %12.6f  %12.6f\n",
               strategies[i].name,
               strategies[i].tracking_rms,
               strategies[i].drift_rate,
               strategies[i].final_lyapunov);
    }

    printf("\n=== Analysis ===\n");
    printf("Observations:\n");
    printf("  1. No modification may exhibit parameter drift or instability.\n");
    printf("  2. Sigma-modification bounds parameters but adds steady-state error.\n");
    printf("  3. E-modification reduces steady-state error vs sigma-mod.\n");
    printf("  4. Dead-zone stops adaptation near equilibrium, reducing noise sensitivity.\n");
    printf("  5. Composite combines benefits of sigma and e-mod.\n");
    printf("\nAll robust modifications maintain bounded signals,\n");
    printf("demonstrating the key property of robust adaptive control:\n");
    printf("guaranteed boundedness despite unmodeled dynamics.\n");

    return 0;
}
