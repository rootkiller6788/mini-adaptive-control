/* example_mimo_control.c -- MIMO Adaptive Control Demo
 * Demonstrates: state-space creation, controllability check,
 * RGA analysis, adaptive controller setup and simulation. */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"

int main(void) {
    printf("=== MIMO Adaptive Control Example ===\n\n");

    /* Create a 2x2 MIMO plant */
    MimoStateSpace* plant = mimo_ss_create(2, 2, 2, false, 0.01);
    assert(plant);

    /* Set state matrix A = [-1 0; 0 -2] (stable) */
    double A_data[4] = {-1.0, 0.0, 0.0, -2.0};
    mimo_ss_set_A(plant, A_data);

    /* Set input matrix B = [1 0; 0 1] */
    double B_data[4] = {1.0, 0.0, 0.0, 1.0};
    mimo_ss_set_B(plant, B_data);

    /* Set output matrix C = [1 0; 0 1] */
    double C_data[4] = {1.0, 0.0, 0.0, 1.0};
    mimo_ss_set_C(plant, C_data);

    /* Set feedthrough matrix D = [2 0.5; 0.3 3] (coupled) */
    double D_data[4] = {2.0, 0.5, 0.3, 3.0};
    mimo_ss_set_D(plant, D_data);

    printf("Plant created: %d states, %d inputs, %d outputs\n", plant->n, plant->m, plant->p);

    /* Controllability check */
    bool ctrl = mimo_ss_is_controllable(plant);
    printf("Controllable: %s\n", ctrl ? "YES" : "NO");

    /* Observability check */
    bool obs = mimo_ss_is_observable(plant);
    printf("Observable:  %s\n", obs ? "YES" : "NO");

    /* Stability check */
    bool stable = mimo_is_hurwitz(plant->A, plant->n);
    printf("Stable (Hurwitz): %s\n", stable ? "YES" : "NO");

    /* RGA Analysis */
    MimoRGA* rga = mimo_rga_compute(plant);
    if (rga) {
        printf("\nRelative Gain Array:\n");
        mimo_rga_print(rga);
        MimoCouplingClass cc = mimo_classify_coupling(rga);
        printf("Coupling class: %d (0=none, 1=weak, 2=mod, 3=strong, 4=singular)\n", cc);

        double NI = mimo_niederlinski_index(plant);
        printf("Niederlinski Index: %.4f %s\n", NI, NI > 0 ? "(stable pairing possible)" : "(UNSTABLE!)");
        mimo_rga_free(rga);
    }

    /* Adaptive Controller Setup */
    MimoAdaptiveControl* ac = mimo_ac_create(2, 2, 2);
    assert(ac);
    mimo_ac_init(ac, MIMO_STRATEGY_DIRECT_MRAC, MIMO_EST_RLS, MIMO_ROBUST_SIGMA);
    mimo_ac_set_reference_model(ac, 5.0);

    printf("\nAdaptive Controller created:\n");
    mimo_ac_print(ac);

    /* Simulate with step reference */
    double ref_seq[20] = {
        1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 1.0, 0.5,
        1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 1.0, 0.5, 1.0, 0.5
    };
    mimo_ac_simulate(ac, ref_seq, 10, 0.01);

    printf("\nAfter simulation:\n");
    mimo_ac_print(ac);
    printf("Output y = [%.4f, %.4f]\n", plant->y[0], plant->y[1]);

    mimo_ac_free(ac);
    mimo_ss_free(plant);
    printf("\nExample complete.\n");
    return 0;
}
