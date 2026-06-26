/**
 * @file example_sliding_mode_abs.c
 * @brief Example: Sliding Mode ES for ABS slip optimization
 *
 * Demonstrates sliding mode extremum seeking applied to the anti-lock
 * braking system (ABS) problem: find the wheel slip ratio lambda that
 * maximizes tire-road friction, without knowing road conditions.
 *
 * The sliding mode controller drives the system to the sliding surface
 * s = dmu/d_lambda = 0 (i.e., the peak of the friction curve), using
 * finite-time convergence via switching control.
 *
 * Knowledge: L5 Sliding mode ES, L7 ABS application, L8 Chattering reduction.
 */

#include "sliding_mode_es.h"
#include "discrete_es.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Sliding Mode ES: ABS Slip Optimization ===\n\n");

    /* Three road conditions: dry asphalt, wet asphalt, ice */
    const char *road_names[] = {"Dry Asphalt", "Wet Asphalt", "Ice"};
    double road_params[3][4] = {
        {1.0,  20.0, -6.0, 1.0},    /* dry: peak at lambda?0.18 */
        {0.6,  12.0, -4.0, 1.0},    /* wet: peak at lambda?0.15 */
        {0.15,  8.0, -3.0, 0.8}     /* ice: peak at lambda?0.10 */
    };

    es_sm_config_t cfg;
    es_sm_config_init(&cfg, 2.0, 30.0, 0.0005);
    cfg.pert_amplitude = 0.01;
    cfg.boundary_layer = 0.05;
    cfg.mode = ES_MODE_MINIMIZE; /* minimize negative friction = maximize friction */

    for (int road = 0; road < 3; road++) {
        printf("--- Road: %s ---\n", road_names[road]);
        printf("Friction model: mu = %.2f * lambda / (%.0f*lambda^2 - %.0f*lambda + %.1f)\n\n",
               road_params[road][0], road_params[road][1],
               -road_params[road][2], road_params[road][3]);

        es_sliding_mode_controller_t *ctrl = es_sm_create(&cfg);
        /* Start with 0 slip (no braking) and find optimal slip */
        ctrl->theta = 0.05;
        ctrl->k_switch = 2.0;

        double final_cost = es_sm_run(ctrl, 1.5, es_cost_abs_slip, road_params[road]);

        /* Reconstruct friction from cost: mu = -J(lambda) */
        double mu_opt = -final_cost;
        double lambda_opt = ctrl->theta;

        printf("  Optimal slip:   lambda* = %.4f\n", lambda_opt);
        printf("  Max friction:   mu*     = %.4f\n", mu_opt);
        printf("  Gradient at end: dJ/d_lambda = %.6f\n", ctrl->cost_derivative);
        printf("  Status: %s\n\n",
               ctrl->status == ES_CONVERGED ? "CONVERGED" : "CONVERGING");

        es_sm_destroy(ctrl);
    }

    printf("=== Summary: ES adapts to unknown road conditions ===\n");
    printf("The optimal slip ratio varies with road surface.\n");
    printf("ES finds the peak friction point without road model.\n");
    return 0;
}
