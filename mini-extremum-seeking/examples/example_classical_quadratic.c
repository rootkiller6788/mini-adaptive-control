/**
 * @file example_classical_quadratic.c
 * @brief Example: Classical ES finding the minimum of a quadratic cost function
 *
 * Demonstrates the fundamental extremum seeking loop:
 *   1. Perturb: theta = theta_hat + a*sin(omega*t)
 *   2. Measure: J = (theta - theta_opt)^2
 *   3. Demodulate: extract gradient estimate
 *   4. Update: move theta_hat toward the minimum
 *
 * Knowledge: L5 Classical ES algorithm, L4 Averaging theory in practice.
 */

#include "classical_es.h"
#include <stdio.h>
#include <math.h>

static double cost_quadratic(double theta, void *data) {
    double opt = *(double*)data;
    double diff = theta - opt;
    return diff * diff;
}

int main(void)
{
    printf("=== Classical ES: Quadratic Minimum Search ===\n\n");

    double theta_opt = 5.0;   /* True minimum we want to find */
    double theta0    = -2.0;  /* Starting guess (7 units from optimum) */

    printf("True minimum: theta* = %.2f\n", theta_opt);
    printf("Starting point: theta0 = %.2f\n", theta0);
    printf("Initial cost: J = %.4f\n\n", cost_quadratic(theta0, &theta_opt));

    /* Configure classical ES */
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.001);
    cfg.dither_amplitude = 0.05;
    cfg.adapt_gain = 1.0; /* k=1 < omega/3=3.33, satisfies time-scale separation */

    es_controller_t *ctrl = es_classical_create(&cfg);
    ctrl->theta_hat = theta0;
    es_set_cost_function(ctrl, cost_quadratic, &theta_opt);

    printf("ES configuration:\n");
    printf("  Dither frequency: %.1f rad/s\n", cfg.dither_frequency);
    printf("  Dither amplitude: %.3f\n", cfg.dither_amplitude);
    printf("  Adaptation gain:  %.1f\n", cfg.adapt_gain);
    printf("  Time step:        %.4f s\n\n", cfg.dt);

    printf("Iteration   Time(s)   theta_hat   Cost       Gradient Est.\n");
    printf("----------  --------  ----------  ---------  -------------\n");

    /* Run ES and log progress every 500 steps (~0.5s) */
    double total_time = 10.0;
    long total_steps = (long)(total_time / ctrl->dt);
    long log_interval = 500;

    for (long i = 0; i < total_steps; i++) {
        es_step(ctrl);

        if (i % log_interval == 0 && i > 0) {
            double grad_est = es_classical_gradient_estimate(ctrl);
            printf("%-10ld  %-8.3f  %-10.4f  %-9.6f  %-13.6f\n",
                   i, ctrl->t, ctrl->theta_hat, ctrl->cost, grad_est);
        }
    }

    /* Final state */
    double curvature = es_classical_curvature_estimate(ctrl);
    double residual = es_classical_residual_estimate(ctrl);

    printf("\n=== Final Results ===\n");
    printf("Estimated minimum: theta_hat = %.6f (true: %.2f)\n",
           ctrl->theta_hat, theta_opt);
    printf("Final cost: J = %.8f\n", ctrl->cost);
    printf("Curvature estimate: J'' = %.4f (true: 2.0)\n", curvature);
    printf("Residual distance: %.6f\n", residual);
    printf("Convergence status: %s\n",
           ctrl->status == ES_CONVERGED ? "CONVERGED" :
           ctrl->status == ES_CONVERGING ? "CONVERGING" : "OTHER");

    es_classical_destroy(ctrl);
    return 0;
}
