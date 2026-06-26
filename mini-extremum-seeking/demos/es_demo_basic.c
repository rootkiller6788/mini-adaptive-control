/**
 * @file es_demo_basic.c
 * @brief Demo: Visualize ES convergence on quadratic cost with different gains
 *
 * Prints CSV-compatible output for plotting theta_hat(t) and cost(t).
 * Pipe stdout to a .csv file for analysis in Python/MATLAB/Excel.
 */

#include "classical_es.h"
#include <stdio.h>
#include <math.h>

static double cost_fn(double theta, void *data) {
    double opt = *(double*)data;
    double d = theta - opt;
    return d * d;
}

int main(void)
{
    double theta_opt = 4.0;
    double gains[] = {1.0, 5.0, 20.0};
    int n_gains = 3;

    printf("# ES Convergence Demo: Quadratic J=(theta-%.0f)^2\n", theta_opt);
    printf("# Columns: time, theta_hat_g1, cost_g1, theta_hat_g5, cost_g5, theta_hat_g20, cost_g20\n");

    /* Create controllers for each gain */
    es_classical_config_t cfg;
    es_controller_t *ctrls[3];

    for (int g = 0; g < n_gains; g++) {
        es_classical_config_init(&cfg, 10.0, 0.001);
        cfg.dither_amplitude = 0.05;
        cfg.adapt_gain = gains[g];
        ctrls[g] = es_classical_create(&cfg);
        ctrls[g]->theta_hat = -2.0;
        es_set_cost_function(ctrls[g], cost_fn, &theta_opt);
    }

    double T = 5.0;
    long steps = (long)(T / 0.001);
    long print_every = 50;

    for (long i = 0; i < steps; i++) {
        for (int g = 0; g < n_gains; g++) {
            es_step(ctrls[g]);
        }
        if (i % print_every == 0) {
            printf("%.3f", ctrls[0]->t);
            for (int g = 0; g < n_gains; g++) {
                printf(", %.6f, %.8f", ctrls[g]->theta_hat, ctrls[g]->cost);
            }
            printf("\n");
        }
    }

    for (int g = 0; g < n_gains; g++) {
        es_classical_destroy(ctrls[g]);
    }
    return 0;
}
