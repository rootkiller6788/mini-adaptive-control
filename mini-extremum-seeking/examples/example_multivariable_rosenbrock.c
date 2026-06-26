/**
 * @file example_multivariable_rosenbrock.c
 * @brief Example: Multi-variable ES optimizing the 2D Rosenbrock function
 *
 * The Rosenbrock function f(x,y) = (1-x)^2 + 100*(y-x^2)^2 has a narrow,
 * curved valley with a global minimum at (x,y)=(1,1). The steep walls
 * orthogonal to the valley floor create an ill-conditioned problem that
 * challenges gradient-based optimization.
 *
 * Multi-variable ES assigns distinct dither frequencies to x and y,
 * enabling independent gradient estimation for each parameter from a
 * single scalar cost measurement.
 *
 * Knowledge: L5 Multi-variable ES, L6 Rosenbrock benchmark, L2 Frequency multiplexing.
 */

#include "multivariable_es.h"
#include <stdio.h>
#include <math.h>

static double rosenbrock(const double *theta, int n, void *data)
{
    (void)data;
    if (n < 2) return 0.0;
    double x = theta[0], y = theta[1];
    double t1 = (1.0 - x);
    double t2 = (y - x * x);
    return t1 * t1 + 100.0 * t2 * t2;
}

int main(void)
{
    printf("=== Multi-variable ES: Rosenbrock Optimization ===\n\n");

    es_multivariable_config_t cfg;
    /* 2D optimization with base frequency 5 rad/s */
    es_multivariable_config_init(&cfg, 2, 5.0, 0.03, 0.5, 0.001);

    printf("Frequencies: x-channel = %.1f rad/s, y-channel = %.1f rad/s\n",
           cfg.dither_frequency[0], cfg.dither_frequency[1]);
    printf("Frequency check: %s\n\n",
           es_multivariable_check_frequencies(cfg.dither_frequency, 2)
           ? "PASS (no harmonics)" : "FAIL (harmonic conflict)");

    es_multivariable_controller_t *ctrl = es_multivariable_create(&cfg);

    /* Start far from optimum at (0,0): f(0,0)=1 */
    ctrl->theta_hat[0] = 0.0;
    ctrl->theta_hat[1] = 0.0;

    double initial_cost = rosenbrock(ctrl->theta_hat, 2, NULL);
    printf("Starting point:  (x,y) = (%.2f, %.2f), f = %.4f\n",
           0.0, 0.0, initial_cost);
    printf("True minimum:    (x,y) = (1.0, 1.0), f = 0.0\n\n");

    printf("Time(s)   x_hat      y_hat      Cost        Grad Norm\n");
    printf("-------   -------    -------    ---------   ---------\n");

    double total_time = 15.0;
    double dt = ctrl->dt;
    long steps = (long)(total_time / dt);
    long log_interval = (long)(0.5 / dt);

    for (long i = 0; i < steps; i++) {
        es_multivariable_step(ctrl);
        if ((i + 1) % log_interval == 0) {
            double grad_norm = es_multivariable_gradient_norm(ctrl);
            printf("%-9.3f  %-10.5f  %-10.5f  %-9.6f  %-9.6f\n",
                   ctrl->t, ctrl->theta_hat[0], ctrl->theta_hat[1],
                   ctrl->cost, grad_norm);
        }
    }

    double dist = sqrt((ctrl->theta_hat[0] - 1.0) * (ctrl->theta_hat[0] - 1.0)
                     + (ctrl->theta_hat[1] - 1.0) * (ctrl->theta_hat[1] - 1.0));

    printf("\n=== Final Results ===\n");
    printf("Estimated optimum: (%.6f, %.6f)\n",
           ctrl->theta_hat[0], ctrl->theta_hat[1]);
    printf("Distance to true:  %.6f\n", dist);
    printf("Final cost:        %.8f\n", ctrl->cost);
    printf("Convergence:       %s\n",
           ctrl->status == ES_CONVERGED ? "CONVERGED" : "CONVERGING");

    es_multivariable_destroy(ctrl);
    es_multivariable_config_free(&cfg);
    return 0;
}
