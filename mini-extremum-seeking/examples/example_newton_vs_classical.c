/**
 * @file example_newton_vs_classical.c
 * @brief Example: Newton ES vs Classical ES on a quartic (flat-bottomed) cost
 *
 * Compares convergence speed of classical ES and Newton ES on the quartic
 * cost function J(theta) = (theta - theta_opt)^4.
 *
 * The quartic has vanishing gradient AND curvature near the minimum,
 * making classical ES (gradient-based) extremely slow. Newton ES compensates
 * with Hessian estimation, achieving curvature-independent convergence.
 *
 * Knowledge: L5 Newton ES, L3 Hessian estimation, L4 Convergence rate comparison.
 */

#include "classical_es.h"
#include "newton_es.h"
#include "discrete_es.h"
#include <stdio.h>
#include <math.h>

static double quartic_cost(double theta, void *data) {
    double opt = data ? *(double*)data : 0.0;
    double diff = theta - opt;
    return diff * diff * diff * diff;
}

int main(void)
{
    double theta_opt = 3.0;
    double theta0    = 0.0;  /* Start 3 units from optimum */
    double total_time = 8.0;
    double dt = 0.001;

    printf("=== Newton ES vs Classical ES: Quartic Cost ===\n");
    printf("J(theta) = (theta - %.0f)^4  (flat-bottomed)\n", theta_opt);
    printf("Starting at theta0 = %.0f, J(%.0f) = %.0f\n",
           theta0, theta0, quartic_cost(theta0, &theta_opt));
    printf("Simulation time: %.0f seconds\n\n", total_time);

    /* ---- Classical ES ---- */
    printf("--- Classical ES ---\n");
    es_classical_config_t cfg_c;
    es_classical_config_init(&cfg_c, 10.0, dt);
    cfg_c.dither_amplitude = 0.05;
    cfg_c.adapt_gain = 1.0; /* k < omega/3 for time-scale separation */

    es_controller_t *ctrl_c = es_classical_create(&cfg_c);
    ctrl_c->theta_hat = theta0;
    es_set_cost_function(ctrl_c, es_cost_quartic, &theta_opt);

    printf("Time(s)   theta_hat   Cost\n");
    printf("-------   ---------   ---------\n");

    long steps = (long)(total_time / dt);
    long log_interval = (long)(0.5 / dt); /* Log every 0.5s */

    for (long i = 0; i < steps; i++) {
        es_step(ctrl_c);
        if ((i + 1) % log_interval == 0) {
            printf("%-9.3f  %-10.6f  %-.8f\n",
                   ctrl_c->t, ctrl_c->theta_hat, ctrl_c->cost);
        }
    }
    printf("Classical final: theta_hat=%.6f, J=%.8f\n\n",
           ctrl_c->theta_hat, ctrl_c->cost);
    es_classical_destroy(ctrl_c);

    /* ---- Newton ES ---- */
    printf("--- Newton ES ---\n");
    es_newton_config_t cfg_n;
    es_newton_config_init(&cfg_n, 10.0, dt);
    cfg_n.dither_amplitude = 0.05;
    cfg_n.adapt_gain = 1.0; /* k < omega/3 for time-scale separation */
    cfg_n.excitation_amp = 0.05;
    cfg_n.excitation_freq = 10.0; /* Match perturbation freq for Hessian demod at 2*omega */

    es_newton_controller_t *ctrl_n = es_newton_create(&cfg_n);
    ctrl_n->base.theta_hat = theta0;
    es_set_cost_function(&ctrl_n->base, es_cost_quartic, &theta_opt);

    printf("Time(s)   theta_hat   Hessian    Cost\n");
    printf("-------   ---------   --------   ---------\n");

    for (long i = 0; i < steps; i++) {
        es_newton_step(ctrl_n);
        if ((i + 1) % log_interval == 0) {
            printf("%-9.3f  %-10.6f  %-8.4f  %-.8f\n",
                   ctrl_n->base.t, ctrl_n->base.theta_hat,
                   ctrl_n->hessian.H, ctrl_n->base.cost);
        }
    }
    printf("Newton final: theta_hat=%.6f, J=%.8f, H_est=%.4f\n",
           ctrl_n->base.theta_hat, ctrl_n->base.cost, ctrl_n->hessian.H);
    es_newton_destroy(ctrl_n);

    printf("\n=== Conclusion ===\n");
    printf("Newton ES converges faster on flat-bottomed functions\n");
    printf("because it compensates for vanishing curvature via H^{-1}.\n");
    return 0;
}
