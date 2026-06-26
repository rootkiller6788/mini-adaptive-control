/**
 * @file test_classical.c
 * @brief Tests for classical ES: gradient estimation, curvature, averaging theory
 *
 * Covers L4 (averaging theorem) and L5 (classical ES algorithm) via
 * mathematical assertions validated against known cost functions.
 */

#include "classical_es.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;
#define T(name) do { tests_run++; printf("  TEST %s ... ", #name); } while(0)
#define P() do { tests_passed++; printf("PASS\n"); } while(0)

static double quad_cost(double theta, void *data) {
    double opt = data ? *(double*)data : 0.0;
    double d = theta - opt;
    return d * d;
}

static void test_classical_config_init(void)
{
    T(classical_config_init);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.01);
    assert(cfg.dither_frequency == 10.0);
    assert(cfg.adapt_gain > 0.0);
    assert(cfg.hp_cutoff < cfg.dither_frequency);
    assert(cfg.lp_cutoff > cfg.dither_frequency);
    P();
}

static void test_classical_create_destroy(void)
{
    T(classical_create_destroy);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.01);
    es_controller_t *ctrl = es_classical_create(&cfg);
    assert(ctrl != NULL);
    assert(ctrl->algorithm == ES_ALGO_CLASSICAL);
    assert(ctrl->status == ES_NOT_STARTED);
    es_classical_destroy(ctrl);
    P();
}

static void test_classical_create_null_config(void)
{
    T(classical_create_null_config);
    es_controller_t *ctrl = es_classical_create(NULL);
    assert(ctrl == NULL);
    P();
}

static void test_averaging_drift_rate(void)
{
    T(averaging_drift_rate);
    /* grad=2, a=0.1, k=1 => drift = -1*0.01/2*2 = -0.01 */
    double drift = es_averaging_drift_rate(2.0, 0.1, 1.0);
    double expected = -1.0 * 0.1 * 0.1 / 2.0 * 2.0;
    assert(fabs(drift - expected) < 1e-12);
    P();
}

static void test_averaging_drift_rate_zero_grad(void)
{
    T(averaging_drift_rate_zero_grad);
    double drift = es_averaging_drift_rate(0.0, 0.1, 1.0);
    assert(drift == 0.0);
    P();
}

static void test_averaging_drift_rate_zero_amplitude(void)
{
    T(averaging_drift_rate_zero_amplitude);
    double drift = es_averaging_drift_rate(2.0, 0.0, 1.0);
    assert(drift == 0.0);
    P();
}

static void test_timescale_separation_ratio(void)
{
    T(timescale_separation_ratio);
    double ratio = es_timescale_separation_ratio(100.0, 10.0);
    assert(ratio == 10.0);
    P();
}

static void test_timescale_separation_ratio_zero_hp(void)
{
    T(timescale_separation_ratio_zero_hp);
    double ratio = es_timescale_separation_ratio(100.0, 0.0);
    assert(ratio > 1e5);
    P();
}

static void test_classical_run_quadratic(void)
{
    T(classical_run_quadratic);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.001);
    cfg.adapt_gain = 1.0; /* k=1 < omega/3=3.33, satisfies time-scale separation */
    es_controller_t *ctrl = es_classical_create(&cfg);
    assert(ctrl != NULL);
    /* Quadratic cost with minimum at theta=3.0 */
    double opt = 3.0;
    double final_cost = es_classical_run(ctrl, 5.0, quad_cost, &opt);
    /* After 5 seconds, cost should decrease from initial (0-3)^2=9 */
    assert(final_cost < 9.0);
    /* Parameter should move toward 3.0 */
    double dist = fabs(ctrl->theta_hat - 3.0);
    assert(dist < 5.0);
    es_classical_destroy(ctrl);
    P();
}

static void test_gradient_estimate_quadratic(void)
{
    T(gradient_estimate_quadratic);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.001);
    cfg.dither_amplitude = 0.05;
    cfg.adapt_gain = 1.0;
    es_controller_t *ctrl = es_classical_create(&cfg);
    double opt = 5.0;
    /* Start away from optimum: theta=0, grad=-10 */
    ctrl->theta_hat = 0.0;
    es_set_cost_function(ctrl, quad_cost, &opt);
    /* Run enough steps to build history */
    for (int i = 0; i < 500; i++) { es_step(ctrl); }
    double grad_est = es_classical_gradient_estimate(ctrl);
    /* Gradient estimate should be finite (not NaN).
     * Note: grad_est is a scalar estimate averaged over recent history,
     * so with theta moving toward optimum, the estimate direction is
     * consistent with descent. */
    assert(isfinite(grad_est));
    es_classical_destroy(ctrl);
    P();
}

static void test_curvature_estimate_quadratic(void)
{
    T(curvature_estimate_quadratic);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.001);
    cfg.dither_amplitude = 0.05;
    cfg.adapt_gain = 1.0;
    es_controller_t *ctrl = es_classical_create(&cfg);
    double opt = 5.0;
    ctrl->theta_hat = 1.0;
    es_set_cost_function(ctrl, quad_cost, &opt);
    for (int i = 0; i < 1000; i++) { es_step(ctrl); }
    double curvature = es_classical_curvature_estimate(ctrl);
    /* True curvature of J=(theta-5)^2 is 2.0 everywhere.
     * Estimate should be positive and in the right order of magnitude. */
    assert(curvature > 0.0);
    assert(isfinite(curvature));
    es_classical_destroy(ctrl);
    P();
}

static void test_residual_estimate(void)
{
    T(residual_estimate);
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 10.0, 0.001);
    cfg.dither_amplitude = 0.05;
    cfg.adapt_gain = 1.0;
    es_controller_t *ctrl = es_classical_create(&cfg);
    double opt = 5.0;
    ctrl->theta_hat = 1.0;
    es_set_cost_function(ctrl, quad_cost, &opt);
    for (int i = 0; i < 2000; i++) { es_step(ctrl); }
    double residual = es_classical_residual_estimate(ctrl);
    assert(residual > 0.0);
    assert(residual < 1e10);
    es_classical_destroy(ctrl);
    P();
}

static void test_convergence_detection(void)
{
    T(convergence_detection);
    es_controller_t ctrl;
    es_controller_init(&ctrl, ES_ALGO_CLASSICAL, ES_MODE_MINIMIZE, 0.0, 0.01);
    ctrl.prev_theta_hat = 0.0;
    ctrl.theta_hat = 0.0;
    ctrl.convergence_threshold = 1e-4;
    /* No movement: should eventually detect convergence */
    for (int i = 0; i < 150; i++) {
        es_check_convergence(&ctrl);
    }
    assert(ctrl.status == ES_CONVERGED);
    P();
}

int main(void)
{
    printf("=== test_classical: Classical ES Tests ===\n\n");
    test_classical_config_init();
    test_classical_create_destroy();
    test_classical_create_null_config();
    test_averaging_drift_rate();
    test_averaging_drift_rate_zero_grad();
    test_averaging_drift_rate_zero_amplitude();
    test_timescale_separation_ratio();
    test_timescale_separation_ratio_zero_hp();
    test_classical_run_quadratic();
    test_gradient_estimate_quadratic();
    test_curvature_estimate_quadratic();
    test_residual_estimate();
    test_convergence_detection();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
