/**
 * @file test_sliding_mode.c
 * @brief Tests for sliding mode ES: saturation, reaching time, finite-diff gradient
 *
 * Covers L4 (Filippov solutions), L5 (sliding mode ES algorithm), L8 (chattering reduction).
 */

#include "sliding_mode_es.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_passed = 0;
#define T(n) do { tests_run++; printf("  TEST %s ... ", #n); } while(0)
#define P() do { tests_passed++; printf("PASS\n"); } while(0)

static double quad(double theta, void *d) {
    double opt = d ? *(double*)d : 0.0;
    double diff = theta - opt;
    return diff * diff;
}

static void test_sm_config_init(void)
{
    T(sm_config_init);
    es_sm_config_t cfg;
    es_sm_config_init(&cfg, 5.0, 20.0, 0.001);
    assert(cfg.switching_gain == 5.0);
    assert(cfg.boundary_layer > 0.0);
    assert(cfg.pert_frequency == 20.0);
    assert(cfg.convergence_tol == 1e-4);
    P();
}

static void test_sm_create_destroy(void)
{
    T(sm_create_destroy);
    es_sm_config_t cfg;
    es_sm_config_init(&cfg, 5.0, 20.0, 0.001);
    es_sliding_mode_controller_t *ctrl = es_sm_create(&cfg);
    assert(ctrl != NULL);
    assert(ctrl->algorithm == ES_ALGO_SLIDING_MODE);
    assert(ctrl->k_switch == 5.0);
    es_sm_destroy(ctrl);
    P();
}

static void test_sm_create_null_config(void)
{
    T(sm_create_null_config);
    es_sliding_mode_controller_t *ctrl = es_sm_create(NULL);
    assert(ctrl == NULL);
    P();
}

static void test_saturation_inside_boundary(void)
{
    T(saturation_inside_boundary);
    double y = es_sm_saturation(0.5, 2.0);
    assert(y == 0.25);
    P();
}

static void test_saturation_outside_boundary(void)
{
    T(saturation_outside_boundary);
    double y = es_sm_saturation(3.0, 1.0);
    assert(y == 1.0);
    y = es_sm_saturation(-3.0, 1.0);
    assert(y == -1.0);
    P();
}

static void test_saturation_no_boundary(void)
{
    T(saturation_no_boundary);
    double y = es_sm_saturation(0.001, 0.0);
    assert(y == 1.0);
    y = es_sm_saturation(-0.001, 0.0);
    assert(y == -1.0);
    y = es_sm_saturation(0.0, 0.0);
    assert(y == 0.0);
    P();
}

static void test_saturation_zero(void)
{
    T(saturation_zero);
    double y = es_sm_saturation(0.0, 1.0);
    assert(y == 0.0);
    P();
}

static void test_reaching_time(void)
{
    T(reaching_time);
    double t = es_sm_reaching_time(5.0, 10.0);
    assert(t == 0.5);
    P();
}

static void test_reaching_time_zero_gain(void)
{
    T(reaching_time_zero_gain);
    double t = es_sm_reaching_time(5.0, 0.0);
    assert(t > 1e5);
    P();
}

static void test_gradient_estimate_quadratic(void)
{
    T(gradient_estimate_quadratic);
    double opt = 3.0;
    /* Central diff: (J(3.01)-J(2.99))/(0.02) = ((0.01^2)-(0.01^2))/0.02?0 */
    /* At theta=5: J(5.01)=4.0401, J(4.99)=3.9601, grad=(0.08)/0.02=4.0 */
    double grad = es_sm_gradient_estimate(5.0, 0.01, quad, &opt);
    assert(fabs(grad - 4.0) < 0.01);
    P();
}

static void test_gradient_estimate_at_optimum(void)
{
    T(gradient_estimate_at_optimum);
    double opt = 3.0;
    double grad = es_sm_gradient_estimate(3.0, 0.01, quad, &opt);
    assert(fabs(grad) < 0.01);
    P();
}

static void test_sm_run_quadratic(void)
{
    T(sm_run_quadratic);
    es_sm_config_t cfg;
    es_sm_config_init(&cfg, 5.0, 20.0, 0.001);
    cfg.pert_amplitude = 0.01;
    es_sliding_mode_controller_t *ctrl = es_sm_create(&cfg);
    double opt = 3.0;
    ctrl->theta = 0.0;
    double final_cost = es_sm_run(ctrl, 2.0, quad, &opt);
    /* Should improve from initial cost (0-3)^2=9 */
    assert(final_cost < 9.0);
    es_sm_destroy(ctrl);
    P();
}

int main(void)
{
    printf("=== test_sliding_mode: Sliding Mode ES Tests ===\n\n");
    test_sm_config_init();
    test_sm_create_destroy();
    test_sm_create_null_config();
    test_saturation_inside_boundary();
    test_saturation_outside_boundary();
    test_saturation_no_boundary();
    test_saturation_zero();
    test_reaching_time();
    test_reaching_time_zero_gain();
    test_gradient_estimate_quadratic();
    test_gradient_estimate_at_optimum();
    test_sm_run_quadratic();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
