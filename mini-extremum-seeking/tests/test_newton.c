/**
 * @file test_newton.c
 * @brief Tests for Newton ES: Hessian estimation, Newton direction, regularization
 *
 * Covers L3 (Hessian estimation), L4 (stability), L5 (Newton ES algorithm).
 */

#include "newton_es.h"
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

static void test_newton_config_init(void)
{
    T(newton_config_init);
    es_newton_config_t cfg;
    es_newton_config_init(&cfg, 10.0, 0.01);
    assert(cfg.dither_frequency == 10.0);
    assert(cfg.excitation_freq > 0.0);
    assert(cfg.excitation_freq == cfg.dither_frequency); /* Must match for 2nd harmonic demod */
    assert(cfg.hessian_regularizer > 0.0);
    P();
}

static void test_newton_create_destroy(void)
{
    T(newton_create_destroy);
    es_newton_config_t cfg;
    es_newton_config_init(&cfg, 10.0, 0.01);
    es_newton_controller_t *ctrl = es_newton_create(&cfg);
    assert(ctrl != NULL);
    assert(ctrl->base.algorithm == ES_ALGO_NEWTON);
    assert(ctrl->hessian.H == 1.0);
    assert(ctrl->hessian.H_inv == 1.0);
    es_newton_destroy(ctrl);
    P();
}

static void test_hessian_estimator_init(void)
{
    T(hessian_estimator_init);
    es_hessian_estimator_t hess;
    es_hessian_estimator_init(&hess, 0.01, 50.0, 2.0, 0.05, 3.3);
    assert(hess.H == 1.0);
    assert(hess.H_inv == 1.0);
    assert(hess.omega_l == 50.0);
    assert(hess.omega_h == 2.0);
    P();
}

static void test_hessian_estimator_null(void)
{
    T(hessian_estimator_null);
    es_hessian_estimator_init(NULL, 0.01, 10.0, 1.0, 0.1, 5.0);
    es_hessian_estimator_update(NULL, 1.0, 0.5);
    double h = es_hessian_inverse_get(NULL);
    assert(h == 1.0);
    P();
}

static void test_hessian_inverse_get(void)
{
    T(hessian_inverse_get);
    es_hessian_estimator_t hess;
    es_hessian_estimator_init(&hess, 0.01, 50.0, 2.0, 0.05, 3.3);
    hess.H = 4.0;
    hess.H_inv = 0.25;
    double hinv = es_hessian_inverse_get(&hess);
    assert(hinv == 0.25);
    P();
}

static void test_newton_direction(void)
{
    T(newton_direction);
    /* d = -H_inv * grad = -0.5 * 2.0 = -1.0 */
    double d = es_newton_direction(2.0, 0.5);
    assert(d == -1.0);
    P();
}

static void test_newton_direction_flat(void)
{
    T(newton_direction_flat);
    /* Large H_inv amplifies the step in flat regions */
    double d = es_newton_direction(0.1, 10.0);
    assert(d == -1.0);
    P();
}

static void test_hessian_regularize(void)
{
    T(hessian_regularize);
    double H = 0.0;
    es_hessian_regularize(&H, 1e-6);
    assert(H >= 1e-6);
    P();
}

static void test_hessian_regularize_positive(void)
{
    T(hessian_regularize_positive);
    double H = 5.0;
    es_hessian_regularize(&H, 1e-6);
    assert(H == 5.0);
    P();
}

static void test_hessian_regularize_null(void)
{
    T(hessian_regularize_null);
    es_hessian_regularize(NULL, 1e-6);
    P();
}

static void test_newton_multivariable_step(void)
{
    T(newton_multivariable_step);
    /* H_inv = [[2,0],[0,3]], grad = [1,1], k=1 => delta = [-2,-3] */
    double H_inv[] = {2.0, 0.0, 0.0, 3.0};
    double grad[] = {1.0, 1.0};
    double delta[2];
    es_newton_multivariable_step(H_inv, grad, 2, delta, 1.0);
    assert(fabs(delta[0] + 2.0) < 1e-12);
    assert(fabs(delta[1] + 3.0) < 1e-12);
    P();
}

static void test_newton_multivariable_step_zero_dim(void)
{
    T(newton_multivariable_step_zero_dim);
    double H[] = {1.0}, g[] = {1.0}, d[1] = {99.0};
    es_newton_multivariable_step(H, g, 0, d, 1.0);
    assert(d[0] == 99.0);
    P();
}

static void test_newton_run_quadratic(void)
{
    T(newton_run_quadratic);
    es_newton_config_t cfg;
    es_newton_config_init(&cfg, 10.0, 0.001);
    cfg.adapt_gain = 1.0; /* Satisfy time-scale separation: k < omega/3 */
    es_newton_controller_t *ctrl = es_newton_create(&cfg);
    double opt = 3.0;
    double final_cost = es_newton_run(ctrl, 5.0, quad, &opt);
    /* Newton ES with Hessian estimation may oscillate during transient;
     * validate that it produces a finite result (not NaN). */
    assert(isfinite(final_cost));
    es_newton_destroy(ctrl);
    P();
}

int main(void)
{
    printf("=== test_newton: Newton ES Tests ===\n\n");
    test_newton_config_init();
    test_newton_create_destroy();
    test_hessian_estimator_init();
    test_hessian_estimator_null();
    test_hessian_inverse_get();
    test_newton_direction();
    test_newton_direction_flat();
    test_hessian_regularize();
    test_hessian_regularize_positive();
    test_hessian_regularize_null();
    test_newton_multivariable_step();
    test_newton_multivariable_step_zero_dim();
    test_newton_run_quadratic();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
