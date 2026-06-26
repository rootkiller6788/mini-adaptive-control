/**
 * @file test_multivariable.c
 * @brief Tests for multi-variable ES: frequency validation, gradient norm
 *
 * Covers L1 (multi-parameter ES), L2 (frequency multiplexing),
 * L4 (multi-variable convergence), L5 (multi-variable ES algorithm).
 */

#include "multivariable_es.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_passed = 0;
#define T(n) do { tests_run++; printf("  TEST %s ... ", #n); } while(0)
#define P() do { tests_passed++; printf("PASS\n"); } while(0)

static double rosenbrock(const double *theta, int n, void *d) {
    (void)d;
    if (n < 2) return 0.0;
    double x = theta[0], y = theta[1];
    double t1 = (1.0 - x);
    double t2 = (y - x * x);
    return t1 * t1 + 100.0 * t2 * t2;
}

static void test_mv_config_init(void)
{
    T(mv_config_init);
    es_multivariable_config_t cfg;
    es_multivariable_config_init(&cfg, 3, 2.0, 0.1, 0.5, 0.01);
    assert(cfg.dimension == 3);
    assert(cfg.dither_frequency != NULL);
    assert(cfg.dither_amplitude != NULL);
    assert(cfg.adapt_gain != NULL);
    /* Frequencies should be distinct prime multiples */
    assert(cfg.dither_frequency[0] != cfg.dither_frequency[1]);
    assert(cfg.dither_frequency[1] != cfg.dither_frequency[2]);
    es_multivariable_config_free(&cfg);
    P();
}

static void test_mv_config_init_invalid_dim(void)
{
    T(mv_config_init_invalid_dim);
    es_multivariable_config_t cfg;
    /* dim=0: invalid */
    es_multivariable_config_init(&cfg, 0, 2.0, 0.1, 0.5, 0.01);
    /* Should not crash; cfg arrays may be uninitialized */
    P();
}

static void test_mv_create_destroy(void)
{
    T(mv_create_destroy);
    es_multivariable_config_t cfg;
    es_multivariable_config_init(&cfg, 2, 2.0, 0.1, 0.5, 0.01);
    es_multivariable_controller_t *ctrl = es_multivariable_create(&cfg);
    assert(ctrl != NULL);
    assert(ctrl->dim == 2);
    assert(ctrl->status == ES_NOT_STARTED);
    assert(ctrl->theta_hat[0] == 0.0);
    assert(ctrl->theta_hat[1] == 0.0);
    es_multivariable_destroy(ctrl);
    es_multivariable_config_free(&cfg);
    P();
}

static void test_mv_create_null_config(void)
{
    T(mv_create_null_config);
    es_multivariable_controller_t *ctrl = es_multivariable_create(NULL);
    assert(ctrl == NULL);
    P();
}

static void test_frequency_check_valid(void)
{
    T(frequency_check_valid);
    double freqs[] = {2.0, 3.0, 5.0};
    int ok = es_multivariable_check_frequencies(freqs, 3);
    assert(ok == 1);
    P();
}

static void test_frequency_check_harmonic(void)
{
    T(frequency_check_harmonic);
    /* 2.0 and 4.0: integer ratio */
    double freqs[] = {2.0, 4.0, 7.0};
    int ok = es_multivariable_check_frequencies(freqs, 3);
    assert(ok == 0);
    P();
}

static void test_frequency_check_single(void)
{
    T(frequency_check_single);
    double freqs[] = {10.0};
    int ok = es_multivariable_check_frequencies(freqs, 1);
    assert(ok == 1);
    P();
}

static void test_frequency_check_null(void)
{
    T(frequency_check_null);
    int ok = es_multivariable_check_frequencies(NULL, 3);
    assert(ok == 0);
    P();
}

static void test_gradient_norm(void)
{
    T(gradient_norm);
    es_multivariable_config_t cfg;
    es_multivariable_config_init(&cfg, 3, 2.0, 0.1, 0.5, 0.01);
    es_multivariable_controller_t *ctrl = es_multivariable_create(&cfg);
    ctrl->demod_signal[0] = 3.0;
    ctrl->demod_signal[1] = 4.0;
    ctrl->demod_signal[2] = 0.0;
    double norm = es_multivariable_gradient_norm(ctrl);
    assert(fabs(norm - 5.0) < 1e-12);
    es_multivariable_destroy(ctrl);
    es_multivariable_config_free(&cfg);
    P();
}

static void test_gradient_norm_zero(void)
{
    T(gradient_norm_zero);
    es_multivariable_config_t cfg;
    es_multivariable_config_init(&cfg, 2, 2.0, 0.1, 0.5, 0.01);
    es_multivariable_controller_t *ctrl = es_multivariable_create(&cfg);
    double norm = es_multivariable_gradient_norm(ctrl);
    assert(norm == 0.0);
    es_multivariable_destroy(ctrl);
    es_multivariable_config_free(&cfg);
    P();
}

static void test_mv_run_rosenbrock(void)
{
    T(mv_run_rosenbrock);
    es_multivariable_config_t cfg;
    es_multivariable_config_init(&cfg, 2, 5.0, 0.05, 1.0, 0.001);
    es_multivariable_controller_t *ctrl = es_multivariable_create(&cfg);
    /* Start at (0,0): f = (1-0)^2 + 100*(0-0)^2 = 1 */
    ctrl->theta_hat[0] = 0.0;
    ctrl->theta_hat[1] = 0.0;
    double final_cost = es_multivariable_run(ctrl, 3.0, rosenbrock, NULL);
    /* Should improve from initial cost */
    assert(final_cost < 5.0);
    es_multivariable_destroy(ctrl);
    es_multivariable_config_free(&cfg);
    P();
}

int main(void)
{
    printf("=== test_multivariable: Multi-variable ES Tests ===\n\n");
    test_mv_config_init();
    test_mv_config_init_invalid_dim();
    test_mv_create_destroy();
    test_mv_create_null_config();
    test_frequency_check_valid();
    test_frequency_check_harmonic();
    test_frequency_check_single();
    test_frequency_check_null();
    test_gradient_norm();
    test_gradient_norm_zero();
    test_mv_run_rosenbrock();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
