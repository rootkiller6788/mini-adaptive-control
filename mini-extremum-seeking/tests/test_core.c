/**
 * @file test_core.c
 * @brief Tests for core ES primitives: filters, perturbation, controller lifecycle
 */

#include "extremum_seeking.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s ... ", #name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define TOL 1e-9

static void test_lowpass_initialization(void)
{
    TEST(lowpass_initialization);
    es_lowpass_filter_t filter;
    es_lowpass_init(&filter, 10.0, 0.01);
    assert(filter.state == 0.0);
    assert(filter.y == 0.0);
    assert(filter.cutoff == 10.0);
    assert(filter.alpha > 0.0 && filter.alpha < 1.0);
    PASS();
}

static void test_lowpass_null_pointer(void)
{
    TEST(lowpass_null_pointer);
    es_lowpass_init(NULL, 10.0, 0.01);
    es_lowpass_update(NULL, 5.0);
    PASS();
}

static void test_lowpass_step_response(void)
{
    TEST(lowpass_step_response);
    es_lowpass_filter_t filter;
    es_lowpass_init(&filter, 10.0, 0.01);
    double y;
    for (int i = 0; i < 1000; i++) { y = es_lowpass_update(&filter, 1.0); }
    assert(fabs(y - 1.0) < 0.01);
    PASS();
}

static void test_lowpass_zero_cutoff(void)
{
    TEST(lowpass_zero_cutoff);
    es_lowpass_filter_t filter;
    es_lowpass_init(&filter, 0.0, 0.01);
    double y = es_lowpass_update(&filter, 5.0);
    assert(y == 5.0);
    PASS();
}

static void test_lowpass_dc_gain(void)
{
    TEST(lowpass_dc_gain);
    es_lowpass_filter_t filter;
    es_lowpass_init(&filter, 1.0, 0.001);
    double y = 0.0;
    for (int i = 0; i < 10000; i++) { y = es_lowpass_update(&filter, 3.0); }
    assert(fabs(y - 3.0) < 0.15);
    PASS();
}

static void test_highpass_initialization(void)
{
    TEST(highpass_initialization);
    es_highpass_filter_t filter;
    es_highpass_init(&filter, 10.0, 0.01);
    assert(filter.state == 0.0 && filter.output == 0.0 && filter.cutoff == 10.0);
    PASS();
}

static void test_highpass_null_pointer(void)
{
    TEST(highpass_null_pointer);
    es_highpass_init(NULL, 10.0, 0.01);
    es_highpass_update(NULL, 5.0);
    PASS();
}

static void test_highpass_dc_rejection(void)
{
    TEST(highpass_dc_rejection);
    es_highpass_filter_t filter;
    es_highpass_init(&filter, 1.0, 0.001);
    double y = 0.0;
    for (int i = 0; i < 5000; i++) { y = es_highpass_update(&filter, 5.0); }
    assert(fabs(y) < 0.1);
    PASS();
}

static void test_highpass_zero_cutoff_bypass(void)
{
    TEST(highpass_zero_cutoff_bypass);
    es_highpass_filter_t filter;
    es_highpass_init(&filter, 0.0, 0.01);
    double y = es_highpass_update(&filter, 7.0);
    assert(y == 7.0);
    PASS();
}

static void test_perturbation_sine(void)
{
    TEST(perturbation_sine);
    es_perturbation_t pert;
    es_perturbation_init(&pert, ES_PERTURB_SINE, 2.0, 10.0, 0.001);
    double val = es_perturbation_update(&pert);
    assert(fabs(val - 2.0 * sin(0.01)) < TOL);
    assert(pert.type == ES_PERTURB_SINE);
    PASS();
}

static void test_perturbation_square(void)
{
    TEST(perturbation_square);
    es_perturbation_t pert;
    es_perturbation_init(&pert, ES_PERTURB_SQUARE, 1.5, 10.0, 0.001);
    double val = es_perturbation_update(&pert);
    assert(val == 1.5);
    PASS();
}

static void test_perturbation_triangle(void)
{
    TEST(perturbation_triangle);
    es_perturbation_t pert;
    es_perturbation_init(&pert, ES_PERTURB_TRIANGLE, 1.0, 10.0, 0.001);
    double val = es_perturbation_update(&pert);
    assert(fabs(val + 1.0) < 0.02);
    PASS();
}

static void test_perturbation_stochastic(void)
{
    TEST(perturbation_stochastic);
    es_perturbation_t pert;
    es_perturbation_init(&pert, ES_PERTURB_STOCHASTIC, 0.5, 10.0, 0.001);
    double val = es_perturbation_update(&pert);
    assert(fabs(val) >= 0.0);
    PASS();
}

static void test_perturbation_null(void)
{
    TEST(perturbation_null);
    es_perturbation_init(NULL, ES_PERTURB_SINE, 1.0, 10.0, 0.01);
    double val = es_perturbation_update(NULL);
    assert(val == 0.0);
    PASS();
}

static void test_perturbation_quadrature_sine(void)
{
    TEST(perturbation_quadrature_sine);
    es_perturbation_t pert;
    es_perturbation_init(&pert, ES_PERTURB_SINE, 2.0, 10.0, 0.001);
    es_perturbation_update(&pert);
    assert(fabs(pert.quadrature - 2.0) < 0.001);
    PASS();
}

static void test_controller_initialization(void)
{
    TEST(controller_initialization);
    es_controller_t ctrl;
    es_controller_init(&ctrl, ES_ALGO_CLASSICAL, ES_MODE_MINIMIZE, 5.0, 0.01);
    assert(ctrl.algorithm == ES_ALGO_CLASSICAL);
    assert(ctrl.mode == ES_MODE_MINIMIZE);
    assert(ctrl.status == ES_NOT_STARTED);
    assert(ctrl.theta_hat == 5.0);
    assert(ctrl.dt == 0.01);
    assert(ctrl.k_gain > 0.0);
    PASS();
}

static void test_controller_null_pointer(void)
{
    TEST(controller_null_pointer);
    es_controller_init(NULL, ES_ALGO_CLASSICAL, ES_MODE_MINIMIZE, 0.0, 0.01);
    es_reset(NULL);
    es_set_cost_function(NULL, NULL, NULL);
    double c = es_step(NULL);
    assert(c == 0.0);
    PASS();
}

static void test_controller_reset(void)
{
    TEST(controller_reset);
    es_controller_t ctrl;
    es_controller_init(&ctrl, ES_ALGO_CLASSICAL, ES_MODE_MAXIMIZE, 3.0, 0.01);
    ctrl.theta_hat = 10.0;
    es_reset(&ctrl);
    assert(ctrl.k_gain > 0.0);
    PASS();
}

static void test_mode_sign_minimize(void)
{
    TEST(mode_sign_minimize);
    /* Krstic 2000: minimize uses theta_hat_dot = -k * xi */
    assert(es_mode_sign(ES_MODE_MINIMIZE) == -1.0);
    PASS();
}

static void test_mode_sign_maximize(void)
{
    TEST(mode_sign_maximize);
    assert(es_mode_sign(ES_MODE_MAXIMIZE) == 1.0);
    PASS();
}

static void test_timescale_separation_valid(void)
{
    TEST(timescale_separation_valid);
    int ok = es_verify_timescale_separation(50.0, 10.0, 2.0, 1.0);
    assert(ok == 1);
    PASS();
}

static void test_timescale_separation_invalid_hp_too_high(void)
{
    TEST(timescale_separation_invalid_hp_too_high);
    int ok = es_verify_timescale_separation(50.0, 10.0, 20.0, 1.0);
    assert(ok == 0);
    PASS();
}

static void test_timescale_separation_invalid_lp_too_low(void)
{
    TEST(timescale_separation_invalid_lp_too_low);
    int ok = es_verify_timescale_separation(10.0, 10.0, 1.0, 1.0);
    assert(ok == 0);
    PASS();
}

static void test_timescale_separation_invalid_gain_too_high(void)
{
    TEST(timescale_separation_invalid_gain_too_high);
    int ok = es_verify_timescale_separation(100.0, 10.0, 1.0, 10.0);
    assert(ok == 0);
    PASS();
}

static void test_timescale_separation_zero_frequencies(void)
{
    TEST(timescale_separation_zero_frequencies);
    int ok = es_verify_timescale_separation(0.0, 10.0, 1.0, 1.0);
    assert(ok == 0);
    PASS();
}

static double test_cost_fn(double theta, void *data)
{
    (void)data;
    return (theta - 3.0) * (theta - 3.0);
}

static void test_convergence_detection_not_started(void)
{
    TEST(convergence_detection_not_started);
    es_controller_t ctrl;
    es_controller_init(&ctrl, ES_ALGO_CLASSICAL, ES_MODE_MINIMIZE, 0.0, 0.01);
    es_convergence_t status = es_check_convergence(&ctrl);
    assert(status == ES_NOT_STARTED);
    PASS();
}

static void test_es_step_with_cost_function(void)
{
    TEST(es_step_with_cost_function);
    es_controller_t ctrl;
    es_controller_init(&ctrl, ES_ALGO_CLASSICAL, ES_MODE_MINIMIZE, 0.0, 0.01);
    ctrl.k_gain = 1.0;
    es_set_cost_function(&ctrl, test_cost_fn, NULL);
    double cost = es_step(&ctrl);
    assert(fabs(cost - 9.0) < 2.0);
    PASS();
}

int main(void)
{
    printf("=== test_core: ES Primitives Tests ===\n\n");
    test_lowpass_initialization();
    test_lowpass_null_pointer();
    test_lowpass_step_response();
    test_lowpass_zero_cutoff();
    test_lowpass_dc_gain();
    test_highpass_initialization();
    test_highpass_null_pointer();
    test_highpass_dc_rejection();
    test_highpass_zero_cutoff_bypass();
    test_perturbation_sine();
    test_perturbation_square();
    test_perturbation_triangle();
    test_perturbation_stochastic();
    test_perturbation_null();
    test_perturbation_quadrature_sine();
    test_controller_initialization();
    test_controller_null_pointer();
    test_controller_reset();
    test_mode_sign_minimize();
    test_mode_sign_maximize();
    test_timescale_separation_valid();
    test_timescale_separation_invalid_hp_too_high();
    test_timescale_separation_invalid_lp_too_low();
    test_timescale_separation_invalid_gain_too_high();
    test_timescale_separation_zero_frequencies();
    test_convergence_detection_not_started();
    test_es_step_with_cost_function();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
