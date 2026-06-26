/**
 * @file test_discrete.c
 * @brief Tests for discrete-time ES and application cost functions
 *
 * Covers L5 (discrete ES algorithm), L6 (canonical benchmark problems),
 * L7 (application cost functions: MPPT, bioreactor, combustion, formation flight, ABS).
 */

#include "discrete_es.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_passed = 0;
#define T(n) do { tests_run++; printf("  TEST %s ... ", #n); } while(0)
#define P() do { tests_passed++; printf("PASS\n"); } while(0)

/* ---- Discrete ES tests ---- */

static void test_discrete_config_init(void)
{
    T(discrete_config_init);
    es_discrete_config_t cfg;
    es_discrete_config_init(&cfg, 10.0, 0.01);
    assert(cfg.omega > 0.0);
    assert(cfg.Ts == 0.01);
    assert(cfg.amp > 0.0);
    assert(cfg.adapt_gain > 0.0);
    P();
}

static void test_discrete_config_nyquist(void)
{
    T(discrete_config_nyquist);
    es_discrete_config_t cfg;
    /* omega = 1000 rad/s vs Ts=0.01 => Nyquist=pi/Ts?314, violates Nyquist */
    es_discrete_config_init(&cfg, 1000.0, 0.01);
    /* Should be clamped to half Nyquist */
    assert(cfg.omega <= 3.14159 / (0.01 * 2.0) * 1.01);
    P();
}

static void test_discrete_create_destroy(void)
{
    T(discrete_create_destroy);
    es_discrete_config_t cfg;
    es_discrete_config_init(&cfg, 10.0, 0.01);
    es_discrete_controller_t *ctrl = es_discrete_create(&cfg);
    assert(ctrl != NULL);
    assert(ctrl->algorithm == ES_ALGO_DISCRETE);
    assert(ctrl->status == ES_NOT_STARTED);
    assert(ctrl->Ts == 0.01);
    es_discrete_destroy(ctrl);
    P();
}

static double quad_cost(double theta, void *data) {
    double opt = data ? *(double*)data : 0.0;
    double d = theta - opt;
    return d * d;
}

static void test_discrete_run_quadratic(void)
{
    T(discrete_run_quadratic);
    es_discrete_config_t cfg;
    es_discrete_config_init(&cfg, 10.0, 0.001);
    cfg.adapt_gain = 1.0;
    es_discrete_controller_t *ctrl = es_discrete_create(&cfg);
    double opt = 3.0;
    double fc = es_discrete_run(ctrl, 5000, quad_cost, &opt);
    /* After sign correction, ES converges toward optimum; cost decreases */
    assert(fc < 9.0);
    es_discrete_destroy(ctrl);
    P();
}

/* ---- L6 Benchmark cost functions ---- */

static void test_cost_quadratic(void)
{
    T(cost_quadratic);
    double opt = 5.0;
    double c = es_cost_quadratic(3.0, &opt);
    assert(c == 4.0);
    c = es_cost_quadratic(5.0, &opt);
    assert(c == 0.0);
    P();
}

static void test_cost_quartic(void)
{
    T(cost_quartic);
    double opt = 2.0;
    double c = es_cost_quartic(3.0, &opt);
    assert(c == 1.0);
    c = es_cost_quartic(2.0, &opt);
    assert(c == 0.0);
    P();
}

static void test_cost_bimodal(void)
{
    T(cost_bimodal);
    double params[] = {-2.0, 3.0, 1.0};
    double c1 = es_cost_bimodal(-2.0, params);
    double c2 = es_cost_bimodal(3.0, params);
    /* Both modes should give low cost */
    assert(c1 < 0.1);
    assert(c2 < 0.1);
    /* Point between should be higher */
    double c3 = es_cost_bimodal(0.5, params);
    assert(c3 > c1);
    P();
}

static void test_cost_bimodal_null_data(void)
{
    T(cost_bimodal_null_data);
    double c = es_cost_bimodal(-2.0, NULL);
    /* Should use defaults and not crash. Cost may be slightly negative
     * due to floating-point near exp(-12.5). */
    assert(c > -0.01 && c <= 1.0);
    P();
}

static void test_cost_rosenbrock(void)
{
    T(cost_rosenbrock);
    double theta[] = {1.0, 1.0};
    double c = es_cost_rosenbrock(theta, 2, NULL);
    assert(fabs(c) < 1e-9);
    theta[0] = 0.0; theta[1] = 0.0;
    c = es_cost_rosenbrock(theta, 2, NULL);
    assert(c == 1.0);
    P();
}

/* ---- L7 Application cost functions ---- */

static void test_cost_solar_mppt(void)
{
    T(cost_solar_mppt);
    /* Default parameters: typical 250W panel */
    double c = es_cost_solar_mppt(0.0, NULL);
    /* At V=0, P=0 => cost=0 */
    assert(fabs(c) < 1e-9);
    double c2 = es_cost_solar_mppt(30.0, NULL);
    /* At V=30, should have some power */
    assert(c2 < 0.0);
    P();
}

static void test_cost_bioreactor(void)
{
    T(cost_bioreactor);
    /* Default E. coli parameters */
    double c0 = es_cost_bioreactor(0.0, NULL);
    /* At D=0, growth=0, productivity=0 => cost=0 */
    assert(fabs(c0) < 1e-9);
    double c1 = es_cost_bioreactor(0.5, NULL);
    /* At D=0.5, some productivity */
    assert(c1 < 0.0);
    P();
}

static void test_cost_combustion(void)
{
    T(cost_combustion);
    double c = es_cost_combustion(0.65, NULL);
    /* At phi_crit, min pressure */
    assert(c == 0.5);
    double c2 = es_cost_combustion(0.5, NULL);
    /* Away from phi_crit, higher pressure */
    assert(c2 > c);
    P();
}

static void test_cost_formation_flight(void)
{
    T(cost_formation_flight);
    double c = es_cost_formation_flight(15.0, NULL);
    /* At optimal spacing with default omega_f=0.5:
     * sin(0.5*15)=sin(7.5)?0.938, cost=0.8+0+0.05*0.938?0.847 */
    assert(c > 0.8 && c < 0.9);
    double c2 = es_cost_formation_flight(20.0, NULL);
    /* More drag away from optimum */
    assert(c2 > 1.0);
    P();
}

static void test_cost_abs_slip(void)
{
    T(cost_abs_slip);
    /* At lambda=0, mu=0 => cost=0 */
    double c = es_cost_abs_slip(0.0, NULL);
    assert(c == 0.0);
    /* Mu peaks around lambda=0.15-0.20; cost = -mu is negative */
    double c2 = es_cost_abs_slip(0.18, NULL);
    assert(c2 < -0.1);
    P();
}

int main(void)
{
    printf("=== test_discrete: Discrete ES & Applications Tests ===\n\n");
    test_discrete_config_init();
    test_discrete_config_nyquist();
    test_discrete_create_destroy();
    test_discrete_run_quadratic();
    test_cost_quadratic();
    test_cost_quartic();
    test_cost_bimodal();
    test_cost_bimodal_null_data();
    test_cost_rosenbrock();
    test_cost_solar_mppt();
    test_cost_bioreactor();
    test_cost_combustion();
    test_cost_formation_flight();
    test_cost_abs_slip();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
