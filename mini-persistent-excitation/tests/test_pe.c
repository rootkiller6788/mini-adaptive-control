/**
 * @file test_pe.c
 * @brief Comprehensive tests for Persistent Excitation module.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "pe_core.h"
#include "pe_detection.h"
#include "pe_signal.h"
#include "pe_convergence.h"
#include "pe_estimation.h"
#include "pe_advanced.h"

#define TEST_EPS 1e-6
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; return; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)

void test_pe_condition_init(void)
{
    TEST("pe_condition_init");
    pe_condition_t cond;
    pe_condition_init(&cond, 4, 6, PE_TIME_CONTINUOUS);
    CHECK(cond.signal_order == 4, "signal_order");
    CHECK(cond.signal_dim == 6, "signal_dim");
    CHECK(cond.domain == PE_TIME_CONTINUOUS, "domain");
    PASS();
}

void test_pe_information_matrix(void)
{
    TEST("pe_info_matrix");
    pe_information_matrix_t im;
    int rc = pe_information_matrix_init(&im, 3);
    CHECK(rc == 0, "init failed");
    CHECK(im.dim == 3, "dim");
    CHECK(im.data != NULL, "NULL data");
    CHECK(im.sample_count == 0, "sample_count");
    pe_information_matrix_free(&im);
    CHECK(im.data == NULL, "not freed");
    PASS();
}

void test_pe_regressor(void)
{
    TEST("pe_regressor");
    pe_regressor_t reg;
    int rc = pe_regressor_init(&reg, 4);
    CHECK(rc == 0, "init");
    reg.components[0] = 1.0; reg.components[1] = 2.0;
    CHECK(fabs(reg.components[1] - 2.0) < TEST_EPS, "component");
    pe_regressor_free(&reg);
    PASS();
}

void test_pe_vector_dot(void)
{
    TEST("pe_vector_dot");
    double x[4] = {1,2,3,4}, y[4] = {5,6,7,8};
    double d = pe_vector_dot(x, y, 4);
    CHECK(fabs(d - 70.0) < TEST_EPS, "dot product");
    PASS();
}

void test_pe_vector_norm(void)
{
    TEST("pe_vector_norm");
    double x[3] = {3,4,0};
    double n = pe_vector_norm(x, 3);
    CHECK(fabs(n - 5.0) < TEST_EPS, "norm");
    PASS();
}

void test_pe_matrix_trace(void)
{
    TEST("pe_matrix_trace");
    double A[9] = {1,0,0, 0,2,0, 0,0,3};
    double tr = pe_matrix_trace(A, 3);
    CHECK(fabs(tr - 6.0) < TEST_EPS, "trace");
    PASS();
}

void test_pe_matrix_determinant(void)
{
    TEST("pe_matrix_determinant");
    double A[9] = {2,0,0, 0,3,0, 0,0,4};
    double det = pe_matrix_determinant_safe(A, 3);
    CHECK(fabs(det - 24.0) < TEST_EPS, "det");
    PASS();
}

void test_pe_lyapunov(void)
{
    TEST("pe_lyapunov_function");
    pe_adaptive_estimator_t est;
    pe_adaptive_estimator_init(&est, 2);
    est.theta[0] = 1.0; est.theta[1] = 2.0;
    est.theta_true[0] = 0.0; est.theta_true[1] = 0.0;
    double V = pe_lyapunov_function(&est);
    CHECK(V > 0.0, "V should be positive");
    CHECK(fabs(V - 5.0) < TEST_EPS, "V value");
    pe_adaptive_estimator_free(&est);
    PASS();
}

void test_pe_convergence_rate(void)
{
    TEST("pe_convergence_rate_bound");
    pe_adaptive_estimator_t est;
    pe_adaptive_estimator_init(&est, 2);
    est.domain = PE_TIME_CONTINUOUS;
    double rate = pe_convergence_rate_bound(&est, 0.5);
    CHECK(fabs(rate - 0.5) < TEST_EPS, "rate");
    pe_adaptive_estimator_free(&est);
    PASS();
}

void test_pe_detect_eigenvalue(void)
{
    TEST("pe_detect_eigenvalue_method");
    int dim = 2, N = 80;
    pe_regressor_t *regs = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs[k], dim);
        double t = k * 0.01;
        regs[k].components[0] = sin(2.0 * M_PI * 1.0 * t);
        regs[k].components[1] = sin(2.0 * M_PI * 2.5 * t);
        regs[k].timestamp = t;
    }
    pe_verification_result_t result;
    pe_verification_result_init(&result);
    int pe_holds = pe_detect_eigenvalue_method(regs, N, &result);
    CHECK(pe_holds == 1, "PE should hold");
    CHECK(result.eigenvalue_count == dim, "eig count");
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs[k]);
    free(regs);
    PASS();
}

void test_pe_signal_sinusoidal(void)
{
    TEST("pe_signal_sinusoidal_sum");
    pe_signal_spec_t spec;
    pe_signal_spec_init(&spec, PE_SIGNAL_SINUSOIDAL_SUM);
    spec.num_components = 2; spec.amplitude = 1.0;
    spec.frequencies = (double *)malloc(2 * sizeof(double));
    spec.phases = (double *)malloc(2 * sizeof(double));
    spec.amplitudes = (double *)malloc(2 * sizeof(double));
    spec.frequencies[0] = 1.0; spec.frequencies[1] = 2.0;
    spec.phases[0] = 0.0; spec.phases[1] = 0.0;
    spec.amplitudes[0] = 1.0; spec.amplitudes[1] = 1.0;
    double v = pe_signal_sinusoidal_sum(&spec, M_PI/2.0);
    CHECK(v > 0.0, "should be positive at pi/2");
    pe_signal_spec_free(&spec);
    PASS();
}

void test_pe_signal_min_sinusoids(void)
{
    TEST("pe_signal_min_sinusoids_for_order");
    int m = pe_signal_min_sinusoids_for_order(4, PE_TIME_CONTINUOUS);
    CHECK(m == 2, "cont order 4");
    m = pe_signal_min_sinusoids_for_order(4, PE_TIME_DISCRETE);
    CHECK(m == 3, "disc order 4");
    PASS();
}

void test_pe_rls(void)
{
    TEST("pe_rls");
    pe_rls_estimator_t rls;
    pe_rls_init(&rls, 2, 0.99, 1000.0);
    CHECK(rls.dim == 2, "dim");
    CHECK(rls.P != NULL, "P");
    pe_regressor_t reg;
    pe_regressor_init(&reg, 2);
    reg.components[0] = 1.0; reg.components[1] = 0.5;
    double pe_level;
    pe_rls_update_pe(&rls, &reg, 2.5, &pe_level);
    CHECK(pe_level > 0.0, "pe_level");
    pe_regressor_free(&reg);
    free(rls.theta); free(rls.P);
    PASS();
}

void test_pe_lms(void)
{
    TEST("pe_lms");
    pe_lms_filter_t lms;
    pe_lms_init(&lms, 3, 0.01);
    CHECK(lms.dim == 3, "dim");
    pe_regressor_t reg;
    pe_regressor_init(&reg, 3);
    reg.components[0] = 1.0; reg.components[1] = 0.5; reg.components[2] = -0.3;
    double pe_ind;
    pe_lms_update_pe(&lms, &reg, 1.0, &pe_ind);
    CHECK(pe_ind > 0.0, "pe_ind");
    pe_regressor_free(&reg);
    free(lms.theta);
    PASS();
}

void test_pe_fir(void)
{
    TEST("pe_fir");
    pe_fir_model_t fir;
    pe_fir_init(&fir, 4);
    int N = 50;
    double *inp = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) inp[i] = sin(0.5*i) + 0.7*cos(1.3*i);
    int pe = pe_fir_check_pe(&fir, inp, N);
    CHECK(pe == 1, "sinusoidal PE should hold");
    free(inp); free(fir.coeffs); free(fir.input_history);
    PASS();
}

void test_pe_bayesian(void)
{
    TEST("pe_bayesian");
    pe_information_matrix_t im;
    pe_information_matrix_init(&im, 2);
    im.data[0] = 0.5; im.data[3] = 0.5;
    double prior[4] = {2,0,0,2};
    double eff = pe_bayesian_prior_information(&im, prior, 2);
    CHECK(eff > 0.5, "effective PE");
    pe_information_matrix_free(&im);
    PASS();
}

int main(void)
{
    printf("=== PE Module Tests ===\n\n");
    printf("--- L1/L2 Core ---\n");
    test_pe_condition_init();
    test_pe_information_matrix();
    test_pe_regressor();
    printf("\n--- L3 Matrix ---\n");
    test_pe_vector_dot();
    test_pe_vector_norm();
    test_pe_matrix_trace();
    test_pe_matrix_determinant();
    printf("\n--- L4 Convergence ---\n");
    test_pe_lyapunov();
    test_pe_convergence_rate();
    printf("\n--- L5 Detection ---\n");
    test_pe_detect_eigenvalue();
    printf("\n--- L5 Signal ---\n");
    test_pe_signal_sinusoidal();
    test_pe_signal_min_sinusoids();
    printf("\n--- L5/L6 Estimation ---\n");
    test_pe_rls();
    test_pe_lms();
    test_pe_fir();
    printf("\n--- L8 Advanced ---\n");
    test_pe_bayesian();
    printf("\n=== %d passed, %d failed ===\n", tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
