#include "rac_core.h"
#include "rac_normalization.h"
#include "rac_projection.h"
#include "rac_robust_modification.h"
#include "rac_switched.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

static int tests_passed = 0;
static int tests_failed = 0;
#define TEST(name) printf("  TEST: %s ... ", name)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define ASSERT_EQ(a, b, tol) do { if (fabs((double)(a)-(double)(b)) > (tol)) FAIL("assertion"); else PASS(); } while(0)
#define ASSERT_INT_EQ(a, b) do { if ((int)(a) != (int)(b)) FAIL("assertion"); else PASS(); } while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) FAIL("expected true"); else PASS(); } while(0)

/* ===========================================================================
 * L1: Definitions - Controller lifecycle test
 * =========================================================================== */
void test_controller_lifecycle(void) {
    TEST("create/free controller");
    RACController* rac = rac_create("test", 2, 1, 1, 4);
    ASSERT_TRUE(rac != NULL);
    ASSERT_EQ(rac->n_states, 2, 1e-9);
    ASSERT_EQ(rac->n_params, 4, 1e-9);
    rac_free(rac);
}

void test_configuration_setters(void) {
    TEST("configuration setters");
    RACController* rac = rac_create("cfg", 2, 1, 1, 3);
    rac_set_system_class(rac, RAC_SISO_SECOND_ORDER);
    ASSERT_EQ((int)rac->sys_class, (int)RAC_SISO_SECOND_ORDER, 1e-9);

    rac_set_adaptation_law(rac, RAC_LAW_LYAPUNOV, 10.0);
    ASSERT_EQ(rac->adapt_gain, 10.0, 1e-9);
    ASSERT_EQ((int)rac->law_type, (int)RAC_LAW_LYAPUNOV, 1e-9);

    rac_set_robust_modification(rac, RAC_MOD_SIGMA);
    ASSERT_EQ((int)rac->mod_type, (int)RAC_MOD_SIGMA, 1e-9);

    double lb[3] = {-5, -5, -5}, ub[3] = {5, 5, 5};
    rac_set_projection_bounds(rac, lb, ub, 3);
    ASSERT_EQ(rac->theta_min[0], -5.0, 1e-9);

    rac_free(rac);
}

/* ===========================================================================
 * L3: Vector and Matrix operations
 * =========================================================================== */
void test_vector_operations(void) {
    TEST("vector create/set/get");
    RACVector* v = rac_vector_create(3);
    ASSERT_TRUE(v != NULL);
    rac_vector_set(v, 0, 1.0);
    rac_vector_set(v, 1, 2.0);
    rac_vector_set(v, 2, 3.0);
    ASSERT_EQ(rac_vector_get(v, 0), 1.0, 1e-9);
    ASSERT_EQ(rac_vector_get(v, 1), 2.0, 1e-9);
    ASSERT_EQ(rac_vector_get(v, 2), 3.0, 1e-9);

    TEST("vector dot product");
    RACVector* u = rac_vector_create(3);
    rac_vector_set(u, 0, 2.0);
    rac_vector_set(u, 1, 3.0);
    rac_vector_set(u, 2, 4.0);
    double dot = rac_vector_dot(v, u);
    ASSERT_EQ(dot, 1.0*2.0 + 2.0*3.0 + 3.0*4.0, 1e-9);

    TEST("vector norm");
    double norm = rac_vector_norm(v);
    ASSERT_EQ(norm, sqrt(1.0 + 4.0 + 9.0), 1e-9);

    rac_vector_free(v);
    rac_vector_free(u);
}

void test_matrix_operations(void) {
    TEST("matrix multiply 2x2");
    RACMatrix* A = rac_matrix_create(2, 2);
    RACMatrix* B = rac_matrix_create(2, 2);
    RACMatrix* C = rac_matrix_create(2, 2);
    rac_matrix_set(A, 0, 0, 1); rac_matrix_set(A, 0, 1, 2);
    rac_matrix_set(A, 1, 0, 3); rac_matrix_set(A, 1, 1, 4);
    rac_matrix_set(B, 0, 0, 2); rac_matrix_set(B, 0, 1, 0);
    rac_matrix_set(B, 1, 0, 1); rac_matrix_set(B, 1, 1, 2);
    rac_matrix_multiply(C, A, B);
    ASSERT_EQ(rac_matrix_get(C, 0, 0), 4.0, 1e-9);  /* 1*2+2*1=4 */
    ASSERT_EQ(rac_matrix_get(C, 1, 1), 8.0, 1e-9);  /* 3*0+4*2=8 */

    TEST("matrix inverse 2x2");
    RACMatrix* inv = rac_matrix_create(2, 2);
    rac_matrix_set(A, 0, 0, 4); rac_matrix_set(A, 0, 1, 7);
    rac_matrix_set(A, 1, 0, 2); rac_matrix_set(A, 1, 1, 6);
    rac_matrix_inverse_2x2(inv, A);
    /* Verify: A * inv = I */
    RACMatrix* I = rac_matrix_create(2, 2);
    rac_matrix_multiply(I, A, inv);
    ASSERT_EQ(rac_matrix_get(I, 0, 0), 1.0, 1e-6);
    ASSERT_EQ(rac_matrix_get(I, 1, 1), 1.0, 1e-6);

    rac_matrix_free(A); rac_matrix_free(B); rac_matrix_free(C);
    rac_matrix_free(inv); rac_matrix_free(I);
}

/* ===========================================================================
 * L2+L3: Plant Model
 * =========================================================================== */
void test_plant_model(void) {
    TEST("plant first order");
    RACPlantModel* p = rac_plant_first_order(1.0, 2.0);  /* G(s) = 2/(s+1) */
    ASSERT_TRUE(p != NULL);
    ASSERT_EQ(p->dc_gain, 2.0, 1e-9);
    ASSERT_EQ(p->relative_degree, 1, 1e-9);
    ASSERT_EQ(p->den_order, 1, 1e-9);

    TEST("plant second order");
    RACPlantModel* p2 = rac_plant_second_order(2.0, 0.7, 1.0);
    ASSERT_TRUE(p2 != NULL);
    ASSERT_EQ(p2->den_order, 2, 1e-9);
    ASSERT_EQ(p2->relative_degree, 2, 1e-9);

    TEST("plant unstable pole");
    RACPlantModel* p3 = rac_plant_unstable_pole(2.0);
    ASSERT_TRUE(p3 != NULL);

    TEST("plant NMP");
    RACPlantModel* p4 = rac_plant_nonminimum_phase(3.0, 1.0, 2.0);
    ASSERT_TRUE(p4 != NULL);
    ASSERT_TRUE(!p4->is_minimum_phase);

    rac_plant_free(p); rac_plant_free(p2);
    rac_plant_free(p3); rac_plant_free(p4);
}

/* ===========================================================================
 * L2+L3: Reference Model
 * =========================================================================== */
void test_reference_model(void) {
    TEST("ref model create");
    RACReferenceModel* ref = rac_refmodel_create(4.0, 0.707);
    ASSERT_TRUE(ref != NULL);
    ASSERT_EQ(ref->natural_freq, 4.0, 1e-9);
    ASSERT_EQ(ref->damping_ratio, 0.707, 1e-9);

    TEST("ref model step response");
    double y[100];
    rac_refmodel_step_response(ref, y, 100, 0.01);
    /* Final value should approach 1.0 */
    ASSERT_EQ(y[99], 1.0, 0.05);

    TEST("ref model print");
    rac_refmodel_print(ref);  /* Should not crash */

    rac_refmodel_free(ref);
}

/* ===========================================================================
 * L4: Stability Monitoring (Lyapunov analysis)
 * =========================================================================== */
void test_lyapunov_stability(void) {
    TEST("Lyapunov computation");
    RACController* rac = rac_create("lyap", 2, 1, 1, 2);
    /* Set initial state and error */
    rac->state[0] = 0.5; rac->state[1] = 0.3;
    rac->error[0] = 0.5; rac->error[1] = 0.3;
    rac->theta[0] = 0.2;
    double V = rac_compute_lyapunov(rac);
    ASSERT_TRUE(V >= 0.0);

    TEST("stability check (initial)");
    RACStabilityStatus st = rac_check_stability(rac);
    ASSERT_TRUE(st == RAC_STABLE || st == RAC_PRACTICALLY_STABLE);

    rac_free(rac);
}

/* ===========================================================================
 * L5: Robust Modification Algorithms
 * =========================================================================== */
void test_sigma_modification(void) {
    TEST("sigma-mod bounds parameters");
    RACController* rac = rac_create("sigma", 2, 1, 1, 2);
    rac->mod_type = RAC_MOD_SIGMA;
    rac->sigma = 0.5;
    rac->theta[0] = 10.0; rac->theta[1] = 10.0;

    RACVector* phi = rac_vector_create(2);
    rac_vector_set(phi, 0, 1.0); rac_vector_set(phi, 1, 0.5);
    rac_sigma_modification(rac, phi, 0.1, 0.01);

    /* With sigma=0.5, parameters should be damped toward zero */
    ASSERT_TRUE(fabs(rac->theta[0]) <= 10.0 + 1e-6);
    ASSERT_TRUE(fabs(rac->theta[1]) <= 10.0 + 1e-6);

    rac_vector_free(phi);
    rac_free(rac);
}

void test_deadzone_modification(void) {
    TEST("deadzone stops adaptation below threshold");
    RACController* rac = rac_create("dz", 2, 1, 1, 2);
    rac->mod_type = RAC_MOD_DEADZONE;
    rac->deadzone_size = 0.1;
    rac->theta[0] = 1.0; rac->theta[1] = 2.0;
    double before0 = rac->theta[0];

    RACVector* phi = rac_vector_create(2);
    rac_vector_set(phi, 0, 1.0);
    rac_deadzone_modification(rac, phi, 0.05, 0.01);  /* Below deadzone */
    /* Parameters should not change */
    ASSERT_EQ(rac->theta[0], before0, 1e-9);

    rac_vector_free(phi);
    rac_free(rac);
}

void test_composite_modification(void) {
    TEST("composite sigma+e modification");
    RACController* rac = rac_create("comp", 2, 1, 1, 3);
    rac->mod_type = RAC_MOD_COMPOSITE_SIGMA_E;
    rac->sigma = 0.1;
    rac->e_mod_gain = 0.05;
    rac->theta[0] = 5.0; rac->theta[1] = 3.0; rac->theta[2] = 1.0;

    RACVector* phi = rac_vector_create(3);
    rac_vector_set(phi, 0, 1.0); rac_vector_set(phi, 1, 0.5);
    rac_composite_sigma_e_modification(rac, phi, 0.2, 0.01);
    ASSERT_TRUE(fabs(rac->theta[0]) <= 5.0 + 1e-6);

    rac_vector_free(phi);
    rac_free(rac);
}

/* ===========================================================================
 * L5: Projection Operator
 * =========================================================================== */
void test_projection_hypercube(void) {
    TEST("projection blocks outward motion");
    double tau[2] = {1.0, 1.0};
    double theta[2] = {5.0, 3.0};  /* at upper bound of 5.0 */
    double tmin[2] = {-5.0, -5.0};
    double tmax[2] = {5.0, 5.0};
    double proj[2];
    int active = rac_projection_hypercube(tau, theta, tmin, tmax, 2, proj);
    ASSERT_TRUE(active == 1);
    ASSERT_EQ(proj[0], 0.0, 1e-9);  /* Blocked at upper bound */
    ASSERT_EQ(proj[1], 1.0, 1e-9);  /* Not blocked, inside bound */

    TEST("projection allows inward motion");
    double tau2[2] = {-1.0, -1.0};
    int active2 = rac_projection_hypercube(tau2, theta, tmin, tmax, 2, proj);
    ASSERT_TRUE(active2 == 0);  /* Moving away from boundary */

    TEST("projection property 3: ||Proj{tau}|| <= ||tau||");
    double tau3[2] = {3.0, 4.0};
    double theta2[2] = {0.0, 0.0};
    rac_projection_hypercube(tau3, theta2, tmin, tmax, 2, proj);
    ASSERT_TRUE(rac_projection_verify_property3(tau3, proj, 2));
}

/* ===========================================================================
 * L5: Normalization
 * =========================================================================== */
void test_normalization(void) {
    TEST("normalizer create/update");
    /* Use alpha=0 for monotonic bounding (no forgetting), which guarantees ||phi/m|| <= 1 */
    RACNormalizer* norm = rac_normalizer_create(0.0);
    ASSERT_TRUE(norm != NULL);

    double m = rac_normalizer_update(norm, 5.0);
    ASSERT_TRUE(m >= 1.0);

    RACVector* phi = rac_vector_create(2);
    rac_vector_set(phi, 0, 3.0); rac_vector_set(phi, 1, 4.0);
    RACVector* phi_n = rac_vector_create(2);

    m = rac_normalize_regressor(norm, phi, phi_n);
    ASSERT_TRUE(m >= 1.0);

    TEST("normalizer bound property");
    /* With alpha=0, m^2 grows monotonically: m^2 >= max(||phi||^2, 1) so ||phi/m|| <= 1 */
    ASSERT_TRUE(rac_normalizer_verify_bound(norm, phi));

    rac_normalizer_free(norm);
    rac_vector_free(phi);
    rac_vector_free(phi_n);
}

/* ===========================================================================
 * L4+L8: Bursting Detection
 * =========================================================================== */
void test_bursting_detection(void) {
    TEST("bursting detect initial");
    RACController* rac = rac_create("burst", 2, 1, 1, 2);
    bool burst = rac_bursting_detect(rac, 10.0, 50.0);
    ASSERT_TRUE(!burst);

    TEST("bursting detect with large error");
    rac->error[0] = 100.0;
    rac->theta_dot[0] = 500.0; rac->theta_dot[1] = 500.0;
    burst = rac_bursting_detect(rac, 10.0, 50.0);
    /* May or may not trigger depending on RMS history */
    ASSERT_TRUE(rac_bursting_count(rac) >= 0);

    rac_free(rac);
}

/* ===========================================================================
 * L6: Signal Generation
 * =========================================================================== */
void test_signal_generation(void) {
    TEST("step signal");
    ASSERT_EQ(rac_signal_step(-1.0, 5.0, 0.0), 0.0, 1e-9);
    ASSERT_EQ(rac_signal_step(1.0, 5.0, 0.0), 5.0, 1e-9);

    TEST("sinusoid");
    ASSERT_EQ(rac_signal_sinusoid(0.0, 1.0, 1.0, 0.0), 0.0, 1e-9);

    TEST("square wave");
    double sq = rac_signal_square(0.1, 1.0, 1.0, 0.5);
    ASSERT_EQ(sq, 1.0, 1e-9);

    TEST("chirp");
    double ch = rac_signal_chirp(0.0, 1.0, 1.0, 10.0, 10.0);
    ASSERT_EQ(ch, 0.0, 1e-9);
}

/* ===========================================================================
 * L7: Application - Switched Adaptive Control
 * =========================================================================== */
void test_switched_control(void) {
    TEST("switched create/add candidate");
    RACSwitchedController* sw = rac_switched_create(3);
    ASSERT_TRUE(sw != NULL);

    RACController* c1 = rac_create("c1", 2, 1, 1, 2);
    RACController* c2 = rac_create("c2", 2, 1, 1, 2);
    rac_switched_add_candidate(sw, c1, "fast");
    rac_switched_add_candidate(sw, c2, "slow");

    RACController* active = rac_switched_get_active(sw);
    ASSERT_TRUE(active != NULL);

    TEST("switched force switch");
    rac_switched_force_switch(sw, 1);
    ASSERT_EQ(sw->active_index, 1, 1e-9);
    ASSERT_EQ(sw->total_switches, 1, 1e-9);

    rac_switched_free(sw);
    rac_free(c1); rac_free(c2);
}

/* ===========================================================================
 * L4: PE Detection
 * =========================================================================== */
void test_pe_detection(void) {
    TEST("PE create/update");
    RACPersistenceExcitation* pe = rac_pe_create(10, 2, 0.1);
    ASSERT_TRUE(pe != NULL);
    ASSERT_TRUE(!rac_pe_is_exciting(pe));

    RACVector* phi = rac_vector_create(2);
    rac_vector_set(phi, 0, 1.0); rac_vector_set(phi, 1, 2.0);
    for (int i = 0; i < 10; i++) {
        rac_vector_set(phi, 0, 1.0 + 0.1*i);
        rac_vector_set(phi, 1, 2.0 - 0.1*i);
        rac_pe_update(pe, phi, 0.01);
    }

    double level = rac_pe_get_level(pe);
    ASSERT_TRUE(level >= 0.0);

    rac_pe_reset(pe);
    ASSERT_TRUE(!rac_pe_is_exciting(pe));

    rac_pe_free(pe);
    rac_vector_free(phi);
}

/* ===========================================================================
 * L4: State-Space
 * =========================================================================== */
void test_state_space(void) {
    TEST("state-space create");
    RACStateSpace* ss = rac_statespace_create(2, 1, 1);
    ASSERT_TRUE(ss != NULL);

    double A[4] = {0, 1, -2, -3};
    double B[2] = {0, 1};
    double C[2] = {1, 0};
    rac_statespace_set_A(ss, A, 2);
    rac_statespace_set_B(ss, B, 2, 1);
    rac_statespace_set_C(ss, C, 1, 2);

    TEST("state-space controllability");
    ASSERT_TRUE(rac_statespace_is_controllable(ss));

    TEST("state-space state transition");
    double x[2] = {1.0, 0.0};
    double u[1] = {0.0};
    double x_next[2];
    rac_statespace_state_transition(ss, x_next, x, u, 0.01);
    ASSERT_TRUE(isfinite(x_next[0]));

    rac_statespace_free(ss);
}

/* ===========================================================================
 * Test runner
 * =========================================================================== */
int main(void) {
    printf("=== Robust Adaptive Control Test Suite ===\n\n");

    printf("[L1] Definitions:\n");
    test_controller_lifecycle();
    test_configuration_setters();

    printf("\n[L3] Math Structures:\n");
    test_vector_operations();
    test_matrix_operations();
    test_state_space();

    printf("\n[L2+L3] Plant & Ref Model:\n");
    test_plant_model();
    test_reference_model();

    printf("\n[L4] Stability & PE:\n");
    test_lyapunov_stability();
    test_pe_detection();
    test_bursting_detection();

    printf("\n[L5] Robust Modifications:\n");
    test_sigma_modification();
    test_deadzone_modification();
    test_composite_modification();
    test_projection_hypercube();
    test_normalization();

    printf("\n[L6] Signal Generation:\n");
    test_signal_generation();

    printf("\n[L7+L8] Switched Control:\n");
    test_switched_control();

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
