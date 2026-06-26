/* test_core.c -- Tests for MIMO Core (state-space, linear algebra, RGA) */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"

static int test_ss_create_free(void) {
    MimoStateSpace* sys = mimo_ss_create(2, 2, 2, false, 0.01);
    assert(sys != NULL);
    assert(sys->n == 2 && sys->m == 2 && sys->p == 2);
    mimo_ss_free(sys);
    return 0;
}

static int test_mat_inverse(void) {
    double A[9] = {4,0,0, 0,4,0, 0,0,4};
    double Ai[9];
    int ret = mimo_mat_inverse(A, 3, Ai);
    assert(ret == 0);
    assert(fabs(Ai[0] - 0.25) < 1e-10);
    assert(fabs(Ai[4] - 0.25) < 1e-10);
    return 0;
}

static int test_mat_determinant(void) {
    double A[4] = {2,0,0,3};
    double det = mimo_mat_determinant(A, 2);
    assert(fabs(det - 6.0) < 1e-10);
    return 0;
}

static int test_eigenvalues(void) {
    double A[4] = {2,0,0,3};
    double er[2], ei[2];
    int ret = mimo_eigenvalues(A, 2, er, ei);
    assert(ret == 0);
    assert(fabs(er[0] - 2.0) < 1e-10 || fabs(er[0] - 3.0) < 1e-10);
    return 0;
}

static int test_hurwitz(void) {
    double A[4] = {-2, 0, 0, -3};
    bool h = mimo_is_hurwitz(A, 2);
    assert(h == true);
    return 0;
}

static int test_controllability(void) {
    MimoStateSpace* sys = mimo_ss_create(2, 1, 1, true, 0.1);
    double A_data[4] = {1,1, 0,1};
    double B_data[2] = {0,1};
    mimo_ss_set_A(sys, A_data);
    mimo_ss_set_B(sys, B_data);
    bool ctrl = mimo_ss_is_controllable(sys);
    assert(ctrl == true);
    mimo_ss_free(sys);
    return 0;
}

static int test_rga(void) {
    MimoStateSpace* sys = mimo_ss_create(2, 2, 2, false, 0.01);
    double A_data[4] = {-1,0, 0,-1};
    double D_data[4] = {2,1, 0.5,3};
    mimo_ss_set_A(sys, A_data);
    mimo_ss_set_D(sys, D_data);
    MimoRGA* rga = mimo_rga_compute(sys);
    assert(rga != NULL);
    double coupling = mimo_niederlinski_index(sys);
    printf("  NI = %.4f\n", coupling);
    mimo_rga_free(rga);
    mimo_ss_free(sys);
    return 0;
}

int main(void) {
    printf("=== Test: MIMO Core ===\n");
    assert(test_ss_create_free() == 0);
    assert(test_mat_inverse() == 0);
    assert(test_mat_determinant() == 0);
    assert(test_eigenvalues() == 0);
    assert(test_hurwitz() == 0);
    assert(test_controllability() == 0);
    assert(test_rga() == 0);
    printf("ALL CORE TESTS PASSED\n");
    return 0;
}
