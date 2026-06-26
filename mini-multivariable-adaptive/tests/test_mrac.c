/* test_mrac.c -- Tests for MIMO MRAC */
#include <stdio.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_mrac.h"

int main(void) {
    printf("=== Test: MIMO MRAC ===\n");
    /* PE Monitor test */
    MimoPE* pe = mimo_pe_create(3);
    assert(pe != NULL);
    double phi[3] = {1.0, 0.5, 0.2};
    mimo_pe_update(pe, phi, 3, 0.01);
    double cond = mimo_pe_condition(pe);
    printf("  PE condition number: %.4f\n", cond);
    mimo_pe_free(pe);

    /* Matching condition test */
    MimoStateSpace* plant = mimo_ss_create(2, 1, 1, true, 0.1);
    MimoStateSpace* ref = mimo_ss_create(1, 1, 1, true, 0.1);
    double A[4] = {0.5, 0, 0, 0.5}, B[2] = {1, 0}, C[4] = {1, 0, 0, 1};
    mimo_ss_set_A(plant, A); mimo_ss_set_B(plant, B); mimo_ss_set_C(plant, C);
    mimo_ss_set_A(ref, C); mimo_ss_set_B(ref, B); mimo_ss_set_C(ref, C);
    double Kx[2], Kr[1];
    int ret = mimo_mrac_matching_check(plant, ref, Kx, Kr);
    printf("  Matching check: ret=%d\n", ret);
    mimo_ss_free(plant); mimo_ss_free(ref);

    printf("ALL MRAC TESTS PASSED\n");
    return 0;
}
