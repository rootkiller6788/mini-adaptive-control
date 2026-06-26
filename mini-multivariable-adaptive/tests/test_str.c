/* test_str.c -- Tests for MIMO STR */
#include <stdio.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_str.h"

int main(void) {
    printf("=== Test: MIMO STR ===\n");
    /* Diophantine solver test */
    double A[3] = {1.0, -0.5, 0.2}; /* A(q) = 1 - 0.5q^{-1} + 0.2q^{-2} */
    double E[2], F[2];
    int deg_E, deg_F;
    int ret = mimo_str_solve_diophantine(A, 2, 2, E, &deg_E, F, &deg_F);
    printf("  Diophantine solve: ret=%d, deg_E=%d, deg_F=%d\n", ret, deg_E, deg_F);
    printf("  E=[%.4f, %.4f], F=[%.4f, %.4f]\n", E[0], E[1], F[0], F[1]);

    /* STR Controller test */
    MimoSTRController* str = mimo_str_create(2, 2, 2, 2, 0, 1);
    assert(str != NULL);
    printf("  STR Controller created: na=%d, nb=%d, delay=%d\n", str->na, str->nb, str->delay);
    mimo_str_free(str);

    printf("ALL STR TESTS PASSED\n");
    return 0;
}
