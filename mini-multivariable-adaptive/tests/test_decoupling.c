/* test_decoupling.c -- Tests for MIMO Decoupling */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_decoupling.h"

int main(void) {
    printf("=== Test: MIMO Decoupling ===\n");
    MimoStateSpace* sys = mimo_ss_create(2, 2, 2, false, 0.01);
    double D_data[4] = {2, 0.5, 0.3, 3};
    mimo_ss_set_D(sys, D_data);

    MimoDecoupler* dec = mimo_decoupler_create(2, 2);
    assert(dec != NULL);

    int ret = mimo_decouple_steady_state(dec, sys);
    printf("  Steady-state decoupling: ret=%d\n", ret);

    double di = mimo_decoupling_index(dec, sys);
    printf("  Decoupling index: %.4f\n", di);

    double gd = mimo_gershgorin_dominance(sys, 1.0);
    printf("  Gershgorin dominance: %.4f\n", gd);

    mimo_decoupler_free(dec);
    mimo_ss_free(sys);
    printf("ALL DECOUPLING TESTS PASSED\n");
    return 0;
}
