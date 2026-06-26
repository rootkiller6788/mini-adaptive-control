/* example_decoupling.c -- MIMO Decoupling Demo */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_decoupling.h"

int main(void) {
    printf("=== MIMO Decoupling Example ===\n\n");
    MimoStateSpace* sys = mimo_ss_create(3, 3, 3, false, 0.01);
    double D[9] = {2, 0.5, 0.1, 0.3, 3, 0.2, 0.1, 0.4, 2.5};
    double A[9] = {-1,0,0, 0,-2,0, 0,0,-1.5};
    mimo_ss_set_A(sys, A);
    mimo_ss_set_D(sys, D);

    MimoRGA* rga = mimo_rga_compute(sys);
    printf("RGA Analysis:\n");
    mimo_rga_print(rga);
    MimoCouplingClass cc = mimo_classify_coupling(rga);
    printf("Coupling: %d\n\n", cc);

    MimoDecoupler* dec = mimo_decoupler_create(3, 3);
    mimo_decouple_steady_state(dec, sys);
    printf("Steady-state decoupling index: %.4f\n", dec->decoupling_index);

    mimo_decouple_simplified(dec, sys);
    printf("Simplified decoupling index: %.4f\n", dec->decoupling_index);

    double gd = mimo_gershgorin_dominance(sys, 1.0);
    printf("Gershgorin dominance: %.4f\n", gd);

    /* Loop pairing */
    int in2out[3], out2in[3];
    mimo_rga_pairing(rga, in2out, out2in);
    printf("Pairing: in->out = [%d, %d, %d]\n", in2out[0], in2out[1], in2out[2]);

    mimo_rga_free(rga);
    mimo_decoupler_free(dec);
    mimo_ss_free(sys);
    printf("\nExample complete.\n");
    return 0;
}
