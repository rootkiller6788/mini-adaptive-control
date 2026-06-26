/* GPC Example: Generalized Predictive Control
 * Demonstrates multi-step predictive control with:
 *   - CARIMA model identification
 *   - Dynamic matrix G construction
 *   - Receding horizon optimal control via Cholesky
 * Ref: Clarke, Mohtadi & Tuffs (1987), Automatica, 23(2).
 */
#include "dac_core.h"
#include "dac_rls.h"
#include "dac_str.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    /* Plant: 2nd order with delay */
    int n = 2, m = 1, p = 1;
    DACStateSpace* plant = dac_ss_create(n, m, p);
    double A_p[] = {1.5, 1.0, -0.7, 0.0};
    double B_p[] = {1.0, 0.0};
    double C_p[] = {1.0, 0.0};
    dac_ss_set_A(plant, A_p);
    dac_ss_set_B(plant, B_p);
    dac_ss_set_C(plant, C_p);

    /* GPC configuration */
    int na = 2, nb = 1, delay = 1;
    int N1 = 1, N2 = 10, Nu = 3;
    double lambda = 0.1;
    DACGPConfig* gpc = dac_gpc_init(na, nb, delay, N1, N2, Nu, lambda);
    if (!gpc) { printf("GPC init failed\n"); return 1; }

    /* Estimate plant for GPC model */
    double A_est[] = {1.0, -0.9, 0.2};
    double B_est[] = {0.1, 0.05};
    dac_gpc_build_matrices(gpc, A_est, na, B_est, nb, delay);

    printf("=== GPC Configuration ===\n");
    printf("Horizons: N1=%d, N2=%d, Nu=%d\n", gpc->N1, gpc->N2, gpc->Nu);
    printf("Lambda: %.3f\n", gpc->lambda);

    /* I/O buffers */
    DACRingBuffer* y_buf = dac_buffer_create(30);
    DACRingBuffer* u_buf = dac_buffer_create(30);
    dac_buffer_push(y_buf, 0.0);
    dac_buffer_push(u_buf, 0.0);

    int N = 300;
    double r = 1.0;
    double* y_log = (double*)malloc(N * sizeof(double));
    double* u_log = (double*)malloc(N * sizeof(double));

    for (int k = 0; k < N; k++) {
        double y = plant->y[0];
        if (y != y) y = 0.0; /* NaN guard */
        y_log[k] = y;

        double u = dac_gpc_step(gpc, y, r, u_buf, y_buf);
        u_log[k] = u;

        double u_arr[] = {u};
        double y_arr[1] = {0.0};
        dac_ss_step(plant, u_arr, y_arr);

        dac_buffer_push(y_buf, y);
        dac_buffer_push(u_buf, u);
    }

    printf("=== GPC Simulation Results ===\n");
    printf("Final output: %.4f (ref: %.4f)\n", y_log[N-1], r);
    printf("Final control: %.4f\n", u_log[N-1]);
    double ise = 0.0;
    for (int k = 10; k < N; k++) {
        double e = y_log[k] - r;
        ise += e * e;
    }
    printf("ISE (k>10): %.6f\n", ise);

    free(y_log); free(u_log);
    dac_buffer_free(y_buf); dac_buffer_free(u_buf);
    dac_gpc_free(gpc);
    dac_ss_free(plant);
    printf("\nGPC Example Complete.\n");
    return 0;
}
