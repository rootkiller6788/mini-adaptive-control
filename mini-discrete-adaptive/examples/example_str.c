/* STR Example: Self-Tuning Pole Placement Regulator
 * Demonstrates indirect adaptive control cycle:
 *   1. Estimate plant params (RLS)
 *   2. Design controller (pole placement via Diophantine)
 *   3. Apply control
 * Repeat each sampling period.
 * Ref: Astrom & Wittenmark (1973), Wellstead et al. (1979).
 */
#include "dac_core.h"
#include "dac_rls.h"
#include "dac_str.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    /* Unknown plant: y(k) = 1.5 y(k-1) - 0.7 y(k-2) + u(k-1) + 0.5 u(k-2) */
    int n = 2, m = 1, p = 1;
    DACStateSpace* plant = dac_ss_create(n, m, p);
    double A_p[] = {1.5, 1.0, -0.7, 0.0};
    double B_p[] = {1.0, 0.0};
    double C_p[] = {1.0, 0.0};
    double x0[] = {0.0, 0.0};
    dac_ss_set_A(plant, A_p);
    dac_ss_set_B(plant, B_p);
    dac_ss_set_C(plant, C_p);
    dac_ss_set_x0(plant, x0);

    /* RLS estimator for [a1, a2, b0, b1] */
    DACParameterEstimate* est = dac_rls_init(4, NULL, 1000.0, 0.98);

    /* I/O buffers */
    DACRingBuffer* y_buf = dac_buffer_create(20);
    DACRingBuffer* u_buf = dac_buffer_create(20);

    int N = 500;
    double Ts = 0.05;
    double r = 1.0;
    double* y_log = (double*)malloc(N * sizeof(double));
    double* u_log = (double*)malloc(N * sizeof(double));
    double* e_log = (double*)malloc(N * sizeof(double));

    DACDiophantineResult design;
    memset(&design, 0, sizeof(design));
    int redesign_count = 0;

    for (int k = 0; k < N; k++) {
        /* Measure output */
        double y = plant->y[0];
        y_log[k] = y;
        e_log[k] = r - y;

        /* Build regression vector */
        double phi[4];
        phi[0] = -dac_buffer_get(y_buf, 0);
        phi[1] = -dac_buffer_get(y_buf, 1);
        phi[2] = dac_buffer_get(u_buf, 1);
        phi[3] = dac_buffer_get(u_buf, 2);

        /* RLS update */
        dac_rls_update(est, phi, y);

        /* Redesign controller periodically or when estimate changes */
        double theta[4];
        dac_rls_get_theta(est, theta);
        if (k % 50 == 0 || !design.solvable) {
            if (design.solvable) dac_diophantine_free(&design);
            double A_est[] = {1.0, -theta[0], -theta[1]};
            double B_est[] = {theta[2], theta[3]};
            design = dac_str_pole_placement(A_est, 2, B_est, 1, 1,
                                             2.0, 0.7, 0.3, Ts);
            redesign_count++;
        }

        /* Compute control */
        double u;
        if (design.solvable) {
            u = dac_str_apply_control(&design, y_buf, u_buf, r);
        } else {
            u = r; /* Fallback */
        }
        u_log[k] = u;

        /* Apply to plant */
        double u_arr[] = {u};
        double y_arr[1];
        dac_ss_step(plant, u_arr, y_arr);
        dac_buffer_push(y_buf, y);
        dac_buffer_push(u_buf, u);
    }

    printf("=== STR Pole Placement Results ===\n");
    printf("Steps: %d, Redesigns: %d\n", N, redesign_count);
    printf("Final output: %.4f (ref: %.4f)\n", y_log[N-1], r);
    printf("Final error: %.6f\n", e_log[N-1]);
    printf("Estimated params: ");
    for (int i = 0; i < 4; i++) printf("%.4f ", est->theta[i]);
    printf("\n");

    if (design.solvable) dac_diophantine_free(&design);
    free(y_log); free(u_log); free(e_log);
    dac_buffer_free(y_buf); dac_buffer_free(u_buf);
    dac_rls_free(est);
    dac_ss_free(plant);
    printf("\nSTR Example Complete.\n");
    return 0;
}
