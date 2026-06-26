/* example_self_tuning.c -- Self-Tuning Regulator Demo */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_str.h"

int main(void) {
    printf("=== Self-Tuning Regulator Example ===\n\n");
    MimoSTRController* str = mimo_str_create(2, 2, 3, 3, 1, 2);
    assert(str);

    double poles[4] = {0.5, 0.5, 0.6, 0.6};
    mimo_str_set_poles(str, poles, 4);

    /* Solve Diophantine for minimum variance */
    double A_poly[4] = {1.0, -0.8, 0.15, -0.01};
    double E_poly[2], F_poly[3];
    int deg_E, deg_F;
    mimo_str_solve_diophantine(A_poly, 3, 2, E_poly, &deg_E, F_poly, &deg_F);
    printf("Diophantine solution: E=%d, F=%d\n", deg_E, deg_F);

    /* MV control */
    double y[2] = {1.0, 0.5}, u[2] = {0, 0};
    mimo_str_estimate_update(str, y, u, MIMO_EST_RLS, 0.98);
    mimo_str_mv_control(str, y, u);
    printf("MV control: u = [%.4f, %.4f]\n", u[0], u[1]);

    /* GMV control */
    double w[2] = {1.0, 0.5};
    mimo_str_gmv_control(str, y, w, u, 0.1);
    printf("GMV control: u = [%.4f, %.4f]\n", u[0], u[1]);

    double margin = mimo_str_stability_margin(str);
    printf("Stability margin: %.4f\n", margin);

    mimo_str_free(str);
    printf("\nExample complete.\n");
    return 0;
}
