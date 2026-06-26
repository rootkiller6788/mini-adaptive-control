/* MRAC Example: Adaptive tracking of a 2nd-order plant
 * Reference model: omega_n=2 rad/s, zeta=0.7
 * Plant: unknown varying parameters
 * Demonstrates gradient-based MRAC with MIT rule.
 */
#include "dac_core.h"
#include "dac_mrac.h"
#include "dac_rls.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    int n = 2, m = 1, p = 1;
    DACStateSpace* plant = dac_ss_create(n, m, p);
    double A_data[] = {1.5, 1.0, -0.7, 0.0};
    double B_data[] = {1.0, 0.0};
    double C_data[] = {1.0, 0.0};
    double x0[] = {0.0, 0.0};
    dac_ss_set_A(plant, A_data);
    dac_ss_set_B(plant, B_data);
    dac_ss_set_C(plant, C_data);
    dac_ss_set_x0(plant, x0);

    DACReferenceModel* ref = dac_mrac_ref_create(2.0, 0.7, 0.01, 1.0);
    DACAdaptiveController* ctrl = dac_controller_create(4, DAC_MRAC_GRADIENT);
    dac_controller_set_estimator(ctrl, DAC_EST_RLS);
    dac_controller_set_ref_model(ctrl, ref);
    dac_controller_set_Ts(ctrl, 0.01);

    int N = 500;
    double* y_hist = (double*)malloc(N * sizeof(double));
    double* u_hist = (double*)malloc(N * sizeof(double));
    double* r_sig = (double*)malloc(N * sizeof(double));
    for (int k = 0; k < N; k++)
        r_sig[k] = (k > 50) ? 1.0 : 0.0;

    dac_mrac_simulate(ctrl, plant, r_sig, N, y_hist, u_hist);

    double ise = 0.0;
    for (int k = 50; k < N; k++) {
        double e = y_hist[k] - r_sig[k];
        ise += e * e;
    }
    printf("=== MRAC Simulation Results ===\n");
    printf("Final tracking error: %.6f\n", y_hist[N-1] - r_sig[N-1]);
    printf("ISE (after t=50): %.6f\n", ise);
    printf("Controller params: ");
    for (int i = 0; i < 4 && i < ctrl->n_params; i++)
        printf("%.4f ", ctrl->theta[i]);
    printf("\n");
    printf("Parameter error: %.6f\n", ctrl->parameter_error);
    printf("Adaptive state: %d\n", ctrl->state);

    free(y_hist); free(u_hist); free(r_sig);
    dac_controller_free(ctrl);
    dac_mrac_ref_free(ref);
    dac_ss_free(plant);
    printf("\nMRAC Example Complete.\n");
    return 0;
}
