/**
 * @file example_solar_mppt.c
 * @brief Example: Solar Maximum Power Point Tracking via Extremum Seeking
 *
 * Demonstrates the most commercially successful ES application: finding the
 * maximum power point (MPP) of a photovoltaic panel. The P-V characteristic
 * shifts with irradiance and temperature, requiring continuous real-time
 * optimization without a panel model.
 *
 * Uses classical ES to perturb the panel voltage and track the MPP as
 * environmental conditions change. Compares tracked power vs. theoretical
 * maximum at each operating condition.
 *
 * Knowledge: L7 Solar MPPT application, L5 Classical ES, L6 Benchmark problem.
 * Reference: Brunton et al. (2010), IEEE Trans. Power Electronics.
 */

#include "classical_es.h"
#include "discrete_es.h"
#include <stdio.h>
#include <math.h>

/* Simulated irradiance levels (W/m^2): morning to noon */
static const double irradiance_profile[] = {400, 600, 800, 1000, 900, 700, 500};
static const int profile_len = 7;

int main(void)
{
    printf("=== Extremum Seeking: Solar MPPT ===\n\n");
    printf("Panel: 250W class, Voc?37V, Isc?8.5A at STC\n");
    printf("Simulating irradiance change from morning to noon\n\n");

    /* Configure classical ES for MPPT */
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 5.0, 0.001);
    cfg.dither_amplitude = 0.5;     /* Voltage perturbation (V) */
    cfg.adapt_gain = 2.0;
    cfg.mode = ES_MODE_MINIMIZE;    /* Minimize -P(V) = maximize P(V) */

    es_controller_t *ctrl = es_classical_create(&cfg);
    /* Start from Voc (open circuit, P=0) and track down to MPP */
    ctrl->theta_hat = 37.0;

    printf("Irradiance   V_mpp_true   V_tracked   P_tracked   P_theoretical   Efficiency\n");
    printf("(W/m2)       (V)          (V)         (W)         (W)             (%%)\n");
    printf("----------   ----------   ---------   ---------   -------------   ----------\n");

    for (int seg = 0; seg < profile_len; seg++) {
        double G = irradiance_profile[seg];

        /* Update panel parameters for this irradiance level.
         * I_sc scales linearly with G; I_max at STC (1000 W/m2) is ~8A */
        double I_max = 8.0 * G / 1000.0;
        double alpha = 1e-9;
        double beta  = 0.03;
        double panel_params[] = {I_max, alpha, beta};

        /* Theoretical MPP: approximate solution of dP/dV=0
         * P(V) = V*(I_max - alpha*exp(beta*V))
         * dP/dV = I_max - alpha*exp(beta*V) - alpha*beta*V*exp(beta*V) = 0 */
        double V_mpp_true = 0.0;
        {
            /* Simple bisection to find theoretical MPP voltage */
            double V_lo = 0.0, V_hi = 40.0;
            for (int iter = 0; iter < 60; iter++) {
                double V_mid = (V_lo + V_hi) / 2.0;
                double I = I_max - alpha * exp(beta * V_mid);
                double dI = -alpha * beta * exp(beta * V_mid);
                double dP = I + V_mid * dI;
                if (dP > 0.0) V_lo = V_mid;
                else V_hi = V_mid;
            }
            V_mpp_true = (V_lo + V_hi) / 2.0;
        }

        /* Run ES for this irradiance segment (2 seconds real-time) */
        es_set_cost_function(ctrl, es_cost_solar_mppt, panel_params);
        es_classical_run(ctrl, 2.0, es_cost_solar_mppt, panel_params);

        double V_tracked = ctrl->theta_hat;
        double P_tracked = -ctrl->cost; /* cost = -P */

        /* Theoretical max power at this irradiance */
        double P_theoretical = V_mpp_true
            * (I_max - alpha * exp(beta * V_mpp_true));

        double efficiency = (P_theoretical > 0.0)
            ? (P_tracked / P_theoretical * 100.0) : 0.0;

        printf("%-12.0f  %-10.3f  %-10.3f  %-9.2f  %-13.2f  %-10.1f\n",
               G, V_mpp_true, V_tracked, P_tracked, P_theoretical, efficiency);
    }

    printf("\n=== Summary ===\n");
    printf("ES tracks MPP across varying irradiance without a panel model.\n");
    printf("This model-free approach adapts to partial shading, aging, and\n");
    printf("temperature changes that alter the P-V curve shape.\n");

    es_classical_destroy(ctrl);
    return 0;
}
