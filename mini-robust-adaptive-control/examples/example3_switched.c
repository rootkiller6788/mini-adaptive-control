/*
 * Example 3: Switched Multiple-Model Adaptive Control
 *
 * Demonstrates multiple-model switching with hysteresis for a plant
 * with large parametric uncertainty. Three candidate controllers are
 * maintained, each tuned for a different operating regime.
 *
 * Plant: G(s) = k/(s + a) where k in [0.5, 3.0], a in [0.2, 2.0]
 * Candidates:
 *   "Slow"  - tuned for a=2.0, k=0.5 (conservative)
 *   "Nominal" - tuned for a=1.0, k=1.5 (expected)
 *   "Fast"  - tuned for a=0.2, k=3.0 (aggressive)
 *
 * The switching logic selects the controller that minimizes the
 * tracking error cost function with hysteresis to prevent chattering.
 *
 * Ref: Morse (1996), "Supervisory Control of Families of Linear
 *      Set-Point Controllers", IEEE TAC 41(9), 1413-1431.
 */

#include "rac_core.h"
#include "rac_switched.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static double ref_signal(double t) {
    /* Multi-step reference for challenging tracking */
    if (t < 5.0) return 1.0;
    if (t < 10.0) return 3.0;
    if (t < 15.0) return 0.5;
    return 2.0;
}

int main(void) {
    printf("=== Example 3: Switched Multiple-Model Adaptive Control ===\n\n");

    /* Create switched controller with 3 candidates */
    RACSwitchedController* sw = rac_switched_create(3);
    if (!sw) { printf("Failed to create switched controller.\n"); return 1; }

    /* Configure hysteresis switching */
    sw->hysteresis_constant = 0.15;
    sw->dwell_time = 0.1;
    sw->use_hysteresis = true;
    sw->use_dwell_time = true;

    /* Candidate 1: "Slow" - conservative tuning for low-gain plant */
    RACController* c_slow = rac_create("slow", 1, 1, 1, 2);
    c_slow->adapt_gain = 0.5;
    c_slow->sigma = 0.1;
    c_slow->mod_type = RAC_MOD_SIGMA;
    c_slow->theta[0] = 0.5;
    c_slow->theta[1] = 2.0;
    rac_switched_add_candidate(sw, c_slow, "slow");

    /* Candidate 2: "Nominal" - expected operating point */
    RACController* c_nom = rac_create("nominal", 1, 1, 1, 2);
    c_nom->adapt_gain = 2.0;
    c_nom->sigma = 0.2;
    c_nom->mod_type = RAC_MOD_SIGMA;
    c_nom->theta[0] = 1.0;
    c_nom->theta[1] = 1.5;
    rac_switched_add_candidate(sw, c_nom, "nominal");

    /* Candidate 3: "Fast" - aggressive for high-gain plant */
    RACController* c_fast = rac_create("fast", 1, 1, 1, 2);
    c_fast->adapt_gain = 5.0;
    c_fast->sigma = 0.05;
    c_fast->mod_type = RAC_MOD_E_MOD;
    c_fast->e_mod_gain = 0.02;
    c_fast->theta[0] = 3.0;
    c_fast->theta[1] = 0.2;
    rac_switched_add_candidate(sw, c_fast, "fast");

    printf("Controller bank:\n");
    printf("  [0] slow     - adapt_gain=0.5, sigma=0.1\n");
    printf("  [1] nominal  - adapt_gain=2.0, sigma=0.2\n");
    printf("  [2] fast     - adapt_gain=5.0, e-mod=0.02\n\n");

    printf("Switching parameters:\n");
    printf("  Hysteresis = %.2f\n", sw->hysteresis_constant);
    printf("  Dwell time = %.2f s\n", sw->dwell_time);
    printf("  Reference: multi-step (1.0 -> 3.0 -> 0.5 -> 2.0)\n\n");

    /* Simulate */
    double dt = 0.01;
    double duration = 20.0;
    int steps = (int)(duration / dt);

    printf("  t      active  cost[0]   cost[1]   cost[2]   switches\n");
    printf("  ------  ------  --------  --------  --------  --------\n");

    double r = ref_signal(0.0);
    int last_active = -1;

    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        r = ref_signal(t);

        /* Step all controllers and select best */
        rac_switched_step(sw, dt, &r);

        int active = sw->active_index;
        if (k % 200 == 0 || active != last_active) {
            printf("  %6.2f  %6d  %8.4f  %8.4f  %8.4f  %8d",
                   t, active,
                   sw->candidates[0] ? sw->candidates[0]->current_cost : -1.0,
                   sw->candidates[1] ? sw->candidates[1]->current_cost : -1.0,
                   sw->candidates[2] ? sw->candidates[2]->current_cost : -1.0,
                   sw->total_switches);
            if (active != last_active) printf("  <-- SWITCH");
            printf("\n");
        }
        last_active = active;
    }

    /* Final state */
    printf("\n=== Final Controller States ===\n");
    rac_switched_print_state(sw);

    printf("\n=== Switch History ===\n");
    rac_switched_print_switch_history(sw);

    printf("\n=== Analysis ===\n");
    printf("Total switches: %d\n", sw->total_switches);
    if (sw->total_switches <= 5)
        printf("Good: hysteresis switching effectively prevented chattering.\n");
    else
        printf("Note: multiple switches occurred. Consider increasing hysteresis.\n");

    printf("\nKey properties demonstrated:\n");
    printf("  1. Multiple models handle large parametric uncertainty.\n");
    printf("  2. Hysteresis prevents infinite fast switching (chattering).\n");
    printf("  3. Dwell time ensures each controller has time to settle.\n");
    printf("  4. Performance-based cost selects the best controller online.\n");

    rac_switched_free(sw);
    rac_free(c_slow); rac_free(c_nom); rac_free(c_fast);
    return 0;
}
