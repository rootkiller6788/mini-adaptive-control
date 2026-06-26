#include "rac_switched.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/*
 * Switched Robust Adaptive Control -- Multiple Models with Hysteresis Switching
 *
 * When parametric uncertainty is large, a single adaptive controller may
 * not suffice. Switched (multiple-model) adaptive control maintains a bank
 * of candidate controllers, each tuned for a different operating region,
 * and switches to the best-performing one based on a cost function.
 *
 * Key Theorems:
 *
 * Theorem (Hysteresis Switching Lemma, Morse 1996, IEEE TAC 41(9)):
 *   With hysteresis constant h > 0, the number of switches in finite time
 *   is bounded if the minimum of the performance signals decreases by at
 *   least h between each switch.
 *
 * Theorem (Dwell-Time, Narendra & Balakrishnan 1997, IEEE TAC 42(2)):
 *   With minimum dwell time T_d > 0 between switches, the closed-loop
 *   system is globally stable if each fixed candidate controller
 *   stabilizes the plant and T_d is sufficiently large.
 *
 * Theorem (Multiple Models, Narendra & Xiang 2000, IEEE TAC 45(9)):
 *   Using N_fixed + N_adaptive models, the switched system achieves
 *   both transient performance (fast switching) and asymptotic convergence
 *   (adaptive models).
 *
 * This implementation supports:
 *   1. Fixed candidate controllers
 *   2. Performance-based switching with hysteresis
 *   3. Dwell-time enforcement
 *   4. Bayesian posterior update for probabilistic model selection
 *   5. Soft blending of control signals from multiple candidates
 */

/* ===========================================================================
 * RACSwitchedController Implementation
 * =========================================================================== */

RACSwitchedController* rac_switched_create(int n_candidates) {
    if (n_candidates <= 0) return NULL;
    RACSwitchedController* sw = (RACSwitchedController*)
        calloc(1, sizeof(RACSwitchedController));
    if (!sw) return NULL;
    sw->n_candidates = n_candidates;
    sw->candidates = (RACCandidateController**)calloc(n_candidates, sizeof(RACCandidateController*));
    if (!sw->candidates) { free(sw); return NULL; }
    sw->active_index = 0;
    sw->hysteresis_constant = 0.1;
    sw->dwell_time = 0.05;
    sw->time_since_last_switch = 0.0;
    sw->total_switches = 0;
    sw->cost_history = (double*)calloc(1000, sizeof(double));
    sw->cost_history_len = 0;
    sw->use_dwell_time = true;
    sw->use_hysteresis = true;
    return sw;
}

void rac_switched_free(RACSwitchedController* sw) {
    if (!sw) return;
    for (int i = 0; i < sw->n_candidates; i++) {
        if (sw->candidates[i]) {
            free(sw->candidates[i]->name);
            free(sw->candidates[i]->performance_cost);
            free(sw->candidates[i]);
        }
    }
    free(sw->candidates);
    free(sw->cost_history);
    free(sw);
}

void rac_switched_add_candidate(RACSwitchedController* sw,
                                 RACController* rac, const char* name) {
    if (!sw || !rac) return;

    /* Find first empty slot */
    int slot = -1;
    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i]) { slot = i; break; }
    }
    if (slot < 0) return;

    RACCandidateController* cand = (RACCandidateController*)
        calloc(1, sizeof(RACCandidateController));
    if (!cand) return;

    cand->index = slot;
    cand->name = name ? strdup(name) : strdup("unnamed");
    cand->rac = rac;
    cand->performance_cost = (double*)calloc(100, sizeof(double));
    cand->current_cost = DBL_MAX;
    cand->cumulative_cost = 0.0;
    cand->is_stabilizing = true;
    cand->confidence = 0.0;
    cand->times_selected = 0;

    sw->candidates[slot] = cand;
}

void rac_switched_evaluate_costs(RACSwitchedController* sw, double dt,
                                  double control_weight) {
    if (!sw) return;

    /* Performance cost J_i(t) = integral_0^t (e_i^2(tau) + rho*u_i^2(tau)) dtau
       Approximated recursively: J_i(k+1) = lambda*J_i(k) + e_i^2 + rho*u_i^2 */
    double lambda = exp(-dt); /* Forgetting factor */

    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i] || !sw->candidates[i]->rac) continue;
        RACController* rac = sw->candidates[i]->rac;

        /* Compute instantaneous cost */
        double e_sq = 0.0;
        for (int j = 0; j < rac->n_states; j++)
            e_sq += rac->error[j] * rac->error[j];

        double u_sq = 0.0;
        for (int j = 0; j < rac->n_inputs; j++)
            u_sq += rac->control_input[j] * rac->control_input[j];

        double instant_cost = e_sq + control_weight * u_sq;

        /* Recursive update with forgetting */
        sw->candidates[i]->current_cost = lambda * sw->candidates[i]->current_cost +
                                           (1.0 - lambda) * instant_cost;
        sw->candidates[i]->cumulative_cost += instant_cost * dt;
    }
}

int rac_switched_select(RACSwitchedController* sw) {
    if (!sw) return -1;

    /* Check dwell-time constraint */
    if (sw->use_dwell_time && sw->time_since_last_switch < sw->dwell_time)
        return sw->active_index;

    /* Find candidate with minimum cost */
    int best_index = sw->active_index;
    double best_cost = DBL_MAX;
    double current_active_cost = DBL_MAX;

    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i]) continue;
        double cost = sw->candidates[i]->current_cost;
        if (cost < best_cost) {
            best_cost = cost;
            best_index = i;
        }
        if (i == sw->active_index)
            current_active_cost = cost;
    }

    /* Hysteresis: only switch if new best is significantly better */
    if (sw->use_hysteresis && best_index != sw->active_index) {
        double improvement = current_active_cost - best_cost;
        if (improvement < sw->hysteresis_constant * fmax(current_active_cost, 1e-9))
            return sw->active_index;
    }

    /* Perform switch */
    if (best_index != sw->active_index) {
        sw->active_index = best_index;
        sw->time_since_last_switch = 0.0;
        sw->total_switches++;
        if (sw->candidates[best_index])
            sw->candidates[best_index]->times_selected++;
    }

    /* Record cost history */
    if (sw->cost_history_len < 1000) {
        sw->cost_history[sw->cost_history_len++] = best_cost;
    }

    return sw->active_index;
}

void rac_switched_step(RACSwitchedController* sw, double dt, const double* r) {
    if (!sw || !r) return;

    /* Step all candidate controllers */
    for (int i = 0; i < sw->n_candidates; i++) {
        if (sw->candidates[i] && sw->candidates[i]->rac) {
            rac_step(sw->candidates[i]->rac, dt, r);
        }
    }

    /* Evaluate performance */
    rac_switched_evaluate_costs(sw, dt, 0.01);

    /* Select best controller */
    rac_switched_select(sw);

    /* Update dwell timer */
    sw->time_since_last_switch += dt;
}

void rac_switched_bayesian_update(RACSwitchedController* sw,
                                   const double* measurement, int meas_dim) {
    if (!sw || !measurement || meas_dim <= 0) return;

    /* Bayesian posterior update for model probabilities.
       Each candidate i has likelihood p(y|model_i) ~ exp(-0.5 * ||y - y_pred_i||^2 / sigma^2).
       Posterior: p(model_i|y) = p(y|model_i) * p(model_i) / sum_j p(y|model_j) * p(model_j) */

    double total_weight = 0.0;
    double* likelihoods = (double*)calloc(sw->n_candidates, sizeof(double));
    double sigma_sq = 1.0; /* Measurement noise variance */

    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i] || !sw->candidates[i]->rac) {
            likelihoods[i] = 0.0;
            continue;
        }
        RACController* rac = sw->candidates[i]->rac;

        /* Predicted output = C * x */
        double error_sq = 0.0;
        for (int j = 0; j < meas_dim && j < rac->n_outputs; j++) {
            double diff = measurement[j] - rac->output[j];
            error_sq += diff * diff;
        }
        likelihoods[i] = exp(-0.5 * error_sq / sigma_sq);
        /* Prior: uniform across candidates */
        total_weight += likelihoods[i];
    }

    /* Normalize to get posterior probabilities */
    if (total_weight > 1e-15) {
        for (int i = 0; i < sw->n_candidates; i++) {
            if (sw->candidates[i])
                sw->candidates[i]->confidence = likelihoods[i] / total_weight;
        }
    }

    free(likelihoods);
}

void rac_switched_soft_blend(RACSwitchedController* sw, double* u_blended) {
    if (!sw || !u_blended) return;

    /* Blend control signals weighted by confidence */
    int m = 1; /* Assume single input for blending */
    for (int j = 0; j < m; j++) u_blended[j] = 0.0;

    double total_conf = 0.0;
    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i] || !sw->candidates[i]->rac) continue;
        total_conf += sw->candidates[i]->confidence;
    }

    if (total_conf < 1e-15) {
        /* Default to active controller */
        RACController* active = rac_switched_get_active(sw);
        if (active && m <= active->n_inputs) {
            for (int j = 0; j < m; j++)
                u_blended[j] = active->control_input[j];
        }
        return;
    }

    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i] || !sw->candidates[i]->rac) continue;
        RACController* rac = sw->candidates[i]->rac;
        double w = sw->candidates[i]->confidence / total_conf;
        for (int j = 0; j < m && j < rac->n_inputs; j++)
            u_blended[j] += w * rac->control_input[j];
    }
}

double rac_switched_compute_min_dwell(RACSwitchedController* sw) {
    if (!sw) return 0.0;
    /* Estimate minimum dwell time from the slowest closed-loop eigenvalue */
    double max_time_constant = 0.0;
    for (int i = 0; i < sw->n_candidates; i++) {
        if (sw->candidates[i] && sw->candidates[i]->rac &&
            sw->candidates[i]->rac->ref_model) {
            double ts = sw->candidates[i]->rac->ref_model->settling_time;
            if (ts > max_time_constant) max_time_constant = ts;
        }
    }
    /* Dwell time should exceed dominant time constant */
    return (max_time_constant > 0.0) ? max_time_constant * 0.1 : 0.01;
}

void rac_switched_force_switch(RACSwitchedController* sw, int new_index) {
    if (!sw || new_index < 0 || new_index >= sw->n_candidates) return;
    if (!sw->candidates[new_index]) return;
    sw->active_index = new_index;
    sw->time_since_last_switch = 0.0;
    sw->total_switches++;
    sw->candidates[new_index]->times_selected++;
}

RACController* rac_switched_get_active(RACSwitchedController* sw) {
    if (!sw) return NULL;
    if (sw->active_index < 0 || sw->active_index >= sw->n_candidates) return NULL;
    if (!sw->candidates[sw->active_index]) return NULL;
    return sw->candidates[sw->active_index]->rac;
}

RACCandidateController* rac_switched_get_candidate(RACSwitchedController* sw,
                                                     int index) {
    if (!sw || index < 0 || index >= sw->n_candidates) return NULL;
    return sw->candidates[index];
}

void rac_switched_monitor(RACSwitchedController* sw) {
    if (!sw) return;
    /* Update stabilizing flags and performance metrics for all candidates */
    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i] || !sw->candidates[i]->rac) continue;
        RACController* rac = sw->candidates[i]->rac;
        rac_monitor(rac);
        sw->candidates[i]->is_stabilizing =
            (rac->stability == RAC_STABLE || rac->stability == RAC_PRACTICALLY_STABLE);
    }
}

void rac_switched_print_state(RACSwitchedController* sw) {
    if (!sw) { printf("SwitchedController: NULL\n"); return; }
    printf("=== Switched Adaptive Controller ===\n");
    printf("  Candidates: %d  Active: %d  Total switches: %d\n",
           sw->n_candidates, sw->active_index, sw->total_switches);
    printf("  Hysteresis: %.4f  Dwell time: %.4f  Time since switch: %.4f\n",
           sw->hysteresis_constant, sw->dwell_time, sw->time_since_last_switch);
    printf("  Cost history length: %d\n", sw->cost_history_len);
    for (int i = 0; i < sw->n_candidates; i++) {
        if (!sw->candidates[i]) continue;
        RACCandidateController* c = sw->candidates[i];
        printf("  [%d] %s: cost=%.4f  cum-cost=%.4f  conf=%.3f  stable=%d  sel=%d",
               i, c->name, c->current_cost, c->cumulative_cost,
               c->confidence, c->is_stabilizing, c->times_selected);
        if (i == sw->active_index) printf("  <-- ACTIVE");
        printf("\n");
    }
}

void rac_switched_print_switch_history(RACSwitchedController* sw) {
    if (!sw) { printf("No history.\n"); return; }
    printf("=== Switch History (%d total) ===\n", sw->total_switches);
    printf("  Cost history (%d entries): ", sw->cost_history_len);
    for (int i = 0; i < sw->cost_history_len && i < 20; i++)
        printf("%.4f ", sw->cost_history[i]);
    if (sw->cost_history_len > 20) printf("...");
    printf("\n");
    printf("  Hysteresis: %.4f  Dwell: %.4f  Mode: %s%s\n",
           sw->hysteresis_constant, sw->dwell_time,
           sw->use_hysteresis ? "hysteresis " : "",
           sw->use_dwell_time ? "dwell-time" : "");
}
