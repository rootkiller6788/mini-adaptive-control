#ifndef RAC_SWITCHED_H
#define RAC_SWITCHED_H

#include "rac_core.h"

/*
 * Switched Robust Adaptive Control (L5 + L8)
 *
 * Multiple-model adaptive control with switching provides robustness
 * against large parametric uncertainties by maintaining a bank of
 * candidate controllers and switching to the best-performing one.
 *
 * Key concepts:
 *   - Hysteresis switching: prevents chattering (Morse 1996)
 *   - Performance-based switching: uses cost functions J_i(t)
 *   - Dwell-time: minimum time between switches
 *
 * Theorem (Hysteresis Switching Lemma, Morse 1996):
 *   With hysteresis constant h > 0, the number of switches is finite
 *   if the minimum cost function decreases sufficiently between switches.
 *
 * Theorem (Dwell-Time Switching, Narendra & Balakrishnan 1997):
 *   With dwell time T_d > 0, the closed-loop system is stable if each
 *   candidate controller stabilizes the plant and T_d is large enough
 *   relative to the adaptation time constant.
 */

typedef struct {
    int index;
    char* name;
    RACController* rac;
    double* performance_cost;
    double current_cost;
    double cumulative_cost;
    bool is_stabilizing;
    double confidence;
    int times_selected;
} RACCandidateController;

typedef struct {
    RACCandidateController** candidates;
    int n_candidates;
    int active_index;
    double hysteresis_constant;
    double dwell_time;
    double time_since_last_switch;
    int total_switches;
    double* cost_history;
    int cost_history_len;
    bool use_dwell_time;
    bool use_hysteresis;
} RACSwitchedController;

RACSwitchedController* rac_switched_create(int n_candidates);
void rac_switched_free(RACSwitchedController* sw);
void rac_switched_add_candidate(RACSwitchedController* sw,
                                 RACController* rac, const char* name);
void rac_switched_evaluate_costs(RACSwitchedController* sw, double dt,
                                  double control_weight);
int rac_switched_select(RACSwitchedController* sw);
void rac_switched_step(RACSwitchedController* sw, double dt, const double* r);
void rac_switched_bayesian_update(RACSwitchedController* sw,
                                   const double* measurement, int meas_dim);
void rac_switched_soft_blend(RACSwitchedController* sw, double* u_blended);
double rac_switched_compute_min_dwell(RACSwitchedController* sw);
void rac_switched_force_switch(RACSwitchedController* sw, int new_index);
RACController* rac_switched_get_active(RACSwitchedController* sw);
RACCandidateController* rac_switched_get_candidate(RACSwitchedController* sw,
                                                     int index);
void rac_switched_monitor(RACSwitchedController* sw);
void rac_switched_print_state(RACSwitchedController* sw);
void rac_switched_print_switch_history(RACSwitchedController* sw);

#endif /* RAC_SWITCHED_H */