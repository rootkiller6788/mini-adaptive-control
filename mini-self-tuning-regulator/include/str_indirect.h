#ifndef STR_INDIRECT_H
#define STR_INDIRECT_H
#include "str_core.h"
/*
 * Indirect Self-Tuning Regulator
 * Based on: Astrom & Wittenmark (2013), Ch.4-5
 *
 * Indirect STR: estimate plant parameters -> design controller.
 * This separates the estimation and control design problems
 * (certainty equivalence principle).
 *
 * Algorithm at each time step:
 *   1. Collect y(t)
 *   2. Update parameter estimates (RLS)
 *   3. Extract A, B model from estimates
 *   4. Solve design equation (pole-placement or MV/GMV)
 *   5. Compute control u(t) using new controller
 *   6. Apply u(t) to plant
 *   7. t = t + 1, go to step 1
 */

/* Indirect STR configuration */
typedef struct {
    int    design_method;         /* 0=MV, 1=pole-place, 2=GMV, 3=deadbeat */
    double lambda_rls;            /* RLS forgetting factor */
    double deadzone;              /* RLS deadzone (0 = disabled) */
    double cov_reset_threshold;   /* trace(P) threshold for covariance reset */
    double excitation_threshold;  /* minimum excitation for update */
    int    redesign_interval;     /* redesign every N steps (1 = every step) */
    bool   use_supervision;       /* enable supervisory checks */
    bool   conditional_update;    /* update only if excitation sufficient */
    bool   freeze_during_saturation; /* freeze estimates during control saturation */
    double u_min, u_max;          /* control limits */
    double du_max;                /* control rate limit */
} STRIndirectConfig;

/* Indirect STR state machine */
typedef struct {
    STRSelfTuningRegulator str;
    STRIndirectConfig      config;
    STRPerformance         perf;
    int    steps_since_redesign;
    bool   converged;
    double last_theta_norm;
    int    supervision_faults;
} STRIndirect;

/* Main indirect STR API */
STRIndirect str_indirect_create(int na, int nb, int nc, int delay,
                                 int design_method, double Ts, double lambda);
void        str_indirect_reset(STRIndirect* ind, double init_cov);
int         str_indirect_step(STRIndirect* ind, double y_measured, double y_ref,
                               double* u_computed);

/* Indirect STR with variable forgetting */
void str_indirect_variable_forgetting(STRIndirect* ind, bool enable,
                                        double lambda_min, double rho);

/* Model validation before controller design */
typedef struct {
    bool   poles_stable;           /* estimated A is stable */
    bool   min_phase;              /* estimated B is minimum-phase (for MV) */
    bool   relative_degree_ok;     /* delay matches expectation */
    bool   gain_positive;          /* DC gain sign correct */
    bool   high_freq_gain_ok;      /* high-frequency gain bounded */
    bool   variance_acceptable;    /* residual variance reasonable */
    int    n_checks_passed;
    int    n_checks_total;
} STRModelValidator;
STRModelValidator str_indirect_validate_model(const STRARMAXModel* model, const STRIndirectConfig* config);
bool              str_indirect_is_model_acceptable(const STRModelValidator* mv);

/* Supervision and fault detection */
typedef enum {
    SUP_OK,
    SUP_LOW_EXCITATION,
    SUP_PARAMETER_BURST,
    SUP_HIGH_PREDICTION_ERROR,
    SUP_UNSTABLE_MODEL,
    SUP_CONTROL_SATURATION,
    SUP_DIVERGENCE_DETECTED
} STRSupervisionStatus;
STRSupervisionStatus str_indirect_supervise(const STRIndirect* ind);
void                  str_indirect_handle_fault(STRIndirect* ind, STRSupervisionStatus fault);

/* Certainty equivalence tuning */
void str_indirect_certainty_equivalence(STRIndirect* ind, bool enable);
void str_indirect_cautious_control(STRIndirect* ind, double caution_factor);
void str_indirect_dual_control(STRIndirect* ind, double exploration_weight);

/* Performance monitoring */
void str_indirect_track_performance(STRIndirect* ind);
bool str_indirect_performance_degraded(const STRIndirect* ind, double threshold);

#endif /* STR_INDIRECT_H */
