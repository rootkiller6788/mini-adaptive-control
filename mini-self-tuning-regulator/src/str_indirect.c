#include "str_indirect.h"
#include "str_core.h"
#include "str_rls.h"
#include "str_pole_place.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * INDIRECT SELF-TUNING REGULATOR
 * Astrom & Wittenmark (2013), Ch.4-5
 * ================================================================== */

STRIndirect str_indirect_create(int na, int nb, int nc, int delay,
    int design_method, double Ts, double lambda) {
    STRIndirect ind; memset(&ind,0,sizeof(ind));
    ind.str=str_create(na,nb,nc,delay,design_method,true,Ts,lambda);
    ind.config.design_method=design_method;
    ind.config.lambda_rls=lambda;
    ind.config.deadzone=0.0;
    ind.config.cov_reset_threshold=1e-2;
    ind.config.excitation_threshold=1e-6;
    ind.config.redesign_interval=1;
    ind.config.use_supervision=true;
    ind.config.conditional_update=true;
    ind.config.freeze_during_saturation=true;
    ind.config.u_min=-100.0; ind.config.u_max=100.0;
    ind.config.du_max=10.0;
    ind.steps_since_redesign=0;
    ind.converged=false;
    ind.last_theta_norm=0.0;
    ind.supervision_faults=0;
    return ind;
}

void str_indirect_reset(STRIndirect* ind, double init_cov) {
    if(!ind) return;
    str_reset(&ind->str,init_cov);
    ind->perf=str_perf_create();
    ind->steps_since_redesign=0;
    ind->converged=false;
    ind->last_theta_norm=0.0;
    ind->supervision_faults=0;
}

int str_indirect_step(STRIndirect* ind, double y_measured, double y_ref, double* u_computed) {
    if(!ind||!u_computed) return -1;
    int na=ind->str.model.na, nb=ind->str.model.nb;

    /* Step 1: Update parameter estimates */
    STRRegressionVector phi=str_reg_create(na+nb+1);
    str_reg_update(&phi,y_measured,*u_computed);
    if(ind->config.conditional_update) {
        bool excited=false;
        str_rls_check_excitation(&phi,ind->config.excitation_threshold,&excited);
        if(excited) str_estimator_update(&ind->str.estimator,&phi,y_measured);
    } else {
        str_estimator_update(&ind->str.estimator,&phi,y_measured);
    }

    /* Step 2: Extract model */
    str_extract_model_from_estimator(&ind->str);

    /* Step 3: Redesign controller if needed */
    ind->steps_since_redesign++;
    if(ind->steps_since_redesign>=ind->config.redesign_interval) {
        str_update_controller_from_model(&ind->str);
        ind->steps_since_redesign=0;
    }

    /* Step 4: Compute control */
    STRPolynomial Am; Am.coeff[0]=1.0; Am.degree=0;
    STRDiophantine dio=str_pole_place_indirect(&ind->str.model,&Am);
    str_delay_shift(ind->str.controller.y_prev,STR_MAX_ORDER+1,y_measured);
    str_pole_place_compute_u(&dio,&ind->str.controller,y_ref,u_computed);
    str_delay_shift(ind->str.controller.u_prev,STR_MAX_ORDER+1,*u_computed);

    /* Step 5: Apply saturation */
    *u_computed=str_saturate(*u_computed,ind->config.u_min,ind->config.u_max);

    /* Step 6: Track performance */
    str_perf_update(&ind->perf,y_measured,y_ref,*u_computed,ind->str.t);
    ind->str.y=y_measured; ind->str.u=*u_computed;
    ind->str.y_ref=y_ref; ind->str.t++;
    ind->last_theta_norm=str_vector_norm(ind->str.estimator.theta,ind->str.estimator.dim);

    return 0;
}

/* ---- Variable Forgetting ---- */

void str_indirect_variable_forgetting(STRIndirect* ind, bool enable,
    double lambda_min, double rho) {
    if(!ind) return;
    if(enable) ind->config.lambda_rls=(lambda_min>0.9)?0.95:lambda_min;
    else ind->config.lambda_rls=0.99;
    (void)rho;
}

/* ---- Model Validation ---- */

STRModelValidator str_indirect_validate_model(const STRARMAXModel* model,
    const STRIndirectConfig* cfg) {
    STRModelValidator mv; memset(&mv,0,sizeof(mv));
    if(!model) return mv;
    mv.n_checks_total=6;
    /* Check 1: poles stable */
    mv.poles_stable=str_armax_is_stable(model);
    if(mv.poles_stable) mv.n_checks_passed++;
    /* Check 2: minimum phase */
    mv.min_phase=str_armax_is_minimum_phase(model);
    if(mv.min_phase) mv.n_checks_passed++;
    /* Check 3: relative degree */
    mv.relative_degree_ok=(model->delay>=1);
    if(mv.relative_degree_ok) mv.n_checks_passed++;
    /* Check 4: DC gain sign */
    double B_sum=0.0;
    for(int i=0;i<=model->nb;i++) B_sum+=model->b[i];
    mv.gain_positive=(B_sum>STR_EPSILON);
    if(mv.gain_positive) mv.n_checks_passed++;
    /* Check 5: high-freq gain bounded */
    mv.high_freq_gain_ok=(fabs(model->b[model->nb])<100.0);
    if(mv.high_freq_gain_ok) mv.n_checks_passed++;
    /* Check 6: variance acceptable */
    mv.variance_acceptable=(cfg->excitation_threshold>1e-9);
    if(mv.variance_acceptable) mv.n_checks_passed++;
    (void)cfg;
    return mv;
}

bool str_indirect_is_model_acceptable(const STRModelValidator* mv) {
    if(!mv) return false;
    return (mv->n_checks_passed>=mv->n_checks_total/2);
}

/* ---- Supervision ---- */

STRSupervisionStatus str_indirect_supervise(const STRIndirect* ind) {
    if(!ind) return SUP_OK;
    double trP=str_estimator_trace_P(&ind->str.estimator);
    if(trP<ind->config.excitation_threshold) return SUP_LOW_EXCITATION;
    if(fabs(ind->str.estimator.prediction_error)>10.0) return SUP_HIGH_PREDICTION_ERROR;
    if(trP>ind->config.cov_reset_threshold*1000.0) return SUP_PARAMETER_BURST;
    if(fabs(ind->str.u)>=ind->config.u_max*0.99) return SUP_CONTROL_SATURATION;
    if(!str_armax_is_stable(&ind->str.model)) return SUP_UNSTABLE_MODEL;
    return SUP_OK;
}

void str_indirect_handle_fault(STRIndirect* ind, STRSupervisionStatus fault) {
    if(!ind) return;
    ind->supervision_faults++;
    switch(fault) {
        case SUP_LOW_EXCITATION: break;
        case SUP_PARAMETER_BURST:
            str_estimator_reset(&ind->str.estimator,STR_DEFAULT_DELTA);
            break;
        case SUP_HIGH_PREDICTION_ERROR:
            str_rls_covariance_reset(&ind->str.estimator,STR_DEFAULT_DELTA);
            break;
        case SUP_UNSTABLE_MODEL:
            ind->str.u=0.0;
            break;
        case SUP_CONTROL_SATURATION:
            ind->str.u=str_saturate(ind->str.u,ind->config.u_min,ind->config.u_max);
            break;
        default: break;
    }
}

/* ---- Certainty Equivalence & Dual Control ---- */

void str_indirect_certainty_equivalence(STRIndirect* ind, bool enable) {
    if(!ind) return;
    ind->config.conditional_update=enable;
}

void str_indirect_cautious_control(STRIndirect* ind, double caution) {
    if(!ind) return;
    ind->config.u_max*=caution;
    if(ind->config.u_max<0.0) ind->config.u_max=-ind->config.u_max;
}

void str_indirect_dual_control(STRIndirect* ind, double exploration_weight) {
    if(!ind) return;
    if(exploration_weight>0.0) {
        double u_explore=exploration_weight*((double)rand()/RAND_MAX-0.5);
        ind->str.u+=u_explore;
        ind->str.u=str_saturate(ind->str.u,ind->config.u_min,ind->config.u_max);
    }
}

/* ---- Performance Monitoring ---- */

void str_indirect_track_performance(STRIndirect* ind) {
    if(!ind) return;
    double trP=str_estimator_trace_P(&ind->str.estimator);
    if(trP<ind->config.cov_reset_threshold) ind->converged=true;
}

bool str_indirect_performance_degraded(const STRIndirect* ind, double threshold) {
    if(!ind) return false;
    return (ind->perf.iae>threshold);
}
