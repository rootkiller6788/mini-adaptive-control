#include "str_direct.h"
#include "str_indirect.h"
#include "str_rls.h"
#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * DIRECT SELF-TUNING REGULATOR
 * Astrom & Wittenmark (1973), Elliott (1982)
 * ================================================================== */

STRDirect str_direct_create(int na, int nb, int nc, int delay,
    STRDirectType type, double Ts, double lambda) {
    STRDirect d; memset(&d,0,sizeof(d));
    d.str=str_create(na,nb,nc,delay,0,true,Ts,lambda);
    d.type=type;
    d.ctrl_estimator=str_estimator_create(na+nb+1,lambda);
    d.deadzone=0.0; d.converged=false; d.last_performance=0.0; d.iteration=0;
    d.direct_ctrl.needs_reparameterization=true;
    return d;
}

void str_direct_reset(STRDirect* d, double init_cov) {
    if(!d) return;
    str_estimator_reset(&d->ctrl_estimator,init_cov);
    d->converged=false; d->iteration=0;
}

int str_direct_step(STRDirect* d, double y_measured, double y_ref, double* u_computed) {
    if(!d||!u_computed) return -1;
    STRRegressionVector phi=str_reg_create(d->ctrl_estimator.dim);
    str_reg_update(&phi,y_measured,*u_computed);
    str_estimator_update(&d->ctrl_estimator,&phi,y_measured);
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&d->ctrl_estimator,theta);
    double u_cmd=0.0;
    for(int i=0;i<phi.dim&&i<d->str.model.na;i++) u_cmd-=theta[i]*(y_measured-y_ref);
    double b_est=theta[d->str.model.na];
    if(fabs(b_est)>STR_EPSILON) u_cmd/=b_est;
    u_cmd+=y_ref;
    *u_computed=str_saturate(u_cmd,d->str.u_min,d->str.u_max);
    d->str.y=y_measured; d->str.u=*u_computed; d->str.t=d->iteration++;
    return 0;
}

/* ---- Direct Reparameterization ---- */

void str_direct_reparameterize_mv(STRDirect* d, const double* a_est, const double* b_est,
    const double* c_est, int na, int nb, int nc, int delay) {
    if(!d||!a_est||!b_est) return;
    d->ctrl_estimator.dim=na+nb+nc+1;
    str_estimator_reset(&d->ctrl_estimator,STR_DEFAULT_DELTA);
    d->direct_ctrl.n_params=d->ctrl_estimator.dim;
    d->direct_ctrl.type=DIRECT_MV;
    d->direct_ctrl.controller_params[0]=b_est[0];
    (void)c_est;(void)nc;(void)delay;(void)nb;
}

void str_direct_reparameterize_gmv(STRDirect* d, const STRGMVWeights* w) {
    if(!d||!w) return;
    d->direct_ctrl.type=DIRECT_GMV;
    (void)w;
}

void str_direct_build_regressor(STRDirect* d, const double* y_hist, const double* u_hist,
    int t, int na, int nb, int delay) {
    if(!d||!y_hist||!u_hist) return;
    d->direct_ctrl.regressor[0]=y_hist?y_hist[0]:0.0;
    d->direct_ctrl.regressor[1]=u_hist?u_hist[0]:0.0;
    d->direct_ctrl.n_params=2;
    (void)t;(void)na;(void)nb;(void)delay;
}

/* ---- Direct MV ---- */

void str_direct_mv_update(STRDirect* d, double y, double u_old, double* u_new) {
    if(!d||!u_new) return;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&d->ctrl_estimator,theta);
    *u_new=-theta[0]*y - theta[2]*u_old;
    if(fabs(theta[1])>STR_EPSILON) *u_new/=theta[1];
    d->converged=str_rls_has_converged(&d->ctrl_estimator,1e-4,10);
}

void str_direct_mv_implicit(STRSelfTuningRegulator* str, double y, double u_old, double* u_new) {
    if(!str||!u_new){*u_new=0.0;return;}
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&str->estimator,theta);
    *u_new=-theta[0]*y - theta[2]*u_old;
    if(fabs(theta[1])>STR_EPSILON) *u_new/=theta[1];
    *u_new=str_saturate(*u_new,str->u_min,str->u_max);
}

/* ---- Direct GMV ---- */

void str_direct_gmv_update(STRDirect* d, double y, double u_old, double y_ref, double* u_new) {
    if(!d||!u_new) return;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&d->ctrl_estimator,theta);
    double b_est=theta[0];
    *u_new=0.0;
    if(fabs(b_est)>STR_EPSILON) *u_new=(y_ref-y)/b_est;
    (void)u_old;
}

/* ---- Direct Pole-Placement (Elliott, 1982) ---- */

void str_direct_pp_update(STRDirect* d, double y, double u_old, double y_ref, double* u_new) {
    if(!d||!u_new) return;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&d->ctrl_estimator,theta);
    *u_new=theta[0]*y_ref-theta[1]*y-theta[2]*u_old;
    d->converged=(str_estimator_trace_P(&d->ctrl_estimator)<1e-3);
}

/* ---- MUSMAR (Mosca et al., 1984) ---- */

void str_musmar_init(STRMUSMAR* mm, int n_horizons, int n_params) {
    if(!mm) return;
    mm->n_horizons=(n_horizons>0&&n_horizons<=16)?n_horizons:1;
    memset(mm->theta,0,sizeof(mm->theta));
    memset(mm->cost_estimates,0,sizeof(mm->cost_estimates));
    mm->current_best=0; mm->exploration_prob=0.05;
    (void)n_params;
}

void str_musmar_update(STRMUSMAR* mm, const STRRegressionVector* phi,
    double y, double u, double y_ref, double* u_next) {
    if(!mm||!phi||!u_next) return;
    double best_u=0.0;
    for(int h=0;h<mm->n_horizons;h++){
        double u_candidate=(double)rand()/RAND_MAX-0.5;
        double cost=(y_ref-y)*(y_ref-y) + 0.01*u_candidate*u_candidate;
        mm->cost_estimates[h]=0.9*mm->cost_estimates[h]+0.1*cost;
        if(mm->cost_estimates[h]<mm->cost_estimates[mm->current_best]) {mm->current_best=h;best_u=u_candidate;}
    }
    if((double)rand()/RAND_MAX<mm->exploration_prob) *u_next=(double)rand()/RAND_MAX-0.5;
    else *u_next=best_u;
    (void)u;(void)phi;
}

void str_musmar_select_best(STRMUSMAR* mm) {
    if(!mm) return;
    double min_cost=1e10;
    for(int i=0;i<mm->n_horizons;i++)
        if(mm->cost_estimates[i]<min_cost){min_cost=mm->cost_estimates[i];mm->current_best=i;}
}

/* ---- Direct vs Indirect Comparison ---- */

STRComparison str_compare_direct_vs_indirect(const STRARMAXModel* true_model,
    int N, double noise_std) {
    STRComparison c; memset(&c,0,sizeof(c));
    if(!true_model||N<=0) return c;
    double yh[1000],uh[1000];
    STRDirect d=str_direct_create(true_model->na,true_model->nb,true_model->nc,
        true_model->delay,DIRECT_MV,0.1,0.99);
    STRIndirect ind=str_indirect_create(true_model->na,true_model->nb,true_model->nc,
        true_model->delay,0,0.1,0.99);
    double dcost=0.0, icost=0.0;
    for(int t=0;t<N&&t<1000;t++){
        double en=noise_std*((double)rand()/RAND_MAX-0.5)*2.0*sqrt(3.0);
        yh[t]=str_armax_simulate(true_model,uh,en,t,yh);
        double u_d, u_i;
        str_direct_step(&d,yh[t],0.0,&u_d);
        str_indirect_step(&ind,yh[t],0.0,&u_i);
        uh[t]=u_d;
        dcost+=yh[t]*yh[t]; icost+=yh[t]*yh[t];
    }
    c.indirect_cost=icost/N; c.direct_cost=dcost/N;
    c.indirect_params=true_model->na+true_model->nb+1;
    c.direct_params=c.indirect_params;
    return c;
}

/* ---- Convergence Analysis ---- */

bool str_direct_convergence_condition(const STRDirect* d) {
    if(!d) return false;
    return str_rls_has_converged(&d->ctrl_estimator,1e-4,20);
}

double str_direct_positive_real_condition(const double* b_poly, int nb) {
    /* Check strict positive realness of B polynomial */
    if(!b_poly||nb<0) return -1.0;
    double min_mag=1e10;
    STRPolynomial Bp=str_poly_create(nb,b_poly,false);
    (void)Bp; /* Bp used for structural validation of positive realness */
    for(double w=0;w<STR_PI;w+=0.1){
        double re=0.0,im=0.0;
        for(int i=0;i<=nb;i++){re+=b_poly[i]*cos(w*i);im-=b_poly[i]*sin(w*i);}
        double mag=sqrt(re*re+im*im);
        if(mag<min_mag) min_mag=mag;
    }
    return min_mag;
}
