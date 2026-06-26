#include "str_gmv.h"
#include "str_core.h"
#include "str_minvar.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * GENERALIZED MINIMUM VARIANCE (GMV)
 * Clarke & Gawthrop (1975, 1979)
 * J = E{ [P*y(t+d)-R*y_ref(t)]^2 + [Q'*u(t)]^2 }
 * ================================================================== */

STRGMVWeights str_gmv_default_weights(int na, int nb) {
    STRGMVWeights w; memset(&w,0,sizeof(w));
    w.P.coeff[0]=1.0; w.P.degree=0;
    w.R_w.coeff[0]=1.0; w.R_w.degree=0;
    w.Q_prime.coeff[0]=0.01; w.Q_prime.degree=0;
    w.lambda=0.01; w.integral_action=false; w.model_following=false;
    (void)na;(void)nb;
    return w;
}

/* GMV Diophantine: P*C = A*F + z^{-d}*G */
bool str_gmv_diophantine(const double* a_est, int na, const double* c_est, int nc,
    int delay, const STRGMVWeights* w, double* F, int* degF, double* G, int* degG) {
    if(!a_est||!c_est||!F||!G||!degF||!degG||!w||delay<1) return false;
    /* Augment A with P: A_tilde = A*P */
    STRPolynomial Ap; memset(&Ap,0,sizeof(Ap));
    Ap.degree=na;
    for(int i=0;i<=na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=a_est[i];
    STRPolynomial Atilde=str_poly_mul(&Ap,&w->P);
    /* Augment C with P: C_tilde = C*P */
    STRPolynomial Cp; memset(&Cp,0,sizeof(Cp));
    Cp.degree=nc;
    for(int i=0;i<=nc&&i<=STR_MAX_ORDER;i++) Cp.coeff[i]=c_est[i];
    STRPolynomial Ctilde=str_poly_mul(&Cp,&w->P);
    double at[STR_MAX_ORDER+1], ct[STR_MAX_ORDER+1];
    for(int i=0;i<=Atilde.degree&&i<=STR_MAX_ORDER;i++) at[i]=Atilde.coeff[i];
    for(int i=0;i<=Ctilde.degree&&i<=STR_MAX_ORDER;i++) ct[i]=Ctilde.coeff[i];
    return str_minvar_diophantine(at,Atilde.degree,ct,Ctilde.degree,delay,F,degF,G,degG);
}

STRGMVController str_gmv_design(const STRARMAXModel* model, const STRGMVWeights* wg) {
    STRGMVController gmv; memset(&gmv,0,sizeof(gmv));
    if(!model||!wg) return gmv;
    /* Default weights if needed */
    STRGMVWeights w_use;
    if(wg->P.degree<0){ w_use=str_gmv_default_weights(model->na,model->nb); w_use=*wg; w_use.P.coeff[0]=1.0; w_use.P.degree=0; }
    else memcpy(&w_use,wg,sizeof(STRGMVWeights));
    double Fv[STR_MAX_ORDER+1], Gv[STR_MAX_ORDER+1];
    int dF=0, dG=0;
    double av[STR_MAX_ORDER+1], cv[STR_MAX_ORDER+1];
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) av[i]=model->a[i];
    for(int i=0;i<=model->nc&&i<=STR_MAX_ORDER;i++) cv[i]=model->c[i];
    bool ok=str_gmv_diophantine(av,model->na,cv,model->nc,model->delay,&w_use,Fv,&dF,Gv,&dG);
    if(ok){
        gmv.F=str_poly_create(dF,Fv,false);
        gmv.G=str_poly_create(dG,Gv,false);
        /* H = B*F + C*Q' */
        STRPolynomial Bp=str_poly_create(model->nb,model->b,false);
        STRPolynomial BF=str_poly_mul(&Bp,&gmv.F);
        STRPolynomial Cp=str_poly_create(model->nc,model->c,false);
        STRPolynomial CQ=str_poly_mul(&Cp,&w_use.Q_prime);
        gmv.H=str_poly_add(&BF,&CQ);
        gmv.q0=w_use.Q_prime.coeff[0];
        gmv.b0=model->b[0];
        gmv.is_valid=true;
        gmv.weights=w_use;
    }
    return gmv;
}

void str_gmv_compute_u(const STRGMVController* gmv, const STRController* ctrl,
    double y_ref, double* u_out) {
    if(!gmv||!ctrl||!u_out||!gmv->is_valid) {*u_out=0.0;return;}
    double num=0.0, den=0.0;
    /* numerator: R*y_ref - G*y */
    for(int i=0;i<=gmv->weights.R_w.degree&&i<=STR_MAX_ORDER;i++)
        num+=gmv->weights.R_w.coeff[i]*y_ref;
    for(int i=0;i<=gmv->G.degree&&i<=STR_MAX_ORDER;i++)
        num-=gmv->G.coeff[i]*ctrl->y_prev[i];
    /* denominator: H(z) / z^{-0} */
    den=gmv->H.coeff[0];
    for(int i=1;i<=gmv->H.degree&&i<=STR_MAX_ORDER;i++)
        num-=gmv->H.coeff[i]*ctrl->u_prev[i-1];
    if(fabs(den)>STR_EPSILON) *u_out=num/den;
    else *u_out=0.0;
}

void str_gmv_simulate(const STRARMAXModel* model, const STRGMVController* gmv,
    const double* y_ref, int N, double noise_std,
    double* y_out, double* u_out, double* J_out) {
    if(!model||!gmv||N<=0) return;
    double *yh=calloc(N+STR_MAX_ORDER,sizeof(double));
    double *uh=calloc(N+STR_MAX_ORDER,sizeof(double));
    if(!yh||!uh){free(yh);free(uh);return;}
    STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
    double J=0.0;
    for(int t=0;t<N;t++){
        double yr=(y_ref?y_ref[t]:0.0);
        double en=noise_std*((double)rand()/RAND_MAX-0.5)*2.0*sqrt(3.0);
        yh[t]=str_armax_simulate(model,uh,en,t,yh);
        str_delay_shift(ctrl.y_prev,STR_MAX_ORDER+1,yh[t]);
        double u_cmd;
        str_gmv_compute_u(gmv,&ctrl,yr,&u_cmd);
        uh[t]=str_saturate(u_cmd,-100.0,100.0);
        str_delay_shift(ctrl.u_prev,STR_MAX_ORDER+1,uh[t]);
        double P_err=0.0, Qu=0.0;
        for(int i=0;i<=gmv->weights.P.degree;i++) P_err+=gmv->weights.P.coeff[i]*(yh[t]-yr);
        for(int i=0;i<=gmv->weights.Q_prime.degree;i++) Qu+=gmv->weights.Q_prime.coeff[i]*uh[t];
        J+=P_err*P_err+Qu*uh[t];
        if(y_out) y_out[t]=yh[t];
        if(u_out) u_out[t]=uh[t];
    }
    if(J_out) *J_out=J/N;
    free(yh);free(uh);
}

/* ---- Weight Configuration ---- */

void str_gmv_set_reference_model(STRGMVWeights* w, double tau, double Ts) {
    if(!w) return;
    if(tau<=0.0||Ts<=0.0) return;
    double a_d=exp(-Ts/tau);
    w->ref_model_den.coeff[0]=1.0; w->ref_model_den.coeff[1]=-a_d;
    w->ref_model_den.degree=1;
    w->ref_model_num.coeff[0]=1.0-a_d;
    w->ref_model_num.degree=0;
    w->model_following=true;
    w->P.coeff[0]=1.0; w->P.degree=0;
}

void str_gmv_set_mv_weights(STRGMVWeights* w) {
    if(!w) return;
    memset(&w->P,0,sizeof(w->P)); w->P.coeff[0]=1.0; w->P.degree=0;
    memset(&w->R_w,0,sizeof(w->R_w)); w->R_w.coeff[0]=1.0; w->R_w.degree=0;
    memset(&w->Q_prime,0,sizeof(w->Q_prime)); w->Q_prime.degree=0;
    w->lambda=0.0;
}

void str_gmv_set_weighted_mv(STRGMVWeights* w, double rho) {
    str_gmv_set_mv_weights(w);
    w->Q_prime.coeff[0]=rho; w->Q_prime.degree=0;
    w->lambda=rho;
}

void str_gmv_set_pid_like(STRGMVWeights* w, double Kc, double Ti, double Td, double Ts) {
    if(!w) return;
    double Ki=(Ti>0)?Kc*Ts/Ti:0.0;
    double Kd=(Ts>0)?Kc*Td/Ts:0.0;
    w->P.coeff[0]=1.0+Ki; w->P.coeff[1]=-(1.0-Kd); w->P.degree=1;
    w->R_w.coeff[0]=Kc+Ki+Kd; w->R_w.degree=0;
    w->Q_prime.coeff[0]=0.01; w->Q_prime.degree=0;
    w->integral_action=true;
}

/* ---- Closed-Loop Analysis ---- */

void str_gmv_closed_loop_poles(const STRARMAXModel* model, const STRGMVController* gmv,
    double* poles_real, double* poles_imag, int max_poles) {
    if(!model||!gmv||!poles_real||!poles_imag||max_poles<=0) return;
    /* Closed-loop: A*H + z^{-d}*B*G = 0 */
    STRPolynomial Ap; memset(&Ap,0,sizeof(Ap)); Ap.degree=model->na;
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=model->a[i];
    STRPolynomial AH=str_poly_mul(&Ap,&gmv->H);
    STRPolynomial Bp; memset(&Bp,0,sizeof(Bp)); Bp.degree=model->nb;
    for(int i=0;i<=model->nb&&i<=STR_MAX_ORDER;i++) Bp.coeff[i]=model->b[i];
    STRPolynomial BG=str_poly_mul(&Bp,&gmv->G);
    int d=model->delay;
    STRPolynomial BG_shifted; memset(&BG_shifted,0,sizeof(BG_shifted));
    BG_shifted.degree=BG.degree+d;
    for(int i=0;i<=BG.degree&&i+d<=STR_MAX_ORDER;i++) BG_shifted.coeff[i+d]=BG.coeff[i];
    STRPolynomial CL=str_poly_add(&AH,&BG_shifted);
    str_poly_roots(&CL,poles_real,poles_imag,max_poles);
}

double str_gmv_gain_margin(const STRARMAXModel* model, const STRGMVController* gmv) {
    if(!model||!gmv) return 1e10;
    /* Approximate: reciprocal of |H(1)/B(1)| */
    double H1=0.0,B1=0.0;
    for(int i=0;i<=gmv->H.degree;i++) H1+=gmv->H.coeff[i];
    for(int i=0;i<=model->nb;i++) B1+=model->b[i];
    if(fabs(B1)<STR_EPSILON) return 1e10;
    return fabs(H1/B1);
}

double str_gmv_phase_margin(const STRARMAXModel* model, const STRGMVController* gmv) {
    if(!model||!gmv) return 0.0;
    /* Simple estimate: delay-based */
    return atan2(1.0,(double)model->delay)*180.0/STR_PI;
}

bool str_gmv_is_stable(const STRARMAXModel* model, const STRGMVController* gmv) {
    if(!model||!gmv) return false;
    double pr[STR_MAX_ORDER],pi[STR_MAX_ORDER];
    str_gmv_closed_loop_poles(model,gmv,pr,pi,STR_MAX_ORDER);
    int np=(model->na+model->nb+gmv->H.degree+model->delay);
    if(np>STR_MAX_ORDER) np=STR_MAX_ORDER;
    for(int i=0;i<np;i++)
        if(sqrt(pr[i]*pr[i]+pi[i]*pi[i])>=1.0) return false;
    return true;
}

/* ---- Implicit GMV ---- */

void str_gmv_implicit_update(STRSelfTuningRegulator* str, double y, double u,
    double y_ref, double* u_next) {
    if(!str||!u_next) return;
    STRRegressionVector phi=str_reg_create(str->estimator.dim);
    str_reg_update(&phi,y,u);
    str_estimator_update(&str->estimator,&phi,y);
    str->y=y; str->u=u; str->y_ref=y_ref;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&str->estimator,theta);
    double u_cmd=0.0;
    for(int i=0;i<str->model.na&&i<str->estimator.dim;i++) u_cmd-=theta[i]*y;
    double b_est=theta[str->model.na];
    if(fabs(b_est)>STR_EPSILON) u_cmd/=b_est;
    *u_next=str_saturate(u_cmd,str->u_min,str->u_max);
    str->t++;
}

void str_gmv_implicit_reset(STRSelfTuningRegulator* str, const STRGMVWeights* w) {
    if(!str) return;
    str_reset(str,STR_DEFAULT_DELTA);
    if(w) (void)w;
}

/* ---- Tuning Guidelines ---- */

double str_gmv_tune_lambda_for_bandwidth(double bw, double Ts) {
    if(bw<=0.0||Ts<=0.0) return 0.01;
    double tau=1.0/bw;
    return exp(-Ts/tau);
}

void str_gmv_tune_P_for_disturbance(STRGMVWeights* w, double df, double Ts) {
    if(!w||Ts<=0.0) return;
    double wn=2.0*STR_PI*df;
    double a1=-2.0*exp(-wn*Ts)*cos(wn*Ts);
    double a2=exp(-2.0*wn*Ts);
    w->P.coeff[0]=1.0; w->P.coeff[1]=a1; w->P.coeff[2]=a2; w->P.degree=2;
}

void str_gmv_tune_Q_for_actuator_limit(STRGMVWeights* w, double max_u, double Ts) {
    if(!w||max_u<=0.0||Ts<=0.0) return;
    w->Q_prime.coeff[0]=0.01/max_u; w->Q_prime.degree=0;
    w->lambda=0.01/max_u;
}
