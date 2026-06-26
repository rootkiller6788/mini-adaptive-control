#include "str_pole_place.h"
#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * POLE-PLACEMENT SELF-TUNING REGULATOR
 * Astrom & Wittenmark (1980, 2013), Ch.5-6
 * A*R + B*S = Am*Ao (Diophantine design equation)
 * ================================================================== */

STRPolynomial str_pole_place_build_Am(const STRPolePlaceSpec* spec) {
    STRPolynomial Am={0};
    if(!spec) {Am.coeff[0]=1.0;Am.degree=0;return Am;}
    if(spec->use_deadbeat) return str_pole_place_deadbeat_Am(spec->n_poles);
    if(spec->use_dahlin) return str_pole_place_dahlin_Am(spec->n_poles,spec->dahlin_lambda,0.1);
    return str_poly_from_roots(spec->desired_poles_real,spec->desired_poles_imag,spec->n_poles);
}

STRPolynomial str_pole_place_build_Ao(const STRPolePlaceSpec* spec) {
    STRPolynomial Ao={0};
    if(!spec||spec->n_observer_poles<=0){Ao.coeff[0]=1.0;Ao.degree=0;return Ao;}
    if(spec->use_dahlin) return str_pole_place_dahlin_Ao(spec->n_observer_poles,spec->dahlin_lambda,0.1);
    return str_poly_from_roots(spec->observer_poles_real,spec->observer_poles_imag,spec->n_observer_poles);
}

STRPolynomial str_pole_place_deadbeat_Am(int order) {
    STRPolynomial Am; memset(&Am,0,sizeof(Am));
    if(order<=0) {Am.coeff[0]=1.0;Am.degree=0;return Am;}
    if(order>STR_MAX_ORDER) order=STR_MAX_ORDER;
    Am.coeff[order]=1.0; Am.degree=order;
    return Am;
}

/* Dahlin: Am = (1-a)^n/(1-a*z^{-1})^n, Ao = (1-a)^n */
STRPolynomial str_pole_place_dahlin_Am(int order, double lambda, double Ts) {
    STRPolynomial Am; memset(&Am,0,sizeof(Am));
    if(order<=0||lambda<=0.0||Ts<=0.0){Am.coeff[0]=1.0;Am.degree=0;return Am;}
    double a=exp(-Ts/lambda);
    Am.coeff[0]=1.0; Am.coeff[1]=-a; Am.degree=1;
    STRPolynomial F=Am;
    for(int i=1;i<order&&i<STR_MAX_ORDER;i++) F=str_poly_mul(&F,&Am);
    return F;
}

STRPolynomial str_pole_place_dahlin_Ao(int order, double lambda, double Ts) {
    STRPolynomial Ao={0};
    if(order<=0||lambda<=0.0||Ts<=0.0){Ao.coeff[0]=1.0;Ao.degree=0;return Ao;}
    double a=exp(-Ts/lambda);
    double one_minus_a=1.0-a;
    Ao.coeff[0]=1.0; Ao.degree=0;
    STRPolynomial F=Ao;
    for(int i=1;i<order&&i<STR_MAX_ORDER;i++) {
        Ao=str_poly_scale(&F,one_minus_a);
    }
    return Ao;
}

STRDiophantine str_pole_place_design(const STRARMAXModel* model, const STRPolePlaceSpec* spec) {
    STRDiophantine r; memset(&r,0,sizeof(r));
    if(!model||!spec) return r;
    STRPolynomial Am=str_pole_place_build_Am(spec);
    STRPolynomial Ao=str_pole_place_build_Ao(spec);
    STRPolynomial Ap; Ap.degree=model->na;
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=model->a[i];
    STRPolynomial Bp; Bp.degree=model->nb;
    for(int i=0;i<=model->nb&&i<=STR_MAX_ORDER;i++) Bp.coeff[i]=model->b[i];
    r=str_diophantine_solve(&Ap,&Bp,&Am,&Ao);
    return r;
}

STRDiophantine str_pole_place_indirect(const STRARMAXModel* model, const STRPolynomial* Am) {
    STRDiophantine r; memset(&r,0,sizeof(r));
    if(!model||!Am) return r;
    STRPolynomial Ao; Ao.coeff[0]=1.0; Ao.degree=0;
    STRPolynomial Ap; Ap.degree=model->na;
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=model->a[i];
    STRPolynomial Bp; Bp.degree=model->nb;
    for(int i=0;i<=model->nb&&i<=STR_MAX_ORDER;i++) Bp.coeff[i]=model->b[i];
    r=str_diophantine_solve(&Ap,&Bp,Am,&Ao);
    return r;
}

bool str_pole_place_check_causality(const STRARMAXModel* model, const STRDiophantine* dio) {
    if(!model||!dio) return false;
    return (dio->S.degree<=dio->R.degree);
}

/* ---- Controller Computation ---- */

void str_pole_place_compute_u(const STRDiophantine* dio, const STRController* ctrl,
    double y_ref, double* u_out) {
    /* u(t) = (T*y_ref - S*y) / R */
    if(!dio||!ctrl||!u_out){*u_out=0.0;return;}
    double num=0.0, den=0.0;
    for(int i=0;i<=dio->T.degree&&i<=STR_MAX_ORDER;i++)
        num+=dio->T.coeff[i]*y_ref;
    for(int i=0;i<=dio->S.degree&&i<=STR_MAX_ORDER;i++)
        num-=dio->S.coeff[i]*ctrl->y_prev[i];
    for(int i=1;i<=dio->R.degree&&i<=STR_MAX_ORDER;i++)
        den-=dio->R.coeff[i]*ctrl->u_prev[i-1];
    den+=dio->R.coeff[0];
    if(fabs(den)>STR_EPSILON) *u_out=num/den;
    else *u_out=0.0;
}

void str_pole_place_simulate_closed_loop(const STRARMAXModel* model,
    const STRDiophantine* dio, const double* y_ref, int N,
    double* y_out, double* u_out) {
    if(!model||!dio||N<=0) return;
    double *yh=calloc(N+STR_MAX_ORDER,sizeof(double));
    double *uh=calloc(N+STR_MAX_ORDER,sizeof(double));
    if(!yh||!uh){free(yh);free(uh);return;}
    STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
    for(int t=0;t<N;t++){
        yh[t]=str_armax_simulate(model,uh,0.0,t,yh);
        str_delay_shift(ctrl.y_prev,STR_MAX_ORDER+1,yh[t]);
        double yr=y_ref?y_ref[t]:0.0;
        double u_cmd;
        str_pole_place_compute_u(dio,&ctrl,yr,&u_cmd);
        uh[t]=str_saturate(u_cmd,-100.0,100.0);
        str_delay_shift(ctrl.u_prev,STR_MAX_ORDER+1,uh[t]);
        if(y_out) y_out[t]=yh[t];
        if(u_out) u_out[t]=uh[t];
    }
    free(yh);free(uh);
}

bool str_pole_place_stability_margin(const STRDiophantine* dio, double margin) {
    if(!dio) return false;
    STRPolynomial cl=str_poly_add(&dio->R,&dio->S);
    double real[STR_MAX_ORDER],imag[STR_MAX_ORDER];
    str_poly_roots(&cl,real,imag,cl.degree);
    for(int i=0;i<cl.degree;i++)
        if(sqrt(real[i]*real[i]+imag[i]*imag[i])>=1.0-margin) return false;
    return true;
}

/* ---- Iterative Pole-Placement ---- */

void str_pole_place_iterative(STRSelfTuningRegulator* str, double y, double y_ref, double* u_out) {
    if(!str||!u_out){*u_out=0.0;return;}
    STRPolynomial Am; Am.coeff[0]=1.0; Am.degree=0;
    STRDiophantine dio=str_pole_place_indirect(&str->model,&Am);
    for(int i=STR_MAX_ORDER;i>0;i--) str->controller.y_prev[i]=str->controller.y_prev[i-1];
    str->controller.y_prev[0]=y;
    str_pole_place_compute_u(&dio,&str->controller,y_ref,u_out);
    for(int i=STR_MAX_ORDER;i>0;i--) str->controller.u_prev[i]=str->controller.u_prev[i-1];
    str->controller.u_prev[0]=*u_out;
}

/* ---- Anti-Windup ---- */

void str_pole_place_anti_windup(STRAntiWindup* aw, const STRDiophantine* dio,
    double u_ideal, double u_max, double* u_out) {
    if(!aw||!u_out){*u_out=0.0;return;}
    double u_sat=str_saturate(u_ideal,-u_max,u_max);
    aw->u_sat=u_sat; aw->u_ideal=u_ideal; aw->is_active=(u_sat!=u_ideal);
    if(aw->is_active){
        double du=u_ideal-u_sat;
        double k_aw=(dio&&fabs(dio->R.coeff[0])>STR_EPSILON)?1.0/dio->R.coeff[0]:aw->tracking_gain;
        aw->i_error+=k_aw*du;
    }
    *u_out=u_sat+aw->i_error;
}

/* ---- Integrator in Controller ---- */

STRDiophantine str_pole_place_with_integrator(const STRARMAXModel* model, const STRPolePlaceSpec* spec) {
    STRDiophantine r={0};
    if(!model||!spec) return r;
    STRPolynomial Ap; Ap.degree=model->na;
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=model->a[i];
    STRPolynomial delta; delta.coeff[0]=-1.0;delta.coeff[1]=1.0;delta.degree=1;
    STRPolynomial A_aug=str_poly_mul(&Ap,&delta);
    STRPolynomial Bp; Bp.degree=model->nb;
    for(int i=0;i<=model->nb&&i<=STR_MAX_ORDER;i++) Bp.coeff[i]=model->b[i];
    STRPolynomial Am=str_pole_place_build_Am(spec);
    STRPolynomial Ao=str_pole_place_build_Ao(spec);
    r=str_diophantine_solve(&A_aug,&Bp,&Am,&Ao);
    return r;
}

bool str_pole_place_has_integrator(const STRDiophantine* dio) {
    if(!dio) return false;
    double R_sum=0.0;
    for(int i=0;i<=dio->R.degree&&i<=STR_MAX_ORDER;i++) R_sum+=dio->R.coeff[i];
    return fabs(R_sum)<STR_EPSILON;
}

int str_pole_place_controller_order(const STRDiophantine* dio) {
    if(!dio) return 0;
    int nr=str_poly_degree_effective(&dio->R);
    int ns=str_poly_degree_effective(&dio->S);
    return (nr>ns)?nr:ns;
}

/* ---- Sensitivity Functions ---- */

void str_pole_place_sensitivity(const STRARMAXModel* model, const STRDiophantine* dio,
    double* S_w, double* T_w, int N_freq, double w_min, double w_max) {
    if(!model||!dio||!S_w||!T_w||N_freq<=1) return;
    double dw=(w_max-w_min)/(N_freq-1);
    for(int k=0;k<N_freq;k++){
        double w=w_min+k*dw;
        double A_w=0.0,B_w=0.0,R_w=0.0,S_w_val=0.0;
        for(int i=0;i<=model->na;i++){A_w+=model->a[i]*cos(w*i);/*imag*/}
        for(int i=0;i<=model->nb;i++) B_w+=model->b[i]*cos(w*i);
        for(int i=0;i<=dio->R.degree;i++) R_w+=dio->R.coeff[i]*cos(w*i);
        for(int i=0;i<=dio->S.degree;i++) S_w_val+=dio->S.coeff[i]*cos(w*i);
        double den=A_w*R_w+B_w*S_w_val;
        if(fabs(den)>STR_EPSILON){
            S_w[k]=A_w*R_w/den;
            T_w[k]=B_w*S_w_val/den;
        } else {S_w[k]=1.0;T_w[k]=0.0;}
    }
}

double str_pole_place_modulus_margin(const STRARMAXModel* model, const STRDiophantine* dio) {
    if(!model||!dio) return 0.0;
    double Sw[100],Tw[100];
    str_pole_place_sensitivity(model,dio,Sw,Tw,100,0.001,STR_PI);
    double Ms=0.0;
    for(int i=0;i<100;i++) if(Sw[i]>Ms) Ms=Sw[i];
    return (Ms>STR_EPSILON)?1.0/Ms:1e10;
}

double str_pole_place_delay_margin(const STRARMAXModel* model, const STRDiophantine* dio) {
    if(!model||!dio) return 0.0;
    double Mm=str_pole_place_modulus_margin(model,dio);
    return (Mm>STR_EPSILON)?Mm:0.0;
}
