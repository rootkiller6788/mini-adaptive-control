#include "str_minvar.h"
#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * MINIMUM VARIANCE CONTROLLER
 * Astrom & Wittenmark (1973)
 * Minimizes: J = E{ y^2(t+d) }
 * Diophantine: C(z) = A(z)*F(z) + z^{-d}*G(z)
 * MV control law: u(t) = -G(z)/(B(z)*F(z)) * y(t)
 * ================================================================== */

/* Polynomial long division: num/den = quot + rem/den */
void str_minvar_polynomial_division(const STRPolynomial* num, const STRPolynomial* den,
    STRPolynomial* quot, STRPolynomial* rem) {
    if (!num||!den||!quot||!rem) return;
    if (den->degree<0||str_poly_degree_effective(den)==0) {*quot=*num;rem->degree=0;rem->coeff[0]=0;return;}
    *rem=*num;
    memset(quot,0,sizeof(*quot));
    quot->degree=num->degree-den->degree;
    if (quot->degree<0){memset(quot,0,sizeof(*quot));return;}
    for (int k=quot->degree;k>=0&&k<=STR_MAX_ORDER;k--) {
        if (fabs(den->coeff[den->degree])<STR_EPSILON) break;
        double qk=rem->coeff[k+den->degree]/den->coeff[den->degree];
        quot->coeff[k]=qk;
        for (int i=0;i<=den->degree&&k+i<=STR_MAX_ORDER;i++)
            rem->coeff[k+i]-=qk*den->coeff[i];
    }
    quot->degree=str_poly_degree_effective(quot);
    rem->degree=str_poly_degree_effective(rem);
}

/* C = A*F + z^{-d}*G
 * deg(F)=d-1, deg(G)=max(na-1, nc-d) */
bool str_minvar_diophantine(const double* a, int na, const double* c, int nc,
    int delay, double* F, int* degF, double* G, int* degG) {
    if (!a||!c||!F||!G||!degF||!degG||delay<1) return false;
    if (na<0) na=0;
    if (nc<0) nc=0;
    int nF=delay-1;
    int nG=(na-1>nc-delay)?(na-1):(nc-delay);
    if (nF<0) nF=0;
    if (nG<0) nG=0;
    *degF=nF; *degG=nG;
    memset(F,0,(nF+1)*sizeof(double));
    memset(G,0,(nG+1)*sizeof(double));
    /* A polynomial */
    STRPolynomial Ap; memset(&Ap,0,sizeof(Ap)); Ap.degree=na;
    for (int i=0;i<=na&&i<=STR_MAX_ORDER;i++) Ap.coeff[i]=a[i];
    /* C polynomial */
    STRPolynomial Cp; memset(&Cp,0,sizeof(Cp)); Cp.degree=nc;
    for (int i=0;i<=nc&&i<=STR_MAX_ORDER;i++) Cp.coeff[i]=c[i];
    /* z^{-d} term: shift */
    /* Solve via coefficient matching: c_k = sum_{i+j=k} a_i*f_j + g_{k-d}
     * where g_j=0 for j<0 */
    /* Build linear system */
    int nEq=na+nF+1;
    int nUnk=(nF+1)+(nG+1);
    double MM[STR_MAX_PARAMS*STR_MAX_PARAMS];
    double vrhs[STR_MAX_PARAMS];
    memset(MM,0,sizeof(MM)); memset(vrhs,0,sizeof(vrhs));
    int eq=0;
    for (int k=0;k<=na+nF&&eq<nEq;k++) {
        vrhs[eq]=(k<=nc)?Cp.coeff[k]:0.0;
        for (int i=0;i<=na&&i<=k;i++) {
            int fj=k-i;
            if (fj>=0&&fj<=nF) MM[eq*(nUnk)+fj]+=Ap.coeff[i];
        }
        int gk=k-delay;
        if (gk>=0&&gk<=nG) MM[eq*(nUnk)+(nF+1)+gk]=1.0;
        eq++;
    }
    for (int c_=0;c_<eq;c_++) {
        int pr=c_; double pv=fabs(MM[c_*nUnk+c_]);
        for (int r=c_+1;r<eq;r++){double v=fabs(MM[r*nUnk+c_]);if(v>pv){pv=v;pr=r;}}
        if (pv<STR_EPSILON) continue;
        if (pr!=c_){
            for(int j=0;j<nUnk;j++){double t=MM[c_*nUnk+j];MM[c_*nUnk+j]=MM[pr*nUnk+j];MM[pr*nUnk+j]=t;}
            double t=vrhs[c_];vrhs[c_]=vrhs[pr];vrhs[pr]=t;
        }
        for(int r=c_+1;r<eq;r++){
            double f=MM[r*nUnk+c_]/MM[c_*nUnk+c_];
            for(int j=c_;j<nUnk;j++)MM[r*nUnk+j]-=f*MM[c_*nUnk+j];
            vrhs[r]-=f*vrhs[c_];
        }
    }
    double sol[STR_MAX_PARAMS]; memset(sol,0,sizeof(sol));
    for(int i=eq-1;i>=0;i--){
        if(fabs(MM[i*nUnk+i])<STR_EPSILON){sol[i]=0.0;continue;}
        double s=vrhs[i];
        for(int j=i+1;j<eq;j++)s-=MM[i*nUnk+j]*sol[j];
        sol[i]=s/MM[i*nUnk+i];
    }
    for(int i=0;i<=nF;i++)F[i]=sol[i];
    for(int i=0;i<=nG;i++)G[i]=sol[nF+1+i];
    return true;
}

STRMinimumVariance str_minvar_design(const STRARMAXModel* model) {
    STRMinimumVariance mv; memset(&mv,0,sizeof(mv));
    if (!model||model->na<0) return mv;
    double a_m[STR_MAX_ORDER+1], c_m[STR_MAX_ORDER+1];
    for(int i=0;i<=model->na&&i<=STR_MAX_ORDER;i++) a_m[i]=model->a[i];
    for(int i=0;i<=model->nc&&i<=STR_MAX_ORDER;i++) c_m[i]=model->c[i];
    double Fv[STR_MAX_ORDER+1], Gv[STR_MAX_ORDER+1];
    int dF=0, dG=0;
    bool ok=str_minvar_diophantine(a_m,model->na,c_m,model->nc,model->delay,Fv,&dF,Gv,&dG);
    if(ok){
        mv.F=str_poly_create(dF,Fv,false);
        mv.G=str_poly_create(dG,Gv,false);
        STRPolynomial Bp=str_poly_create(model->nb,model->b,false);
        mv.BF=str_poly_mul(&Bp,&mv.F);
        mv.is_design_valid=true;
    }
    return mv;
}

STRMinimumVariance str_minvar_design_from_estimates(const double* a_est, int na,
    const double* b_est, int nb, const double* c_est, int nc, int delay) {
    STRARMAXModel m;
    m.na=na; m.nb=nb; m.nc=nc; m.delay=delay;
    for(int i=0;i<=na&&i<=STR_MAX_ORDER;i++) m.a[i]=a_est?((i==0)?1.0:a_est[i-1]):((i==0)?1.0:0.0);
    for(int i=0;i<=nb&&i<=STR_MAX_ORDER;i++) m.b[i]=b_est?b_est[i]:0.0;
    for(int i=0;i<=nc&&i<=STR_MAX_ORDER;i++) m.c[i]=c_est?c_est[i]:((i==0)?1.0:0.0);
    return str_minvar_design(&m);
}

void str_minvar_compute_u(const STRMinimumVariance* mv, const STRController* ctrl, double* u_out) {
    /* u(t) = -(G*y(t) + BF*u(t) - b0*u(t)*F(z)) / (b0*f0)
     * Simplified: use FIR form */
    if(!mv||!ctrl||!u_out) return;
    double u=0.0;
    for(int i=0;i<=mv->G.degree&&i<=STR_MAX_ORDER;i++)
        u-=mv->G.coeff[i]*ctrl->y_prev[i];
    double bf_den=0.0;
    int i;
    for(i=0;i<=mv->BF.degree&&i<=STR_MAX_ORDER;i++) {
        if(i==0) bf_den+=mv->BF.coeff[i];
        else u-=mv->BF.coeff[i]*ctrl->u_prev[i-1];
    }
    if(fabs(bf_den)>STR_EPSILON) u/=bf_den;
    *u_out=u;
}

void str_minvar_simulate(const STRARMAXModel* model, const STRMinimumVariance* mv,
    int N, double noise_std, double* y_out, double* u_out, double* cost_out) {
    if(!model||!mv||N<=0) return;
    double *yh=calloc(N+STR_MAX_ORDER,sizeof(double));
    double *uh=calloc(N+STR_MAX_ORDER,sizeof(double));
    if(!yh||!uh){free(yh);free(uh);return;}
    STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
    double cost=0.0;
    for(int t=0;t<N;t++){
        double e_noise=noise_std*((double)rand()/RAND_MAX-0.5)*2.0*sqrt(3.0);
        yh[t]=str_armax_simulate(model,uh,e_noise,t,yh);
        for(int i=STR_MAX_ORDER;i>0;i--) ctrl.y_prev[i]=ctrl.y_prev[i-1];
        ctrl.y_prev[0]=yh[t];
        double u_cmd;
        str_minvar_compute_u(mv,&ctrl,&u_cmd);
        uh[t]=str_saturate(u_cmd,-100.0,100.0);
        for(int i=STR_MAX_ORDER;i>0;i--) ctrl.u_prev[i]=ctrl.u_prev[i-1];
        ctrl.u_prev[0]=uh[t];
        cost+=yh[t]*yh[t];
        if(y_out) y_out[t]=yh[t];
        if(u_out) u_out[t]=uh[t];
    }
    if(cost_out) *cost_out=cost/N;
    free(yh); free(uh);
}

STRMinimumVariance str_minvar_design_typed(const STRARMAXModel* model, MVRegulatorType type, double rho) {
    STRMinimumVariance mv=str_minvar_design(model);
    mv.control_penalty=rho;
    switch(type){
        case MV_STANDARD: break;
        case MV_MOVING_AVERAGE: {mv.control_penalty=0.0; break;}
        case MV_WEIGHTED: {mv.control_penalty=rho; break;}
        case MV_DEADBEAT_MV: {mv.control_penalty=0.0; break;}
    }
    return mv;
}

void str_minvar_kstep_predictor(const STRARMAXModel* model, int k,
    const double* y_hist, const double* u_hist, int t, double* y_pred) {
    if(!model||!y_pred||k<1) return;
    *y_pred=0.0;
    for(int i=1;i<=model->na;i++)
        if(t+k-i>=0&&y_hist) *y_pred-=model->a[i]*y_hist[t+k-i];
    for(int i=0;i<=model->nb;i++)
        if(t+k-model->delay-i>=0&&u_hist) *y_pred+=model->b[i]*u_hist[t+k-model->delay-i];
}

double str_minvar_prediction_error_variance(const STRMinimumVariance* mv,
    const STRARMAXModel* model) {
    if(!mv||!model) return 0.0;
    double F_sum=0.0;
    for(int i=0;i<=mv->F.degree&&i<=STR_MAX_ORDER;i++) F_sum+=mv->F.coeff[i]*mv->F.coeff[i];
    return F_sum;
}

bool str_minvar_is_stable(const STRMinimumVariance* mv, const STRARMAXModel* model) {
    if(!mv||!model) return false;
    return str_armax_is_minimum_phase(model)&&str_armax_is_stable(model);
}

bool str_minvar_requires_minimum_phase(const STRARMAXModel* model) {
    return !str_armax_is_minimum_phase(model);
}

double str_minvar_stability_margin(const STRMinimumVariance* mv, const STRARMAXModel* model) {
    if(!mv||!model) return 0.0;
    STRPolynomial Bp=str_poly_create(model->nb,model->b,false);
    double rr[STR_MAX_ORDER], ii[STR_MAX_ORDER];
    str_poly_roots(&Bp,rr,ii,Bp.degree);
    double min_margin=1e10;
    for(int i=0;i<Bp.degree;i++){
        double mag=sqrt(rr[i]*rr[i]+ii[i]*ii[i]);
        double margin=1.0-mag;
        if(margin<min_margin) min_margin=margin;
    }
    return min_margin;
}

void str_minvar_implicit_update(STRSelfTuningRegulator* str, double y, double u,
    double y_ref, double* u_next) {
    if(!str||!u_next) return;
    (void)y_ref;
    STRRegressionVector phi=str_reg_create(str->estimator.dim);
    str_reg_update(&phi,y,u);
    str_estimator_update(&str->estimator,&phi,y);
    str->y=y; str->u=u;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&str->estimator,theta);
    double u_cmd=0.0;
    int d=(str->model.delay<1)?1:str->model.delay;
    for(int i=0;i<str->model.na&&i+d<STR_MAX_PARAMS;i++)
        u_cmd-=theta[i+d]*y;
    *u_next=str_saturate(u_cmd,str->u_min,str->u_max);
    str->t++;
}

void str_minvar_implicit_reset(STRSelfTuningRegulator* str) {
    if(str) str_reset(str,STR_DEFAULT_DELTA);
}

void str_minvar_feedforward_u(const STRMinimumVariance* mv, const STRController* ctrl,
    double disturbance, double* u_out) {
    if(!mv||!ctrl||!u_out) return;
    double u_base,u_ff=disturbance;
    str_minvar_compute_u(mv,ctrl,&u_base);
    *u_out=u_base-u_ff;
}

double str_minvar_load_disturbance_rejection(const STRMinimumVariance* mv,
    const STRARMAXModel* model) {
    if(!mv||!model) return 0.0;
    double G_sum=0.0;
    for(int i=0;i<=mv->G.degree;i++) G_sum+=fabs(mv->G.coeff[i]);
    return 1.0/(1.0+G_sum);
}
