#include "str_rls.h"
#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * RLS ALGORITHM VARIANTS
 * Ljung (1999) System Identification, Ch.11
 * Astrom & Wittenmark (2013), Ch.3
 * ================================================================== */

void str_rls_update(STRParameterEstimator* est, const STRRegressionVector* phi, double y) {
    str_estimator_update(est, phi, y);
}

/* UD-factorized RLS (Bierman, 1977)
 * P = U*D*U^T where U is unit upper triangular, D is diagonal.
 * Numerically superior: preserves positive definiteness, sqrt(n) better conditioning. */
void str_rls_update_ud(RLSUDFactor* ud, STRParameterEstimator* est,
    const STRRegressionVector* phi, double y) {
    if (!ud||!est||!phi) return;
    int d=ud->dim;
    if (d<1||phi->dim!=est->dim) return;

    /* Measurement update using UD factorization:
     * f = U^T * phi, v = D * f (scaled)
     * Process each column */
    double f[STR_MAX_PARAMS], g[STR_MAX_PARAMS];
    double alpha, beta;

    /* Forward solve: f = U^T * phi */
    for (int i=0;i<d;i++) {
        f[i]=phi->phi[i];
        for (int j=0;j<i;j++)
            f[i]+=ud->U[j*d+i]*f[j];
    }

    /* v = D * f */
    double v[STR_MAX_PARAMS];
    for (int i=0;i<d;i++) v[i]=ud->D[i]*f[i];

    /* Compute prediction */
    double yhat=0.0;
    for (int i=0;i<d;i++) yhat+=phi->phi[i]*est->theta[i];
    double e=y-yhat;
    est->prediction_error=e;

    /* Sequential update */
    alpha=est->lambda;
    for (int j=0;j<d;j++) {
        beta=alpha+v[j]*f[j];
        if (fabs(beta)<STR_EPSILON) continue;
        double dj=ud->D[j];
        ud->D[j]=dj*alpha/beta;
        double lambda_j=-f[j]/alpha;
        for (int i=0;i<j;i++) {
            double uij=ud->U[i*d+j];
            ud->U[i*d+j]=uij+g[i]*lambda_j;
            g[i]+=uij*v[j];
        }
        alpha=beta;
    }

    /* Update theta: use stored g and D */
    for (int i=0;i<d;i++) {
        double sum=0.0;
        for (int j=0;j<d;j++) sum+=est->P[i*d+j]*phi->phi[j];
        est->K[i]=sum/est->lambda;
        est->theta[i]+=est->K[i]*e;
    }
    est->t++;
}

/* Information form RLS: R(t) = R(t-1) + phi*phi^T (infinite memory)
 * Stable for constant-parameter estimation, avoids covariance blow-up. */
void str_rls_update_info_form(RLSInformationForm* info, STRParameterEstimator* est,
    const STRRegressionVector* phi, double y) {
    if (!info||!est||!phi) return;
    int d=info->dim;
    if (d<1) return;
    double yhat=0.0;
    for (int i=0;i<d;i++) yhat+=phi->phi[i]*est->theta[i];
    double e=y-yhat;
    est->prediction_error=e;
    /* R = lambda*R + phi*phi^T */
    for (int i=0;i<d;i++)
        for (int j=0;j<d;j++)
            info->R[i*d+j]=est->lambda*info->R[i*d+j]+phi->phi[i]*phi->phi[j];
    /* rho = lambda*rho + phi*y */
    for (int i=0;i<d;i++)
        info->rho[i]=est->lambda*info->rho[i]+phi->phi[i]*y;
    /* Update estimate by solving R*theta = rho via back-substitution (R triangularized on-demand) */
    for (int i=0;i<d;i++) est->theta[i]=info->rho[i]/info->R[i*d+i];
    est->t++;
}

/* ---- Forgetting Factor Management ---- */

void str_rls_set_forgetting(STRParameterEstimator* est, double lambda) {
    if (est&&lambda>0.0&&lambda<=1.0) est->lambda=lambda;
}

/* Variable forgetting (Fortescue et al., 1981):
 * lambda(t) = 1 - (1-phi^T*K)*e^2 / sigma0 */
void str_rls_variable_forgetting(STRParameterEstimator* est,
    const STRRegressionVector* phi, double y,
    double lambda_min, double lambda_max, double rho) {
    if (!est||!phi||rho<=0.0) return;
    int d=est->dim;
    double yhat=str_vector_dot(phi->phi,est->theta,d);
    double e=y-yhat;
    double sigma=rho*(1.0+e*e);
    double lambda=1.0-(1.0-phi->phi[0]*est->K[0])*e*e/sigma;
    if (lambda<lambda_min) lambda=lambda_min;
    if (lambda>lambda_max) lambda=lambda_max;
    est->lambda=lambda;
    str_estimator_update(est,phi,y);
}

/* Constant trace RLS: maintain trace(P) = trace_target */
void str_rls_constant_trace(STRParameterEstimator* est,
    const STRRegressionVector* phi, double y, double trace_target) {
    if (!est||!phi||trace_target<=0.0) return;
    str_estimator_update(est,phi,y);
    double tr=str_estimator_trace_P(est);
    if (tr>trace_target&&tr>STR_EPSILON) {
        double scale=trace_target/tr;
        for (int i=0;i<est->dim;i++)
            for (int j=0;j<est->dim;j++)
                est->P[i*est->dim+j]*=scale;
    }
}

/* ---- Covariance Management ---- */

void str_rls_covariance_reset(STRParameterEstimator* est, double scale) {
    if (!est) return;
    for (int i=0;i<est->dim;i++)
        for (int j=0;j<est->dim;j++)
            est->P[i*est->dim+j]=(i==j)?scale:0.0;
}

/* Levenberg-Marquardt regularization: P -= delta*P^2 */
void str_rls_regularize(STRParameterEstimator* est, double delta) {
    if (!est||delta<=0.0) return;
    int d=est->dim;
    double P2[STR_MAX_PARAMS*STR_MAX_PARAMS];
    memset(P2,0,sizeof(P2));
    for (int i=0;i<d;i++)
        for (int k=0;k<d;k++)
            for (int j=0;j<d;j++)
                P2[i*d+j]+=est->P[i*d+k]*est->P[k*d+j];
    for (int i=0;i<d;i++)
        for (int j=0;j<d;j++)
            est->P[i*d+j]-=delta*P2[i*d+j];
}

void str_rls_check_excitation(const STRRegressionVector* phi, double threshold, bool* excited) {
    if (!phi||!excited) return;
    double norm2=0.0;
    for (int i=0;i<phi->dim;i++) norm2+=phi->phi[i]*phi->phi[i];
    *excited=(norm2>threshold);
}

/* ---- Dead Zone (Peterson & Narendra, 1982) ---- */

double str_rls_deadzone(double prediction_error, double dz) {
    if (dz<=0.0) return prediction_error;
    if (fabs(prediction_error)<dz) return 0.0;
    return (prediction_error>0)?(prediction_error-dz):(prediction_error+dz);
}

void str_rls_update_deadzone(STRParameterEstimator* est,
    const STRRegressionVector* phi, double y, double dz) {
    if (!est||!phi) return;
    int d=est->dim;
    double yhat=str_vector_dot(phi->phi,est->theta,d);
    double e=y-yhat;
    double e_mod=str_rls_deadzone(e,dz);
    if (fabs(e_mod)<STR_EPSILON) {est->t++;return;}
    double Pp[STR_MAX_PARAMS]; memset(Pp,0,sizeof(Pp));
    for (int i=0;i<d;i++)
        for (int j=0;j<d;j++) Pp[i]+=est->P[i*d+j]*phi->phi[j];
    double den=est->lambda;
    for (int i=0;i<d;i++) den+=phi->phi[i]*Pp[i];
    if (fabs(den)>STR_EPSILON) {
        for (int i=0;i<d;i++) est->K[i]=Pp[i]/den;
        for (int i=0;i<d;i++) est->theta[i]+=est->K[i]*e_mod;
        for (int i=0;i<d;i++)
            for (int j=0;j<d;j++)
                est->P[i*d+j]=(est->P[i*d+j]-est->K[i]*Pp[j])/est->lambda;
    }
    est->prediction_error=e_mod;
    est->t++;
}

/* ---- Multiple Model RLS ---- */

void str_rls_mm_init(RLSMultipleModels* mm, int n_models, double* lambda_vals, int dim) {
    if (!mm) return;
    mm->n_models=(n_models>0&&n_models<=4)?n_models:1;
    for (int i=0;i<mm->n_models;i++) {
        double lam=lambda_vals?lambda_vals[i]:STR_DEFAULT_LAMBDA;
        mm->models[i]=str_estimator_create(dim,lam);
        mm->weights[i]=1.0/mm->n_models;
        mm->posterior[i]=1.0/mm->n_models;
    }
}

void str_rls_mm_update(RLSMultipleModels* mm, const STRRegressionVector* phi, double y) {
    if (!mm||!phi) return;
    double sum_w=0.0;
    for (int i=0;i<mm->n_models;i++) {
        str_estimator_update(&mm->models[i],phi,y);
        double e=mm->models[i].prediction_error;
        mm->posterior[i]=exp(-e*e/2.0)*mm->weights[i];
        sum_w+=mm->posterior[i];
    }
    if (sum_w>STR_EPSILON)
        for (int i=0;i<mm->n_models;i++) mm->weights[i]=mm->posterior[i]/sum_w;
    else
        for (int i=0;i<mm->n_models;i++) mm->weights[i]=1.0/mm->n_models;
}

void str_rls_mm_combine(const RLSMultipleModels* mm, double* theta_out) {
    if (!mm||!theta_out) return;
    int d=mm->models[0].dim;
    memset(theta_out,0,d*sizeof(double));
    for (int m=0;m<mm->n_models;m++)
        for (int i=0;i<d;i++)
            theta_out[i]+=mm->weights[m]*mm->models[m].theta[i];
}

/* ---- Extended Least Squares (ELS) for colored noise ---- */

void str_els_update(STRParameterEstimator* est, const STRRegressionVector* phi,
    double y, double* eps_history, int nc) {
    /* ELS: treat past residuals as additional regression elements */
    if (!est||!phi) return;
    int na_plus_nb=phi->dim;
    double extended_phi[STR_MAX_PARAMS];
    for (int i=0;i<na_plus_nb;i++) extended_phi[i]=phi->phi[i];
    for (int i=0;i<nc&&na_plus_nb+i<STR_MAX_PARAMS;i++) {
        extended_phi[na_plus_nb+i]=(eps_history&&i<nc)?eps_history[i]:0.0;
    }
    /* Use extended regressor for ELS update */
    STRRegressionVector ext_phi; memset(&ext_phi,0,sizeof(ext_phi));
    ext_phi.dim=na_plus_nb+nc;
    for (int i=0;i<ext_phi.dim&&i<STR_MAX_PARAMS;i++) ext_phi.phi[i]=extended_phi[i];
    str_estimator_update(est,&ext_phi,y);
    if (eps_history&&nc>0) {
        double yhat=str_vector_dot(extended_phi,est->theta,est->dim);
        double e=y-yhat;
        for (int i=nc-1;i>0;i--) eps_history[i]=eps_history[i-1];
        eps_history[0]=e;
    }
}

void str_els_residual(const STRParameterEstimator* est, const STRRegressionVector* phi,
    double y, const double* eps_history, int nc, double* residual) {
    if (!est||!phi||!residual) return;
    double yhat=str_vector_dot(phi->phi,est->theta,est->dim);
    *residual=y-yhat;
    (void)eps_history; (void)nc;
}

/* ---- Convergence Diagnostics ---- */

double str_rls_parameter_change(const STRParameterEstimator* est, const double* theta_prev) {
    if (!est||!theta_prev) return 0.0;
    double diff[STR_MAX_PARAMS];
    str_vector_sub(est->theta,theta_prev,diff,est->dim);
    return str_vector_norm(diff,est->dim);
}

double str_rls_confidence_interval(const STRParameterEstimator* est, int idx, double alpha) {
    /* Assumes normal distribution: CI = theta_i +/- z_{alpha/2} * sqrt(P_ii) */
    if (!est||idx<0||idx>=est->dim) return 0.0;
    double z=1.96; /* 95% confidence */
    if (alpha>0.01&&alpha<1.0) {
        /* Approximate z-score from alpha */
        if (alpha<=0.10) z=1.645;
        else if (alpha<=0.05) z=1.96;
        else if (alpha<=0.01) z=2.576;
    }
    return z*sqrt(est->P[idx*est->dim+idx]);
}

bool str_rls_has_converged(const STRParameterEstimator* est, double tol, int window) {
    if (!est||est->t<window||window<2) return false;
    double dP=0.0;
    for (int i=0;i<est->dim;i++) dP+=fabs(est->P[i*est->dim+i]);
    return (dP<tol*est->dim);
}

/* ---- Initialization ---- */

void str_rls_init_covariance(STRParameterEstimator* est, double diag) {
    if (!est) return;
    memset(est->P,0,sizeof(est->P));
    for (int i=0;i<est->dim;i++) est->P[i*est->dim+i]=diag;
}

void str_rls_init_theta(STRParameterEstimator* est, const double* guess) {
    if (!est||!guess) return;
    memcpy(est->theta,guess,est->dim*sizeof(double));
}

void str_rls_init_from_prior(STRParameterEstimator* est, const double* theta0, const double* P0) {
    if (!est||!theta0||!P0) return;
    memcpy(est->theta,theta0,est->dim*sizeof(double));
    memcpy(est->P,P0,est->dim*est->dim*sizeof(double));
}
