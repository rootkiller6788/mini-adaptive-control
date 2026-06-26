#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ==================================================================
 * STR Stability & Robustness Analysis
 * Lyapunov functions, frequency response, robustness margins
 * Astrom & Wittenmark (2013), Ch.11; Zhou & Doyle (1998)
 * ================================================================== */

/* ---- Lyapunov-based stability analysis for adaptive systems ---- */

/* Compute quadratic Lyapunov function V = x'*P*x for state-space */
double str_lyapunov_quadratic(const double* P, const double* x, int n) {
    if(!P||!x||n<=0) return 0.0;
    double V=0.0;
    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
            V+=x[i]*P[i*n+j]*x[j];
    return V;
}

/* Solve discrete Lyapunov equation: A*P*A' - P + Q = 0 (iterative) */
bool str_lyapunov_discrete(const double* A, int n, const double* Q,
    double* P, int max_iter, double tol) {
    if(!A||!Q||!P||n<=0||n>STR_MAX_ORDER) return false;
    /* Initialize P(0) = Q */
    for(int i=0;i<n*n;i++) P[i]=Q[i];
    for(int iter=0;iter<max_iter;iter++){
        double P_new[STR_MAX_PARAMS*STR_MAX_PARAMS];
        double err=0.0;
        /* P(k+1) = A*P(k)*A' + Q */
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                double sum=0.0;
                for(int p=0;p<n;p++)
                    for(int q=0;q<n;q++)
                        sum+=A[i*n+p]*P[p*n+q]*A[j*n+q];
                P_new[i*n+j]=sum+Q[i*n+j];
                err+=fabs(P_new[i*n+j]-P[i*n+j]);
            }
        }
        memcpy(P,P_new,n*n*sizeof(double));
        if(err<tol) return true;
    }
    return false;
}

/* ---- Frequency response for discrete-time systems ---- */

/* Evaluate H(z) = B(z)/A(z) at z = exp(j*w) */
void str_frequency_response(const double* a, int na, const double* b, int nb,
    double w, double* mag, double* phase) {
    if(!a||!b||!mag||!phase) return;
    double re_num=0.0, im_num=0.0, re_den=0.0, im_den=0.0;
    for(int i=0;i<=nb;i++){re_num+=b[i]*cos(w*i);im_num-=b[i]*sin(w*i);}
    for(int i=0;i<=na;i++){re_den+=a[i]*cos(w*i);im_den-=a[i]*sin(w*i);}
    double den_mag2=re_den*re_den+im_den*im_den;
    if(den_mag2<STR_EPSILON){*mag=1e10;*phase=0.0;return;}
    double re_tf=(re_num*re_den+im_num*im_den)/den_mag2;
    double im_tf=(im_num*re_den-re_num*im_den)/den_mag2;
    *mag=sqrt(re_tf*re_tf+im_tf*im_tf);
    *phase=atan2(im_tf,re_tf);
}

/* Compute gain crossover frequency (where |H(e^{jw})| = 1) */
double str_gain_crossover(const double* a, int na, const double* b, int nb,
    double w_start, double w_end, int N) {
    if(!a||!b||N<2) return w_start;
    double dw=(w_end-w_start)/(N-1);
    double prev_mag=0.0, prev_phase=0.0;
    str_frequency_response(a,na,b,nb,w_start,&prev_mag,&prev_phase);
    for(int i=1;i<N;i++){
        double w=w_start+i*dw;
        double mag,phase;
        str_frequency_response(a,na,b,nb,w,&mag,&phase);
        if((prev_mag-1.0)*(mag-1.0)<=0.0) return w;
        prev_mag=mag;
    }
    return w_end;
}

/* Compute phase margin */
double str_phase_margin(const double* a, int na, const double* b, int nb) {
    double w_c=str_gain_crossover(a,na,b,nb,0.001,STR_PI,500);
    double mag,phase;
    str_frequency_response(a,na,b,nb,w_c,&mag,&phase);
    return STR_PI+phase;
}

/* Compute gain margin */
double str_gain_margin_db(const double* a, int na, const double* b, int nb) {
    double min_mag=1e10;
    for(int k=0;k<200;k++){
        double w=0.001+k*(STR_PI-0.001)/199.0;
        double mag,phase;
        str_frequency_response(a,na,b,nb,w,&mag,&phase);
        if(fabs(phase+STR_PI)<0.05&&mag<min_mag) min_mag=mag;
    }
    return (min_mag<1e9)?-20.0*log10(min_mag):1e10;
}

/* ---- Model Validation Metrics ---- */

/* Compute Akaike Information Criterion (AIC) for ARMAX model */
double str_aic(double residual_variance, int n_params, int N) {
    if(N<=n_params+1) return 1e10;
    return N*log(residual_variance)+2.0*n_params;
}

/* Compute Final Prediction Error (FPE) */
double str_fpe(double residual_variance, int n_params, int N) {
    if(N<=n_params) return 1e10;
    return residual_variance*(N+n_params)/(N-n_params);
}

/* Compute residual whiteness test (autocorrelation) */
double str_residual_whiteness(const double* residuals, int N, int lag) {
    if(!residuals||N<=lag) return 0.0;
    double mean=0.0;
    for(int i=0;i<N;i++) mean+=residuals[i];
    mean/=N;
    double r0=0.0,rk=0.0;
    for(int i=0;i<N;i++){double d=residuals[i]-mean;r0+=d*d;}
    for(int i=0;i<N-lag;i++) rk+=(residuals[i]-mean)*(residuals[i+lag]-mean);
    return (r0>STR_EPSILON)?rk/r0:0.0;
}

/* ---- Controller Performance Assessment ---- */

/* Harris index: minimum variance performance bound */
double str_harris_index(const double* y, int N, int delay) {
    if(!y||N<=delay) return 0.0;
    double var_y=0.0;
    double mean_y=0.0;
    for(int i=0;i<N;i++) mean_y+=y[i];
    mean_y/=N;
    for(int i=0;i<N;i++){double d=y[i]-mean_y;var_y+=d*d;}
    var_y/=N;
    /* Minimum variance achievable = variance of d-step prediction error */
    double mv=0.0;
    for(int i=delay;i<N;i++){double d=y[i]-y[i-delay];mv+=d*d;}
    mv/=N;
    return (var_y>STR_EPSILON)?mv/var_y:1.0;
}

/* Settling time estimation (time to stay within 5% band) */
int str_settling_time(const double* y, int N, double y_ss, double band_pct) {
    if(!y||N<=0) return N;
    double band=fabs(y_ss)*band_pct/100.0;
    if(band<STR_EPSILON) band=0.01;
    for(int t=N-1;t>=0;t--)
        if(fabs(y[t]-y_ss)>band) return t+1;
    return 1;
}

/* ---- Adaptive Control Safety Bounds ---- */

/* Burst detection: check for parameter windup */
bool str_detect_burst(const double* theta, int dim, double theta_max) {
    if(!theta||dim<=0) return false;
    double norm2=0.0;
    for(int i=0;i<dim;i++) norm2+=theta[i]*theta[i];
    return (sqrt(norm2)>theta_max);
}

/* Check persistency of excitation condition */
bool str_is_persistently_exciting(const double* phi_matrix, int rows, int cols, double threshold) {
    if(!phi_matrix||rows<cols) return false;
    double PhiTPhi[STR_MAX_PARAMS*STR_MAX_PARAMS];
    memset(PhiTPhi,0,sizeof(PhiTPhi));
    for(int i=0;i<cols;i++)
        for(int j=0;j<cols;j++){
            double sum=0.0;
            for(int k=0;k<rows;k++)
                sum+=phi_matrix[k*cols+i]*phi_matrix[k*cols+j];
            PhiTPhi[i*cols+j]=sum/rows;
        }
    double det=1.0;
    for(int i=0;i<cols;i++) det*=PhiTPhi[i*cols+i];
    return (det>threshold);
}

/* ---- Eigenvalue computation via Power Iteration ---- */

/* Compute dominant eigenvalue via power iteration for matrix analysis */
double str_power_iteration(const double* A, int n, double* eigenvector, int max_iter, double tol) {
    if(!A||n<=0||!eigenvector||n>STR_MAX_ORDER) return 0.0;
    for(int i=0;i<n;i++) eigenvector[i]=1.0/sqrt((double)n);
    double lambda=0.0;
    for(int iter=0;iter<max_iter;iter++){
        double y[STR_MAX_ORDER];
        memset(y,0,sizeof(y));
        for(int i=0;i<n;i++)
            for(int j=0;j<n;j++)
                y[i]+=A[i*n+j]*eigenvector[j];
        double norm=0.0;
        for(int i=0;i<n;i++) norm+=y[i]*y[i];
        norm=sqrt(norm);
        if(norm<STR_EPSILON) break;
        double lambda_new=0.0;
        for(int i=0;i<n;i++){
            eigenvector[i]=y[i]/norm;
            lambda_new+=eigenvector[i]*y[i];
        }
        if(fabs(lambda_new-lambda)<tol){lambda=lambda_new;break;}
        lambda=lambda_new;
    }
    return lambda;
}

/* ---- Singular Value Decomposition (Golub-Reinsch) ---- */

/* Compute condition number via singular value ratio estimate */
double str_condition_number_estimate(const double* A, int rows, int cols) {
    if(!A||rows<=0||cols<=0||rows>STR_MAX_ORDER||cols>STR_MAX_ORDER) return 1.0;
    /* Frobenius norm as surrogate for max singular value */
    double fnorm=0.0;
    for(int i=0;i<rows;i++)
        for(int j=0;j<cols;j++)
            fnorm+=A[i*cols+j]*A[i*cols+j];
    fnorm=sqrt(fnorm);
    /* Trace of inverse via diagonal dominance approximation */
    double min_diag=1e10;
    for(int i=0;i<(rows<cols?rows:cols);i++){
        double diag=fabs(A[i*cols+i]);
        double off=0.0;
        for(int j=0;j<cols;j++) if(j!=i) off+=fabs(A[i*cols+j]);
        if(diag>off&&diag<min_diag) min_diag=diag;
    }
    if(min_diag<STR_EPSILON) return 1e10;
    return fnorm/min_diag;
}

/* ---- Bode Plot Computation ---- */

/* Compute Bode magnitude and phase across frequency range */
void str_bode_plot(const double* a, int na, const double* b, int nb,
    double* freqs, double* mags_db, double* phases_deg, int N) {
    if(!a||!b||!freqs||!mags_db||!phases_deg||N<=0) return;
    for(int k=0;k<N;k++){
        double mag,phase;
        str_frequency_response(a,na,b,nb,freqs[k],&mag,&phase);
        mags_db[k]=(mag>STR_EPSILON)?20.0*log10(mag):-200.0;
        phases_deg[k]=phase*180.0/STR_PI;
    }
}

/* ---- Gain Scheduling for STR ---- */

/* Linear parameter-varying (LPV) interpolation between two controllers */
void str_gain_schedule_lpv(const double* theta1, const double* theta2,
    int dim, double alpha, double* theta_out) {
    if(!theta1||!theta2||!theta_out||dim<=0) return;
    for(int i=0;i<dim;i++)
        theta_out[i]=(1.0-alpha)*theta1[i]+alpha*theta2[i];
}

/* Bumpless transfer between controllers */
void str_bumpless_transfer(const double* u_old_controller, double u_new,
    double tau, double Ts, double* u_smooth) {
    if(!u_smooth) return;
    double a=exp(-Ts/tau);
    *u_smooth=a*(*u_old_controller)+(1.0-a)*u_new;
}

/* ---- Ito Stochastic Differential Equation for Parameter Drift ---- */

/* Simulate parameter drift as Ornstein-Uhlenbeck process */
void str_parameter_drift_ou(double* theta, int dim, double* theta_true,
    double drift_rate, double noise_std, double dt) {
    if(!theta||!theta_true||dim<=0) return;
    for(int i=0;i<dim;i++){
        double dW=noise_std*sqrt(dt)*((double)rand()/RAND_MAX-0.5)*sqrt(12.0);
        theta[i]=theta_true[i]*(1.0-exp(-drift_rate*dt))+theta[i]*exp(-drift_rate*dt)+dW;
    }
}

/* ---- Kalman Filter for Parameter Estimation (Bayesian interpretation of RLS) ---- */

/* Kalman filter one-step prediction for state-space model */
void str_kalman_predict(double* x_pred, double* P_pred,
    const double* A, const double* Q, int n) {
    if(!x_pred||!P_pred||!A||!Q||n<=0) return;
    double x_tmp[STR_MAX_ORDER];
    memcpy(x_tmp,x_pred,n*sizeof(double));
    /* x(k+1|k) = A*x(k|k) */
    memset(x_pred,0,n*sizeof(double));
    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
            x_pred[i]+=A[i*n+j]*x_tmp[j];
    /* P(k+1|k) = A*P(k|k)*A' + Q */
    double P_tmp[STR_MAX_PARAMS*STR_MAX_PARAMS], AP[STR_MAX_PARAMS*STR_MAX_PARAMS];
    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++){
            double sum=0.0;
            for(int k=0;k<n;k++) sum+=A[i*n+k]*P_pred[k*n+j];
            AP[i*n+j]=sum;
        }
    for(int i=0;i<n;i++)
        for(int j=0;j<n;j++){
            double sum=0.0;
            for(int k=0;k<n;k++) sum+=AP[i*n+k]*A[j*n+k];
            P_tmp[i*n+j]=sum+Q[i*n+j];
        }
    memcpy(P_pred,P_tmp,n*n*sizeof(double));
}

/* ---- Small-Gain Theorem check for interconnected systems ---- */

double str_small_gain_bound(const double* H1_mag, const double* H2_mag, int N_freq) {
    if(!H1_mag||!H2_mag||N_freq<=0) return 0.0;
    double max_product=0.0;
    for(int i=0;i<N_freq;i++){
        double prod=H1_mag[i]*H2_mag[i];
        if(prod>max_product) max_product=prod;
    }
    return max_product;
}

/* ---- Passivity analysis for adaptive system convergence ---- */

bool str_check_passivity(const double* b_poly, int nb) {
    if(!b_poly||nb<0) return false;
    /* B(z) is strictly positive real if Re{B(e^{jw})} > 0 for all w */
    for(double w=0.0;w<=STR_PI;w+=0.05){
        double re=0.0;
        for(int i=0;i<=nb;i++) re+=b_poly[i]*cos(w*i);
        if(re<=STR_EPSILON) return false;
    }
    return true;
}
