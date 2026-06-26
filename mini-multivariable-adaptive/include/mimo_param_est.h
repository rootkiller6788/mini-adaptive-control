#ifndef MIMO_PARAM_EST_H
#define MIMO_PARAM_EST_H

#include "mimo_core.h"

/*
 * MIMO Parameter Estimation Algorithms
 *
 * References:
 *   Ljung, L. (1999). System Identification: Theory for the User, 2nd ed.
 *   Astrom & Wittenmark (1995). Adaptive Control, 2nd ed. Ch. 2-3.
 *   Goodwin & Sin (1984). Adaptive Filtering Prediction and Control. Ch. 3-6.
 *   Slotine & Li (1991). Applied Nonlinear Control. Ch. 8.
 */

/* Recursive Least Squares (RLS) state */
typedef struct {
    double* P;
    double* theta_hat;
    double* K;
    double* phi;
    double lambda;
    double P_trace_max;
    double P_reset_value;
    int n_params;
    int iter;
} MimoRLS;

/* Gradient estimator state (MIT rule) */
typedef struct {
    double* theta_hat;
    double* phi;
    double gamma;
    double* alpha;
    int n_params;
} MimoGradient;

/* Normalized gradient estimator */
typedef struct {
    double* theta_hat;
    double* phi;
    double gamma;
    double beta;
    double m_sq;
    int n_params;
} MimoNormalizedGrad;

/* Projection estimator with convex parameter bounds */
typedef struct {
    double* theta_hat;
    double* theta_min;
    double* theta_max;
    double* phi;
    double gamma;
    int n_params;
} MimoProjectionEst;

/* ---- RLS Functions ---- */
MimoRLS* mimo_rls_create(int n_params, double lambda, double P0);
void mimo_rls_free(MimoRLS* rls);

/** RLS update step:
 *  theta(t+1) = theta(t) + K(t)*[y(t) - phi^T(t)*theta(t)]
 *  K(t) = P(t)*phi(t) / [lambda + phi^T(t)*P(t)*phi(t)]
 *  P(t+1) = [I - K(t)*phi^T(t)]*P(t) / lambda */
int mimo_rls_update(MimoRLS* rls, const double* phi, double y, double* theta_out, double* P_out);

/** RLS with UD factorization for numerical stability (Bierman, 1977) */
int mimo_rls_ud_update(MimoRLS* rls, const double* phi, double y,
                        double* U, double* D, double* theta_out);

/** RLS with directional forgetting (Kulhavy, 1987) */
int mimo_rls_directional_forget(MimoRLS* rls, const double* phi, double y,
                                 double rho, double* theta_out);

/** Reset covariance matrix to prevent estimator windup */
void mimo_rls_covariance_reset(MimoRLS* rls);

/** Compute information content: I = -log(det(P)) */
double mimo_rls_information(const MimoRLS* rls);

/** Check if RLS has converged */
bool mimo_rls_converged(const MimoRLS* rls, double epsilon);

/** Extract parameter estimates */
void mimo_rls_get_theta(const MimoRLS* rls, double* theta);

/* ---- Gradient Estimation Functions ---- */
MimoGradient* mimo_gradient_create(int n_params, double gamma);
void mimo_gradient_free(MimoGradient* grad);

/** Gradient update (MIT rule):
 *  dtheta/dt = -gamma * phi * e, e = phi^T*theta - y */
int mimo_gradient_update(MimoGradient* grad, const double* phi, double y,
                          double* theta_out, double dt);

/** Normalized gradient: dtheta/dt = -gamma*phi*e / (1 + alpha*phi^T*phi) */
int mimo_gradient_normalized_update(MimoGradient* grad, const double* phi, double y,
                                     double alpha, double dt, double* theta_out);

void mimo_gradient_get_theta(const MimoGradient* grad, double* theta);

/* ---- Normalized Gradient Functions ---- */
MimoNormalizedGrad* mimo_normgrad_create(int n_params, double gamma, double beta);
void mimo_normgrad_free(MimoNormalizedGrad* ng);

/** Normalized gradient update:
 *  theta(t+1) = theta(t) - gamma*phi*(phi^T*theta - y)/(beta + phi^T*phi) */
int mimo_normgrad_update(MimoNormalizedGrad* ng, const double* phi, double y,
                          double* theta_out);
void mimo_normgrad_get_theta(const MimoNormalizedGrad* ng, double* theta);

/* ---- Projection Estimator Functions ---- */
MimoProjectionEst* mimo_projection_create(int n_params, double gamma,
                                           const double* theta_min,
                                           const double* theta_max);
void mimo_projection_free(MimoProjectionEst* proj);

/** Projection update: dtheta/dt = Proj[-gamma * phi * e] */
int mimo_projection_update(MimoProjectionEst* proj, const double* phi, double y,
                            double dt, double* theta_out);
bool mimo_projection_check(const MimoProjectionEst* proj);
void mimo_projection_get_theta(const MimoProjectionEst* proj, double* theta);

/* ---- Model Validation ---- */
double mimo_prediction_error(const double* phi, const double* theta,
                              double y, int n_params);
double mimo_aic(const double* errors, int N, int k);
double mimo_bic(const double* errors, int N, int k);
bool mimo_residual_whiteness(const double* errors, int N, int max_lag);
bool mimo_residual_zero_mean(const double* errors, int N);
bool mimo_cross_correlation_test(const double* u, const double* e, int N, int max_lag);

#endif /* MIMO_PARAM_EST_H */
