#ifndef STR_RLS_H
#define STR_RLS_H
#include "str_core.h"
/*
 * Recursive Least Squares (RLS) for STR
 * Based on: Ljung (1999), System Identification
 *           Astrom & Wittenmark (2013), Ch.3
 *
 * RLS is the core estimation algorithm in STR.
 * It recursively estimates parameters of the ARMAX model.
 *
 * Standard RLS:
 *   K(t)   = P(t-1)*phi(t) / (lambda + phi^T*P(t-1)*phi)
 *   e(t)   = y(t) - phi^T*theta(t-1)
 *   theta(t) = theta(t-1) + K(t)*e(t)
 *   P(t)   = (I - K(t)*phi^T) * P(t-1) / lambda
 *
 * Forgetting factor lambda in (0,1] controls adaptation speed.
 * lambda=1: no forgetting (stationary systems)
 * lambda<1: faster adaptation (time-varying systems)
 */

/* RLS Algorithm Variants */
typedef enum {
    RLS_STANDARD,           /* Standard RLS with forgetting factor */
    RLS_COVARIANCE_RESET,   /* RLS with covariance resetting */
    RLS_DIRECTIONAL,        /* Directional forgetting (Kulhavy, 1987) */
    RLS_EXPONENTIAL,        /* Exponential forgetting */
    RLS_UDF,                /* UD-factorized RLS (Bierman, 1977) */
    RLS_NORMALIZED,         /* Normalized gradient */
    RLS_PROJECTION,         /* Projection algorithm (Goodwin et al., 1980) */
    RLS_KALMAN              /* Kalman filter interpretation */
} RLSAlgorithmType;

/* UD-factorized RLS: P = U*D*U^T (numerically stable) */
typedef struct {
    double U[STR_MAX_PARAMS * STR_MAX_PARAMS];  /* unit upper triangular */
    double D[STR_MAX_PARAMS];                   /* diagonal */
    int    dim;
} RLSUDFactor;

/* Information matrix form: R(t) = P^{-1}(t) */
typedef struct {
    double R[STR_MAX_PARAMS * STR_MAX_PARAMS];  /* information matrix */
    double rho[STR_MAX_PARAMS];                 /* R*theta (precomputed) */
    int    dim;
} RLSInformationForm;

/* Core RLS API */
void  str_rls_update(STRParameterEstimator* est, const STRRegressionVector* phi, double y);
void  str_rls_update_ud(RLSUDFactor* ud, STRParameterEstimator* est, const STRRegressionVector* phi, double y);
void  str_rls_update_info_form(RLSInformationForm* info, STRParameterEstimator* est, const STRRegressionVector* phi, double y);

/* RLS with variable forgetting */
void  str_rls_set_forgetting(STRParameterEstimator* est, double lambda);
void  str_rls_variable_forgetting(STRParameterEstimator* est, const STRRegressionVector* phi, double y,
                                   double lambda_min, double lambda_max, double rho);
void  str_rls_constant_trace(STRParameterEstimator* est, const STRRegressionVector* phi, double y,
                              double trace_target);

/* Covariance management */
void  str_rls_covariance_reset(STRParameterEstimator* est, double scale);
void  str_rls_regularize(STRParameterEstimator* est, double delta);
void  str_rls_check_excitation(const STRRegressionVector* phi, double threshold, bool* is_excited);

/* Dead zone for robustness */
double str_rls_deadzone(double prediction_error, double deadzone_width);
void   str_rls_update_deadzone(STRParameterEstimator* est, const STRRegressionVector* phi,
                                double y, double deadzone_width);

/* Multiple model RLS */
typedef struct {
    STRParameterEstimator models[4];
    double                weights[4];
    int                   n_models;
    double                posterior[4];
} RLSMultipleModels;
void str_rls_mm_init(RLSMultipleModels* mm, int n_models, double* lambda_vals, int dim);
void str_rls_mm_update(RLSMultipleModels* mm, const STRRegressionVector* phi, double y);
void str_rls_mm_combine(const RLSMultipleModels* mm, double* theta_out);

/* ELS (Extended Least Squares) for ARMAX with colored noise */
void str_els_update(STRParameterEstimator* est, const STRRegressionVector* phi, double y,
                    double* eps_history, int nc);
void str_els_residual(const STRParameterEstimator* est, const STRRegressionVector* phi,
                      double y, const double* eps_history, int nc, double* residual);

/* Convergence diagnostics */
double str_rls_parameter_change(const STRParameterEstimator* est, const double* theta_prev);
double str_rls_confidence_interval(const STRParameterEstimator* est, int param_idx, double alpha);
bool   str_rls_has_converged(const STRParameterEstimator* est, double tol, int window);

/* Initialization utilities */
void str_rls_init_covariance(STRParameterEstimator* est, double diagonal_value);
void str_rls_init_theta(STRParameterEstimator* est, const double* initial_guess);
void str_rls_init_from_prior(STRParameterEstimator* est, const double* theta0, const double* P0);

#endif /* STR_RLS_H */
