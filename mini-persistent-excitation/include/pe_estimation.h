/**
 * @file pe_estimation.h
 * @brief PE in Parameter Estimation
 */

#ifndef PE_ESTIMATION_H
#define PE_ESTIMATION_H

#include "pe_core.h"
#include "pe_convergence.h"

/* RLS Estimator */
typedef struct {
    double *theta;
    double *P;
    int     dim;
    double  lambda;
    double  prediction_error;
    int64_t sample_count;
} pe_rls_estimator_t;

/* LMS Filter */
typedef struct {
    double *theta;
    int     dim;
    double  mu;
    double  error;
    double  mse_estimate;
    int64_t iteration;
} pe_lms_filter_t;

/* Gradient Estimator */
typedef struct {
    double *theta;
    double *gamma;
    int     dim;
    double  error;
} pe_gradient_estimator_t;

/* ARX Model */
typedef struct {
    int     na;
    int     nb;
    int     nk;
    double *y_history;
    double *u_history;
    int     history_idx;
} pe_arx_model_t;

/* FIR Model */
typedef struct {
    int     order;
    double *coeffs;
    double *input_history;
} pe_fir_model_t;

/* RLS API */
void pe_rls_init(pe_rls_estimator_t *rls, int dim, double lambda, double p0_diag);
void pe_rls_update_pe(pe_rls_estimator_t *rls, const pe_regressor_t *regressor,
                       double output, double *pe_level);
int pe_rls_verify_covariance_decay(const pe_rls_estimator_t *rls, double alpha_pe);

/* LMS API */
void pe_lms_init(pe_lms_filter_t *lms, int dim, double mu);
double pe_lms_update_pe(pe_lms_filter_t *lms, const pe_regressor_t *regressor,
                         double desired, double *pe_indicator);

/* Gradient API */
void pe_gradient_init(pe_gradient_estimator_t *est, int dim, double gamma_diag);
double pe_gradient_step(pe_gradient_estimator_t *est,
                         const pe_regressor_t *regressor,
                         double output, double dt);

/* ARX API */
void pe_arx_init(pe_arx_model_t *arx, int na, int nb, int nk);
void pe_arx_build_regressor(pe_arx_model_t *arx, pe_regressor_t *regressor,
                             double y_new, double u_new);
int pe_arx_check_input_pe(const pe_arx_model_t *arx,
                           const double *input_signal, int num_samples,
                           pe_verification_result_t *result);

/* FIR API */
void pe_fir_init(pe_fir_model_t *fir, int order);
int pe_fir_check_pe(const pe_fir_model_t *fir, const double *input_signal,
                     int num_samples);

#endif /* PE_ESTIMATION_H */
