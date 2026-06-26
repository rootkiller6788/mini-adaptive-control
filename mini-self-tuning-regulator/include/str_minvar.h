#ifndef STR_MINVAR_H
#define STR_MINVAR_H
#include "str_core.h"
/*
 * Minimum Variance Self-Tuning Regulator
 * Based on: Astrom & Wittenmark (1973)
 *           Clarke & Gawthrop (1975, 1979)
 *
 * Minimizes: J = E{ y^2(t+d) }
 *   i.e., minimize output variance at the delay horizon.
 *
 * The minimum variance controller is the simplest STR design.
 * For minimum-phase systems, it cancels all process zeros.
 * For non-minimum-phase systems, it leads to instability.
 *
 * Plant: A(z)*y(t) = B(z)*u(t-d) + C(z)*e(t)
 * Diophantine: C(z) = A(z)*F(z) + z^{-d}*G(z)
 * MV controller: u(t) = -(G(z)/B(z)/F(z)) * y(t)
 */

/* MV controller internal data */
typedef struct {
    STRPolynomial F;         /* quotient polynomial, deg = d-1 */
    STRPolynomial G;         /* remainder polynomial, deg = max(na-1, nc-d) */
    STRPolynomial BF;        /* B*F (combined numerator) */
    bool          is_design_valid;
    double        achieved_variance;
    double        control_penalty;   /* for GMV: penalty on u(t) */
} STRMinimumVariance;

/* Minimum variance controller computation */
STRMinimumVariance str_minvar_design(const STRARMAXModel* model);
STRMinimumVariance str_minvar_design_from_estimates(const double* a_est, int na,
                                                     const double* b_est, int nb,
                                                     const double* c_est, int nc, int delay);
void   str_minvar_compute_u(const STRMinimumVariance* mv, const STRController* ctrl,
                             double* u_out);
void   str_minvar_simulate(const STRARMAXModel* model, const STRMinimumVariance* mv,
                            int N, double noise_std, double* y_out, double* u_out,
                            double* cost_out);

/* Diophantine equation for MV: C = A*F + z^{-d}*G */
bool   str_minvar_diophantine(const double* a, int na, const double* c, int nc,
                               int delay, double* F, int* degF, double* G, int* degG);
void   str_minvar_polynomial_division(const STRPolynomial* num, const STRPolynomial* den,
                                       STRPolynomial* quot, STRPolynomial* rem);

/* MV regulator variants */
typedef enum {
    MV_STANDARD,        /* Basic minimum variance */
    MV_MOVING_AVERAGE,  /* k-step-ahead predictor */
    MV_WEIGHTED,        /* Weighted MV: min E{y^2 + rho*u^2} */
    MV_DEADBEAT_MV      /* Deadbeat minimum variance (all poles at 0) */
} MVRegulatorType;
STRMinimumVariance str_minvar_design_typed(const STRARMAXModel* model, MVRegulatorType type, double rho);

/* k-step-ahead predictor */
void   str_minvar_kstep_predictor(const STRARMAXModel* model, int k, const double* y_hist,
                                   const double* u_hist, int t, double* y_pred);
double str_minvar_prediction_error_variance(const STRMinimumVariance* mv,
                                             const STRARMAXModel* model);

/* Stability analysis for MV */
bool   str_minvar_is_stable(const STRMinimumVariance* mv, const STRARMAXModel* model);
bool   str_minvar_requires_minimum_phase(const STRARMAXModel* model);
double str_minvar_stability_margin(const STRMinimumVariance* mv, const STRARMAXModel* model);

/* Implicit MV (direct adaptive MV) */
void   str_minvar_implicit_update(STRSelfTuningRegulator* str, double y, double u,
                                   double y_ref, double* u_next);
void   str_minvar_implicit_reset(STRSelfTuningRegulator* str);

/* MV with feedforward */
void   str_minvar_feedforward_u(const STRMinimumVariance* mv, const STRController* ctrl,
                                 double disturbance, double* u_out);
double str_minvar_load_disturbance_rejection(const STRMinimumVariance* mv,
                                              const STRARMAXModel* model);

#endif /* STR_MINVAR_H */
