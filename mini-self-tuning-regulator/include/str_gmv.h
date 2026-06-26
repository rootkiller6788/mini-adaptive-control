#ifndef STR_GMV_H
#define STR_GMV_H
#include "str_core.h"
/*
 * Generalized Minimum Variance (GMV) Self-Tuning Regulator
 * Based on: Clarke & Gawthrop (1975, 1979)
 *           Astrom & Wittenmark (2013), Ch.7
 *
 * Minimizes: J = E{ [P(z)*y(t+d) - R(z)*y_ref(t)]^2 + [Q'(z)*u(t)]^2 }
 *
 * GMV extends MV by:
 *   1. Including reference tracking (R(z))
 *   2. Weighting output with P(z) (can be notch/bandpass filter)
 *   3. Penalizing control effort with Q'(z)
 *
 * Special cases:
 *   P=1, R=1, Q'=0  =>  Minimum Variance (MV)
 *   P=1, Q'>0        =>  Weighted MV
 *   P has integrator  =>  MV with integral action
 *   P, Q' tuned       =>  Model Reference criterion
 */

/* GMV design weighting polynomials */
typedef struct {
    STRPolynomial P;           /* output weighting: P(z^{-1}) */
    STRPolynomial R_w;         /* reference weighting: R(z^{-1}) */
    STRPolynomial Q_prime;     /* control weighting: Q'(z^{-1}) */
    double lambda;             /* scalar control penalty */
    bool   integral_action;    /* include integrator in P */
    bool   model_following;    /* use explicit reference model */
    STRPolynomial ref_model_den; /* reference model denominator */
    STRPolynomial ref_model_num; /* reference model numerator */
} STRGMVWeights;

/* GMV controller data */
typedef struct {
    STRPolynomial F;           /* from diophantine equation */
    STRPolynomial G;           /* from diophantine equation */
    STRPolynomial H;           /* combined: H = B*F + Q'*C/q0 */
    double q0;                 /* leading coefficient of Q' */
    double b0;                 /* leading coefficient of B */
    bool   is_valid;
    double performance_J;
    STRGMVWeights weights;
} STRGMVController;

/* GMV design and computation */
STRGMVController str_gmv_design(const STRARMAXModel* model, const STRGMVWeights* w);
void             str_gmv_compute_u(const STRGMVController* gmv, const STRController* ctrl,
                                    double y_ref, double* u_out);
void             str_gmv_simulate(const STRARMAXModel* model, const STRGMVController* gmv,
                                   const double* y_ref, int N, double noise_std,
                                   double* y_out, double* u_out, double* J_out);
STRGMVWeights    str_gmv_default_weights(int na, int nb);

/* GMV diophantine: P*C = A*F + z^{-d}*G (with augmented polynomials) */
bool str_gmv_diophantine(const double* a_est, int na, const double* c_est, int nc,
                          int delay, const STRGMVWeights* w,
                          double* F, int* degF, double* G, int* degG);

/* GMV with explicit reference model */
void str_gmv_set_reference_model(STRGMVWeights* w, double tau, double Ts);
void str_gmv_set_mv_weights(STRGMVWeights* w);
void str_gmv_set_weighted_mv(STRGMVWeights* w, double rho);
void str_gmv_set_pid_like(STRGMVWeights* w, double Kc, double Ti, double Td, double Ts);

/* GMV closed-loop analysis */
void   str_gmv_closed_loop_poles(const STRARMAXModel* model, const STRGMVController* gmv,
                                  double* poles_real, double* poles_imag, int max_poles);
double str_gmv_gain_margin(const STRARMAXModel* model, const STRGMVController* gmv);
double str_gmv_phase_margin(const STRARMAXModel* model, const STRGMVController* gmv);
bool   str_gmv_is_stable(const STRARMAXModel* model, const STRGMVController* gmv);

/* Implicit GMV (direct adaptive) */
void str_gmv_implicit_update(STRSelfTuningRegulator* str, double y, double u,
                              double y_ref, double* u_next);
void str_gmv_implicit_reset(STRSelfTuningRegulator* str, const STRGMVWeights* w);

/* GMV tuning guidelines */
double str_gmv_tune_lambda_for_bandwidth(double desired_bw, double Ts);
void   str_gmv_tune_P_for_disturbance(STRGMVWeights* w, double disturbance_freq, double Ts);
void   str_gmv_tune_Q_for_actuator_limit(STRGMVWeights* w, double max_control, double Ts);

#endif /* STR_GMV_H */
