#ifndef MIMO_STR_H
#define MIMO_STR_H

#include "mimo_core.h"

/*
 * MIMO Self-Tuning Regulator (STR)
 *
 * Based on:
 *   Astrom & Wittenmark (1995). Adaptive Control, 2nd ed. Ch. 3-4, 13.
 *   Goodwin & Sin (1984). Adaptive Filtering Prediction and Control. Ch. 7-9.
 *   Clarke, D.W. & Gawthrop, P.J. (1975). Self-tuning controller.
 *     Proc. IEE, 122(9), 929-934.
 *   Borisson, U. (1979). Self-tuning regulators for a class of multivariable systems.
 *     Automatica, 15(2), 209-215.
 *   Koivo, H.N. (1980). A multivariable self-tuning controller.
 *     Automatica, 16(4), 351-366.
 */

/* ---- STR Configuration ---- */

/** STR controller design method */
typedef enum {
    MIMO_STR_MINIMUM_VARIANCE  = 0,  /* Minimum variance (MV) control */
    MIMO_STR_GMV               = 1,  /* Generalized minimum variance (Clarke-Gawthrop) */
    MIMO_STR_POLE_PLACEMENT    = 2,  /* Pole placement design */
    MIMO_STR_LQG               = 3,  /* Linear Quadratic Gaussian (self-tuning LQG) */
    MIMO_STR_DEADBEAT          = 4,  /* Deadbeat control */
    MIMO_STR_GPC               = 5   /* Generalized Predictive Control (Clarke et al., 1987) */
} MimoSTRDesign;

/** Diophantine equation solver for MIMO STR.
 *  A(q^{-1})*E(q^{-1}) + q^{-d}*F(q^{-1}) = C(q^{-1})
 *  where A, C are known polynomials, E, F are to be solved.
 *  For MIMO: A, C are matrix polynomials, and the Diophantine equation
 *  becomes a set of coupled polynomial identities. */
typedef struct {
    double** E_coeff;   /* E polynomial coefficients [p][deg_E+1] */
    double** F_coeff;   /* F polynomial coefficients [p][deg_F+1] */
    double** G_coeff;   /* G polynomial coefficients (GMV) */
    int deg_E;          /* Degree of E */
    int deg_F;          /* Degree of F */
    int p;              /* Number of inputs */
    int m;              /* Number of outputs */
    int delay;          /* System time delay d */
} MimoDiophantine;

/** STR controller with estimation + control design separation
 *  (Certainty Equivalence Principle) */
typedef struct {
    /* Plant model (estimated) */
    double** A_poly;     /* A(q^{-1}) = I + A1*q^{-1} + ... + Ana*q^{-na} */
    double** B_poly;     /* B(q^{-1}) = B1*q^{-1} + ... + Bnb*q^{-nb} */
    double** C_poly;     /* C(q^{-1}) noise model */
    int na; int nb; int nc;
    int delay;           /* System delay d */

    /* Controller polynomials */
    double** R_poly;     /* R(q^{-1}) */
    double** S_poly;     /* S(q^{-1}) = R(q^{-1}) using certain notations */
    double** T_poly;     /* T(q^{-1}) feedforward */

    /* Design */
    MimoSTRDesign design_method;
    MimoDiophantine* dioph;

    /* Tuning */
    double* control_weighting;  /* Lambda in GMV/GPC */
    int prediction_horizon;     /* N in GPC */
    int control_horizon;        /* Nu in GPC */

    /* Pole placement targets */
    double* closed_loop_poles;  /* Desired pole locations */
    int n_poles;

    /* Internal signals */
    double* regression_vector;  /* Phi(t) */
    double* past_u;            /* Past inputs */
    double* past_y;            /* Past outputs */
    int regressor_dim;
    int history_depth;
} MimoSTRController;

/** Create STR controller */
MimoSTRController* mimo_str_create(int m, int p, int na, int nb, int nc, int delay);

/** Free STR controller */
void mimo_str_free(MimoSTRController* str);

/** Set STR design method */
void mimo_str_set_design(MimoSTRController* str, MimoSTRDesign method);

/** Set desired closed-loop poles for pole-placement design */
void mimo_str_set_poles(MimoSTRController* str, const double* poles, int n);

/** Solve the MIMO Diophantine equation for minimum variance control.
 *  For each output i:
 *    A_i(q^{-1})*E_i(q^{-1}) + q^{-d}*F_i(q^{-1}) = 1
 *  Solved by equating coefficients — yields unique E of degree d-1, F of degree na-1. */
int mimo_str_solve_diophantine(const double* A_poly, int na, int delay,
                                double* E_poly, int* deg_E,
                                double* F_poly, int* deg_F);

/** MIMO STR parameter estimation update: given new input/output data,
 *  update the A, B, C polynomial estimates using the configured estimator. */
int mimo_str_estimate_update(MimoSTRController* str,
                              const double* y, const double* u,
                              MimoEstimator est_type, double forgetting_factor);

/** Compute MIMO minimum variance control law:
 *  u(t) = -F(q^{-1})/B(q^{-1})*E(q^{-1}) * y(t)
 *  Minimizes J = E[y^2(t+d)] */
int mimo_str_mv_control(const MimoSTRController* str,
                         const double* y_current,
                         double* u_next);

/** Compute MIMO generalized minimum variance (GMV) control:
 *  u(t) = -[F*y(t) + (C-1)*u_f(t)] / (B*E + lambda*C)
 *  Minimizes J = E[(P*y(t+d) - R*w(t))^2 + lambda*u^2(t)] */
int mimo_str_gmv_control(const MimoSTRController* str,
                          const double* y_current, const double* w_ref,
                          double* u_next, double lambda);

/** Compute MIMO pole placement control law:
 *  R(q^{-1})*u(t) = T(q^{-1})*w(t) - S(q^{-1})*y(t)
 *  where A*R + B*S = Am (desired closed-loop) and T = Bm */
int mimo_str_pole_placement(const MimoSTRController* str,
                             const double* y_current, const double* w_ref,
                             double* u_next);

/** MIMO Generalized Predictive Control (GPC) step:
 *  Minimizes J = sum_{j=N1}^{N2} ||y(t+j)-w(t+j)||^2 + lambda*sum_{j=1}^{Nu} ||Delta*u(t+j-1)||^2
 *  Solved via receding horizon optimization of the Diophantine predictor. */
int mimo_str_gpc_step(const MimoSTRController* str,
                       const double* y_history, int hist_len,
                       const double* w_future, int fut_len,
                       double* u_next);

/** Compute the STR closed-loop stability margin:
 *  Checks if all roots of det(A*R + B*S) = 0 lie within the unit circle (discrete)
 *  or in the left half-plane (continuous). Returns the magnitude of the largest root. */
double mimo_str_stability_margin(const MimoSTRController* str);

/** MIMO STR decoupling design: design controller to achieve diagonal closed-loop.
 *  Uses the interactor matrix xi(q) such that lim_{q->inf} xi(q)*G(q) = K (nonsingular). */
int mimo_str_interactor_matrix(const MimoTransferMatrix* G,
                                double** xi_coeffs, int* xi_orders);

/** Print current STR controller polynomials */
void mimo_str_print(const MimoSTRController* str);

#endif /* MIMO_STR_H */
