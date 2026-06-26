#ifndef MIMO_MRAC_H
#define MIMO_MRAC_H

#include "mimo_core.h"

/*
 * MIMO Model Reference Adaptive Control (MRAC)
 *
 * Design methodology based on:
 *   - Narendra & Annaswamy (1989). Stable Adaptive Systems. Ch. 5-6.
 *   - Ioannou & Sun (1996). Robust Adaptive Control. Ch. 6.
 *   - Tao (2003). Adaptive Control Design and Analysis. Ch. 4-5.
 *   - Morse (1980). Global stability of parameter-adaptive control systems.
 *     IEEE Trans. Automatic Control, 25(3), 433-439.
 */

/* ---- Persistence of Excitation (PE) Condition ---- */

/** PE condition: there exist alpha0, alpha1, T0 > 0 such that for all t >= 0:
 *    alpha0 * I <= integral_{t}^{t+T0} phi(tau)*phi^T(tau) dtau <= alpha1 * I
 */
typedef struct {
    double alpha0;       /* Lower PE bound */
    double alpha1;       /* Upper PE bound */
    double T0;           /* PE window length */
    bool is_pe;          /* True if PE condition satisfied */
    double* gram_matrix; /* PE Gramian matrix */
    int dim;             /* Dimension of regressor */
} MimoPE;

/** Initialize PE monitor for given regressor dimension */
MimoPE* mimo_pe_create(int dim);

/** Free PE monitor */
void mimo_pe_free(MimoPE* pe);

/** Update PE monitor with current regressor vector phi */
void mimo_pe_update(MimoPE* pe, const double* phi, int dim, double dt);

/** Check if PE condition is currently satisfied */
bool mimo_pe_check(const MimoPE* pe, double window_T0);

/** Compute condition number of PE Gramian (indicator of excitation quality) */
double mimo_pe_condition(const MimoPE* pe);

/* ---- SPR Condition and KYP Lemma ---- */

/** Check if triple {A, B, C} defines a Strictly Positive Real (SPR) transfer function.
 *  Conditions (KYP Lemma for continuous-time):
 *    1. PA + A^T P = -Q - L*L^T  for P = P^T > 0
 *    2. PB = C^T - L*W
 *    3. W^T*W = D + D^T
 *  A system is SPR iff there exist P > 0, L, W, epsilon > 0 satisfying these. */
bool mimo_spr_check_ct(const double* A, int n, const double* B, const double* C, int m,
                       double epsilon);

/** Discrete-time SPR check (KYL lemma):
 *  A^T*P*A - P = -Q - L*L^T, B^T*P*A + W^T*L^T = C, B^T*P*B + W^T*W = D + D^T */
bool mimo_spr_check_dt(const double* A, int n, const double* B, const double* C, int m,
                       double epsilon);

/** Augment plant with feedforward to satisfy SPR condition (Monopoli, 1974).
 *  The augmented error model converts a non-SPR plant into an SPR-augmented system. */
int mimo_spr_augment(const double* A, int n, const double* B, const double* C,
                     int m, double* A_aug, double* B_aug, double* C_aug);

/* ---- MIMO MRAC with State Feedback ---- */

/** MIMO MRAC control law structure:
 *  u = Kx(t)*x + Kr(t)*r
 *  where Kx, Kr are adapted online to match the reference model dynamics.
 *
 *  Assumes: (A,B) controllable, reference model Am = Hurwitz.
 *  Matching condition: There exist Kx*, Kr* such that A + B*Kx* = Am, B*Kr* = Bm.
 */

/** Compute adaptive gain updates for state-feedback MRAC.
 *  Adaptive laws (gradient):
 *    dKx/dt = -Gamma_x * Bm^T * P * e * x^T
 *    dKr/dt = -Gamma_r * Bm^T * P * e * r^T
 *  where P solves Lyapunov equation Am^T*P + P*Am = -Q, Q = Q^T > 0. */
int mimo_mrac_state_feedback_update(MimoAdaptiveControl* ac,
                                     const double* P_lyap, int p_dim,
                                     double adapt_gain_x, double adapt_gain_r);

/** MIMO MRAC with output feedback using augmented error model.
 *  Implements the Monopoli/Narendra augmented error approach where an auxiliary
 *  signal generator creates a filtered version of the input/output signals.
 *  The augmented error: e_a = e - (theta^T*zeta - theta^T*L^{-1}*zeta)
 *  satisfies an SPR transfer function from parameter error to augmented error. */
int mimo_mrac_output_feedback_init(MimoAdaptiveControl* ac,
                                    const double* observer_gains, int obs_order);

/** Output feedback MRAC update step */
int mimo_mrac_output_feedback_update(MimoAdaptiveControl* ac,
                                      const double* ref, double dt);

/** Compute augmented error for output feedback MRAC.
 *  e_aug = e + (W(s)*[theta^T*omega] - theta^T*[W(s)*omega])
 *  where W(s) is chosen to make the error model SPR. */
double mimo_mrac_augmented_error(MimoAdaptiveControl* ac);

/** Design the auxiliary signal filters for MIMO output feedback MRAC.
 *  F(s) = (sI - Lambda)^{-1}, G(s) = (sI - Lambda)^{-1}, where Lambda is Hurwitz.
 *  The filters generate omega1 = F(s)*u, omega2 = G(s)*y. */
int mimo_mrac_design_filters(int n, const double* Lambda,
                              double* F, double* G);

/** Compute the MIMO matching condition: verify existence of Kx*, Kr*.
 *  Solves: A + B*Kx* = Am, B*Kr* = Bm using pseudoinverse. */
int mimo_mrac_matching_check(const MimoStateSpace* plant,
                              const MimoStateSpace* ref_model,
                              double* Kx_star, double* Kr_star);

/** Compute the Lyapunov matrix P for MRAC using Am^T*P + P*Am = -Q.
 *  Default Q = I. Returns P in row-major order. */
int mimo_mrac_lyapunov_matrix(const MimoStateSpace* ref_model,
                               double* P, int p_dim);

/** Robust MRAC with sigma-modification:
 *  dtheta/dt = -Gamma*phi*e - sigma*Gamma*theta
 *  Prevents parameter drift in presence of bounded disturbances. */
int mimo_mrac_robust_sigma(MimoAdaptiveControl* ac, double sigma);

/** Robust MRAC with e-modification:
 *  dtheta/dt = -Gamma*phi*e - nu*|e|*Gamma*theta
 *  The modification vanishes as e -> 0, preserving ideal behavior. */
int mimo_mrac_robust_e_mod(MimoAdaptiveControl* ac, double nu);

/** Robust MRAC with dead-zone:
 *  dtheta/dt = 0 if |e| <= d0, else dtheta/dt = -Gamma*phi*e
 *  Avoids adaptation to noise. d0 must be larger than disturbance bound. */
int mimo_mrac_robust_deadzone(MimoAdaptiveControl* ac, double d0);

/** Robust MRAC with parameter projection:
 *  Project theta onto convex set: theta_min <= theta_i <= theta_max.
 *  Ensures parameters stay within known bounds. (Kreisselmeier, 1985) */
int mimo_mrac_robust_projection(MimoAdaptiveControl* ac);

#endif /* MIMO_MRAC_H */
