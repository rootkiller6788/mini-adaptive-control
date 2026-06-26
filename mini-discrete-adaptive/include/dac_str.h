#ifndef DAC_STR_H
#define DAC_STR_H

#include "dac_core.h"

/* ============================================================================
 * Self-Tuning Regulator (STR) — Discrete-Time Pole Placement,
 * Minimum Variance, and Generalized Predictive Control
 *
 * Theory Foundation:
 *   STR Cycle (Åström & Wittenmark, 1973):
 *     1. Estimate plant parameters (RLS)
 *     2. Design controller (pole placement / min variance / GPC)
 *     3. Apply control signal
 *     Repeat each sampling interval.
 *
 *   Certainty Equivalence: Controller designed as if estimates = true values.
 *
 *   Pole Placement Design:
 *     Plant:  A(q^{-1}) y(k) = q^{-d} B(q^{-1}) u(k)
 *     Controller: R(q^{-1}) u(k) = T(q^{-1}) r(k) - S(q^{-1}) y(k)
 *     Closed-loop: y(k) = [q^{-d} B T / (A R + q^{-d} B S)] r(k)
 *     Design: A R + q^{-d} B S = A_m A_o (Diophantine equation)
 *     where A_m: desired poles, A_o: observer poles.
 *
 *   Minimum Variance Control (Åström, 1970):
 *     Minimize J = E[y²(k+d)] given information up to time k.
 *     Optimal predictor:  ŷ(k+d|k) = [G / C] y(k) + [B F / C] u(k)
 *     where F, G from Diophantine: C = A F + q^{-d} G.
 *     Control: u(k) = -[G / (B F)] y(k).
 *
 *   Generalized Predictive Control (Clarke, Mohtadi & Tuffs, 1987):
 *     Minimize J = Σ [ŷ(k+j|k) - w(k+j)]² + λ Σ [Δu(k+j-1)]²
 *     Uses CARIMA model: A Δy(k) = B Δu(k-1) + C e(k), Δ = 1 - q^{-1}.
 *
 * Key References:
 *   Åström, K.J. & Wittenmark, B. (1973). On self-tuning regulators. Automatica, 9(2), 185-199.
 *   Åström, K.J. & Wittenmark, B. (1995). Adaptive Control (2nd ed.). Addison-Wesley.
 *   Clarke, D.W., Mohtadi, C. & Tuffs, P.S. (1987). Generalized predictive control.
 *     Automatica, 23(2), 137-160.
 *   Wellstead, P.E., Prager, D. & Zanker, P. (1979). Pole assignment self-tuning regulator.
 *     Proc. IEE, 126(8), 781-787.
 * ============================================================================ */

/* ============================================================================
 * Diophantine Equation Solver
 * ============================================================================ */

/** Solve the Diophantine equation for pole placement:
 *  A(q^{-1}) R(q^{-1}) + q^{-d} B(q^{-1}) S(q^{-1}) = A_c(q^{-1})
 *  where:
 *    A, B: plant polynomials (estimated)
 *    A_c: desired closed-loop characteristic polynomial (= A_m A_o)
 *    R, S: controller polynomials (output)
 *
 *  Solves linear system equivalent: M x = b.
 *  where M is the Sylvester matrix of size (n_a + n_b + d) × (n_r + n_s).
 *
 *  Returns true if solution exists (A, B coprime ensures solvability).
 *  Complexity: O((na + nb)³).
 *
 *  Ref: Kučera, V. (1979). Discrete Linear Control: The Polynomial Equation
 *       Approach. Wiley. */
DACDiophantineResult dac_diophantine_solve(const double* A, int na,
                                            const double* B, int nb,
                                            int delay,
                                            const double* Ac, int na_c);

/** Solve Diophantine for minimum variance (predictor form):
 *  C(q^{-1}) = A(q^{-1}) F(q^{-1}) + q^{-d} G(q^{-1})
 *  F has degree d-1, G has degree na-1.
 *  Used for optimal d-step-ahead prediction in MVC.
 *  Complexity: O(d · na). */
DACDiophantineResult dac_diophantine_mvc(const double* A, int na,
                                          const double* C, int nc,
                                          int delay);

/** Solve Diophantine for feedforward T polynomial:
 *  T(q^{-1}) = A_o(q^{-1}) B_m(1) / B(1)  (for unity DC gain).
 *  Complexity: O(n). */
DACPolynomial dac_str_design_T(const DACDiophantineResult* design,
                                const double* Am, int na_m);

/* ============================================================================
 * Pole Placement STR
 * ============================================================================ */

/** Design pole placement controller from estimated plant.
 *  Given Â, B̂, desired A_m (with A_o observer polynomial).
 *  Returns controller polynomials R, S, T.
 *  Complexity: O(n³).
 *
 *  Design procedure (Wellstead et al., 1979):
 *    1. Choose A_m (desired closed-loop poles) — typically
 *       continuous-time: s² + 2ζω_n s + ω_n² → discrete via Tustin.
 *    2. Choose A_o (observer poles) — faster than A_m, e.g., a_o = 0.5.
 *    3. Solve A R + q^{-d} B S = A_m A_o for R, S.
 *    4. Compute T = A_o(1) B_m(1) / B(1) for unity DC gain. */
DACDiophantineResult dac_str_pole_placement(const double* A_est,
                                             int na, const double* B_est,
                                             int nb, int delay,
                                             double wn, double zeta,
                                             double ao, double Ts);

/** Apply pole placement control law:
 *  u(k) = [T(q^{-1}) r(k) - S(q^{-1}) y(k)] / R(q^{-1})
 *  Computed via: u(k) = [Σ t_i r(k-i) - Σ s_i y(k-i) - Σ_{i≥1} r_i u(k-i)] / r_0
 *  Complexity: O(controller_order). */
double dac_str_apply_control(const DACDiophantineResult* design,
                              const DACRingBuffer* y_buf,
                              const DACRingBuffer* u_buf,
                              double r);

/** Update pole placement design when parameter estimates change significantly.
 *  Only recomputes if ||Δθ|| > threshold (reduces computational load).
 *  Complexity: O(n³) only when triggered. */
bool dac_str_update_design(DACDiophantineResult* design,
                            const double* theta_new, int n_params,
                            double update_threshold);

/** Free Diophantine result memory. */
void dac_diophantine_free(DACDiophantineResult* result);

/* ============================================================================
 * Minimum Variance STR (Åström & Wittenmark, 1973)
 * ============================================================================ */

/** Design minimum variance controller.
 *  Plant: A y(k) = q^{-d} B u(k) + C e(k)  (C known or =1 for MV1).
 *  Minimize: J = E[y²(k+d)].
 *  Design equation: C = A F + q^{-d} G  (F degree d-1, G degree na-1).
 *  Control law: u(k) = -[G / (B F)] y(k).
 *
 *  Requires: B polynomial has all zeros inside unit circle (minimum phase).
 *  Returns true if design successful (B is minimum phase).
 *  Complexity: O(n³).
 *
 *  Ref: Åström, K.J. (1970). Introduction to Stochastic Control Theory.
 *       Academic Press. */
bool dac_str_minimum_variance(const double* A_est, int na,
                               const double* B_est, int nb,
                               const double* C_est, int nc,
                               int delay, DACDiophantineResult* design);

/** Apply minimum variance control:
 *  B F u(k) = -G y(k) → u(k) = -[g_0 y(k) + ... + g_{na-1} y(k-na+1)
 *                                + (b_1 f_0 + ...) u(k-1) + ...] / (b_0 f_0)
 *  Complexity: O(na + nb + d). */
double dac_str_mv_control(const DACDiophantineResult* design,
                           const DACRingBuffer* y_buf,
                           const DACRingBuffer* u_buf);

/** Moving-average minimum variance (Clarke & Gawthrop, 1975):
 *  Minimize J = E{[P(q^{-1}) y(k+d) - R(q^{-1}) r(k)]² + [Q'(q^{-1}) u(k)]²}.
 *  Generalized cost function with control weighting.
 *  Complexity: O(n³).
 *
 *  Ref: Clarke, D.W. & Gawthrop, P.J. (1975). Self-tuning controller.
 *       Proc. IEE, 122(9), 929-934. */
bool dac_str_gmv(const double* A_est, int na, const double* B_est, int nb,
                  const double* C_est, int nc, int delay,
                  const double* P_poly, int np, const double* Q_poly, int nq,
                  const double* R_poly, int nr, DACDiophantineResult* design);

/* ============================================================================
 * Generalized Predictive Control (GPC) — Clarke et al. (1987)
 * ============================================================================ */

/** Initialize GPC configuration.
 *  N1: minimum horizon (typically d), N2: maximum horizon, Nu: control horizon.
 *  lambda: control weighting.
 *  Complexity: O(N2 × Nu). */
DACGPConfig* dac_gpc_init(int na, int nb, int delay,
                           int N1, int N2, int Nu, double lambda);

/** Free GPC configuration. */
void dac_gpc_free(DACGPConfig* cfg);

/** Build GPC prediction matrices from CARIMA model.
 *  Computes free response f and step response matrix G.
 *  Recursively solves Diophantine: 1 = A Δ E_j + q^{-j} F_j  (j = 1..N2).
 *  G_j(q^{-1}) = E_j B = g_{j,0} + g_{j,1} q^{-1} + ...
 *  Complexity: O(N2² · n).
 *
 *  Ref: Clarke, Mohtadi & Tuffs (1987), §3. */
void dac_gpc_build_matrices(DACGPConfig* cfg, const double* A_est, int na,
                             const double* B_est, int nb, int delay);

/** Compute GPC optimal control sequence.
 *  Δu = (G^T G + λ I)^{-1} G^T (w - f)
 *  Only first element Δu(k) is applied (receding horizon).
 *  Returns u(k) = u(k-1) + Δu(k).
 *  Complexity: O(Nu³ + N2·Nu).
 *
 *  The Cholesky factorization is used for numerical stability:
 *    G^T G + λ I = L L^T, then solve L L^T Δu = G^T (w - f). */
double dac_gpc_compute_control(DACGPConfig* cfg,
                                const DACRingBuffer* y_buf,
                                const DACRingBuffer* u_buf,
                                const double* future_setpoint);

/** Set future reference trajectory w(k+j).
 *  w(k+j) = α^j y(k) + (1 - α^j) r  (first-order smoothing, α ∈ [0,1)).
 *  Complexity: O(N2). */
void dac_gpc_set_reference(DACGPConfig* cfg, double y, double r, double alpha);

/** Receding horizon implementation of GPC.
 *  At each step: measure y(k) → predict → optimize → apply Δu(k).
 *  Complexity: O(Nu³) per step (or O(Nu²) with warm-start). */
double dac_gpc_step(DACGPConfig* cfg, double y, double r,
                     DACRingBuffer* u_buf, DACRingBuffer* y_buf);

/* ============================================================================
 * One-Step-Ahead and d-Step-Ahead Controllers
 * ============================================================================ */

/** One-step-ahead controller (Goodwin, Ramadge & Caines, 1980):
 *  Control law: u(k) such that ŷ(k+d|k) = y*(k+d).
 *  Requires solving: y*(k+d) = φ^T(k) θ̂(k).
 *  Simple but may require excessive control effort.
 *
 *  Returns u(k) and stores predicted output in y_pred.
 *  Complexity: O(n).
 *
 *  Ref: Goodwin, Ramadge & Caines (1980). IEEE TAC, 25(3). */
double dac_str_one_step_ahead(const double* theta, const DACRegressionVector* reg,
                               double y_target, double* y_pred);

/** Weighted one-step-ahead with control penalty:
 *  Minimize [ŷ(k+d|k) - y*]² + λ u²(k).
 *  Results in damped control action.
 *  Complexity: O(n). */
double dac_str_weighted_one_step(const double* theta,
                                  const DACRegressionVector* reg,
                                  double y_target, double lambda,
                                  double* y_pred);

/* ============================================================================
 * STR Stability and Convergence Analysis
 * ============================================================================ */

/** Check closed-loop stability with current controller.
 *  Closed-loop: A_cl = A R + q^{-d} B S.
 *  Computes roots of A_cl and checks if all |z| < 1.
 *  Complexity: O(n³). */
DACStability dac_str_closed_loop_stability(const DACDiophantineResult* design,
                                            const double* A, int na,
                                            const double* B, int nb, int delay);

/** Goodwin-Ramadge-Caines convergence check:
 *  Under PE + minimum phase + bounded disturbances + σ-mod:
 *  Self-tuning regulator achieves bounded-input bounded-output stability
 *  and asymptotic tracking.
 *
 *  Returns true if conditions for proven convergence are met.
 *  Complexity: O(n).
 *
 *  Ref: Goodwin, Ramadge & Caines (1980). IEEE TAC, 25(3), 449-456. */
bool dac_str_convergence_conditions(const DACAdaptiveController* ctrl,
                                     bool is_minimum_phase,
                                     DACPersistExcitation pe);

/** Compute diagonal closed-loop polynomial roots magnitude.
 *  For stability check: returns max |root_i|.
 *  Complexity: O(n³) (eigenvalue computation). */
double dac_str_spectral_radius(const double* A_cl, int n);

/** Bursting detection (Anderson, 1985):
 *  Bursting = sudden large error after long quiescent period.
 *  Caused by parameter drift in unexcited directions.
 *  Detects if error variance suddenly exceeds threshold × running average.
 *  Complexity: O(window). */
bool dac_str_detect_bursting(const double* error_history, int N,
                              double threshold, int window);

/* ============================================================================
 * Practical STR Implementation Utilities
 * ============================================================================ */

/** Integrator anti-windup for STR: clamps control signal to [u_min, u_max].
 *  Back-calculates to update internal states.
 *  Complexity: O(1). */
double dac_str_anti_windup(double u_raw, double u_min, double u_max,
                            DACRingBuffer* u_buf);

/** Bumpless transfer: smooth transition when switching between controllers.
 *  Initializes new controller states so that u doesn't jump.
 *  Complexity: O(controller_order). */
void dac_str_bumpless_transfer(DACDiophantineResult* new_design,
                                const DACDiophantineResult* old_design,
                                DACRingBuffer* u_buf, DACRingBuffer* y_buf);

/** Compute controller sample rate based on plant bandwidth.
 *  T_s ≤ 1 / (10 × f_bw) for good discretization.
 *  Complexity: O(1). */
double dac_str_recommended_Ts(double bandwidth_hz);

/** Supervisor for STR: monitors performance and triggers re-tuning.
 *  If |e(k)| > threshold for > N samples: reset covariance, re-identify.
 *  Complexity: O(1) check. */
bool dac_str_supervisor(double error, double threshold,
                         int* violation_count, int max_violations);

#endif /* DAC_STR_H */
