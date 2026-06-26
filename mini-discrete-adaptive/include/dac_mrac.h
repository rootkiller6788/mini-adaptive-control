#ifndef DAC_MRAC_H
#define DAC_MRAC_H

#include "dac_core.h"

/* ============================================================================
 * Discrete-Time Model Reference Adaptive Control (MRAC)
 *
 * Theory Foundation:
 *   The MRAC objective: make plant output y(k) asymptotically track reference
 *   model output y_m(k) despite unknown/uncertain plant parameters.
 *
 *   Reference Model:  y_m(k) = W_m(q^{-1}) r(k)
 *   Plant:             A(q^{-1}) y(k) = q^{-d} B(q^{-1}) u(k)
 *   Control Law:       R(q^{-1}) u(k) = T(q^{-1}) r(k) - S(q^{-1}) y(k)
 *
 *   Error:             e(k) = y(k) - y_m(k) → 0 as k → ∞
 *
 * Two fundamental approaches:
 *   1. Gradient-based (MIT Rule): ∂e/∂θ, adaptation = -γ e ∂e/∂θ
 *   2. SPR-Lyapunov: ensures global stability via Lyapunov function
 *
 * Key Theorem (Narendra & Annaswamy, 1989, §5.3):
 *   For the discrete MRAC with gradient adaptation, if:
 *   (a) Plant is minimum phase, (b) Upper bound on plant order known,
 *   (c) Sign of high-frequency gain known, (d) Reference input PE of order n,
 *   then all signals are bounded and e(k) → 0.
 *
 * Discrete-Time SPR Condition:
 *   A transfer function H(z^{-1}) is Strictly Positive Real (SPR) if:
 *   (a) H(z) is analytic for |z| ≥ 1
 *   (b) Re[H(e^{jω})] > 0 for all ω ∈ [0, π]
 *   (c) H(∞) > 0 (continuous-time analogue: H(s) SPR if Re[H(jω)] > 0)
 *
 * Key References:
 *   Narendra, K.S. & Annaswamy, A.M. (1989). Stable Adaptive Systems. Prentice-Hall.
 *   Åström, K.J. & Wittenmark, B. (1995). Adaptive Control (2nd ed.). Addison-Wesley.
 *   Ioannou, P.A. & Sun, J. (1996). Robust Adaptive Control. Prentice-Hall.
 *   Landau, I.D. (1979). Adaptive Control: The Model Reference Approach. Marcel Dekker.
 *   Goodwin, G.C., Ramadge, P.J. & Caines, P.E. (1980). Discrete-time multivariable
 *     adaptive control. IEEE TAC, 25(3), 449-456.
 * ============================================================================ */

/* ============================================================================
 * Reference Model Design
 * ============================================================================ */

/** Create second-order reference model with specified natural frequency
 *  and damping ratio (dominant pole design).
 *  W_m(s) = ω_n² / (s² + 2ζω_n s + ω_n²)
 *  Discretized via Tustin bilinear transform for given T_s.
 *  Complexity: O(1).
 *
 *  Design guideline (Åström & Wittenmark, §8.2):
 *    Rise time t_r ≈ 1.8 / ω_n, Settling time t_s ≈ 4.6 / (ζ ω_n).
 *    Typical: ζ = 0.7, ω_n chosen so t_s ≈ 5 × plant settling time. */
DACReferenceModel* dac_mrac_ref_create(double wn, double zeta, double Ts,
                                        double dc_gain);

/** Create first-order reference model: y_m(k+1) = a_m y_m(k) + (1-a_m) r(k).
 *  a = exp(-T_s / τ), τ = time constant.
 *  Complexity: O(1). */
DACReferenceModel* dac_mrac_ref_create_first_order(double tau, double Ts);

/** Free reference model. Complexity: O(1). */
void dac_mrac_ref_free(DACReferenceModel* ref);

/** Update reference model state: x_m(k+1) = A_m x_m(k) + B_m r(k).
 *  Complexity: O(n_ref). */
void dac_mrac_ref_step(DACReferenceModel* ref, double r);

/** Get current reference model output y_m(k). Complexity: O(1). */
double dac_mrac_ref_output(const DACReferenceModel* ref);

/** Design reference model from settling time and overshoot specs.
 *  ζ = -ln(OS/100) / sqrt(π² + ln²(OS/100)), ω_n = 4.6 / (ζ t_s).
 *  Complexity: O(1). */
DACReferenceModel* dac_mrac_ref_from_specs(double settling_time,
                                            double overshoot_pct, double Ts);

/* ============================================================================
 * Gradient-Based MRAC (MIT Rule)
 * ============================================================================ */

/** MIT Rule adaptation: update controller parameters in direction of
 *  negative gradient of squared error.
 *
 *  For direct MRAC: u = θ^T ω (ω = regressor of reference and output).
 *  Adaptation: θ(k+1) = θ(k) - γ e(k) ∂e/∂θ
 *  where ∂e/∂θ ≈ W_m(q^{-1}) ω(k) (approximate sensitivity derivative).
 *
 *  Complexity: O(n_params²).
 *
 *  Ref: Osburn, P.V., Whitaker, H.P. & Kezer, A. (1961). New developments in
 *       the design of adaptive control systems. IAS Paper 61-39. */
double dac_mrac_mit_rule(double* theta, int n_params, const double* omega,
                          double error, double gamma, double Ts,
                          const DACTransferFunction* ref_tf);

/** Discrete MIT rule with filtered regressor:
 *  ω_f(k) = W_m(q^{-1}) ω(k),  θ^{k+1} = θ^k - γ e(k) ω_f(k).
 *  Uses internal filter states to compute sensitivity derivative.
 *  Complexity: O(n_params + n_ref).
 *
 *  Ref: Åström & Wittenmark (1995), §5.4. */
double dac_mrac_mit_filtered(double* theta, int n_params,
                              const double* omega, const double* omega_f,
                              double error, double gamma);

/** Normalized MIT rule:
 *  θ(k+1) = θ(k) - γ e(k) ω_f(k) / [α + ω_f^T ω_f].
 *  Prevents parameter drift during low excitation.
 *  Complexity: O(n_params). */
double dac_mrac_mit_normalized(double* theta, int n_params,
                                const double* omega_f, double error,
                                double gamma, double alpha);

/* ============================================================================
 * SPR-Lyapunov Based MRAC (Stable Design)
 * ============================================================================ */

/** Check if discrete-time transfer function is SPR.
 *  Conditions (Hitz & Anderson, 1969):
 *    1. H(z) analytic for |z| ≥ 1
 *    2. Re[H(e^{jω})] > 0 for ω ∈ [0, π]
 *    3. lim_{z→∞} H(z) ≥ 0
 *  Evaluates by sampling Re[H(e^{jω})] at N_pts frequencies.
 *  Complexity: O(N_pts · n). */
bool dac_mrac_is_spr(const DACTransferFunction* H, double Ts, int N_pts);

/** Design SPR-augmented error for adaptive control.
 *  When plant is not SPR, augment with L(q^{-1}) filter:
 *    ε(k) = θ^T(k) ζ(k) - θ*^T ζ(k)  (augmented error)
 *  where ζ(k) = L^{-1}(q^{-1}) ω(k) and L is chosen so that
 *  W_m L is SPR (Monopoli's augmented error scheme, 1974).
 *
 *  Complexity: O(n_params).
 *
 *  Ref: Monopoli, R.V. (1974). Model reference adaptive control with an
 *       augmented error signal. IEEE TAC, 19(5), 474-484. */
double dac_mrac_augmented_error(const double* theta, const double* omega,
                                 int n_params, const double* L_poly,
                                 int L_order);

/** Lyapunov-based parameter update:
 *  V(k) = e^T P e + (θ̂ - θ*)^T Γ^{-1} (θ̂ - θ*)
 *  With SPR condition, ΔV(k) ≤ 0 ensures stability.
 *  θ(k+1) = θ(k) - Γ φ(k) e(k)
 *
 *  Complexity: O(n_params²).
 *
 *  Ref: Narendra & Lin (1980). Stable discrete adaptive control.
 *       IEEE TAC, 25(3), 456-461. */
void dac_mrac_lyapunov_update(double* theta, int n_params,
                               const double* phi, double error,
                               const double* Gamma, double sigma_mod);

/** Discrete-time Lyapunov equation solver for MRAC stability proof.
 *  Given A_m and Q > 0, solve A_m^T P A_m - P = -Q for P.
 *  Uses Bartels-Stewart algorithm for small systems, direct solve for ≤ 4×4.
 *  Complexity: O(n³). */
void dac_lyapunov_discrete(const double* Am, int n, const double* Q, double* P);

/** Compute adaptive gain matrix Γ for Lyapunov MRAC.
 *  Γ = γ I or diagonal from prior knowledge.
 *  Complexity: O(n). */
void dac_mrac_gamma_matrix(double* Gamma, int n_params, double gamma_diag);

/* ============================================================================
 * Direct MRAC — Controller Parameterization
 * ============================================================================ */

/** Direct MRAC controller: u(k) = θ_c^T ω_c(k).
 *  ω_c = [u(k-1), ..., u(k-n), y(k), y(k-1), ..., y(k-n), r(k)]^T.
 *  Builds regression vector from I/O history.
 *  Complexity: O(n_params). */
void dac_mrac_build_regressor(const DACRingBuffer* u_buf,
                               const DACRingBuffer* y_buf,
                               double r, int na, int nb, double* omega);

/** Compute direct MRAC control signal.
 *  u(k) = θ_1 u(k-1) + ... + θ_n u(k-n) + θ_{n+1} y(k) + ...
 *         + θ_{2n+1} y(k-n) + θ_{2n+2} r(k)
 *  Complexity: O(n_params). */
double dac_mrac_direct_control(const double* theta, const double* omega,
                                int n_params);

/** Indirect MRAC: estimate plant params → solve Diophantine → apply control.
 *  Plant: A y(k) = q^{-d} B u(k)
 *  Reference: A_m y_m(k) = q^{-d} B_m r(k)
 *  Design R, S, T from: A R + q^{-d} B S = B_m A_o (Diophantine).
 *
 *  Complexity: O(n³) for Diophantine solve.
 *
 *  Ref: Åström & Wittenmark (1995), §5.3. */
DACDiophantineResult dac_mrac_indirect_design(const double* A_est,
                                               const double* B_est,
                                               int na, int nb, int delay,
                                               const double* Am, const double* Bm,
                                               int na_m, int nb_m);

/** Apply indirect MRAC control:
 *  R(q^{-1}) u(k) = T(q^{-1}) r(k) - S(q^{-1}) y(k).
 *  Complexity: O(controller_order). */
double dac_mrac_indirect_control(const DACDiophantineResult* design,
                                  const DACRingBuffer* u_buf,
                                  const DACRingBuffer* y_buf,
                                  double r);

/* ============================================================================
 * Robustness Modifications for MRAC
 * ============================================================================ */

/** σ-modification for MRAC parameter update:
 *  θ(k+1) = θ(k) - γ φ(k) e(k) - σ θ(k)
 *  The -σ θ term pulls θ toward origin, preventing drift.
 *  Complexity: O(n_params).
 *
 *  Ref: Ioannou & Kokotovic (1983). Adaptive Systems with Reduced Models.
 *       Springer-Verlag. */
void dac_mrac_sigma_mod(double* theta, int n_params, const double* phi,
                         double error, double gamma, double sigma);

/** Switching σ-modification:
 *  σ(k) = σ_0 if ||θ|| > M_0, else 0.
 *  Only activates when parameters exceed bound.
 *  Complexity: O(n_params).
 *
 *  Ref: Ioannou & Tsakalis (1986). A robust direct adaptive controller.
 *       IEEE TAC, 31(11), 1033-1043. */
void dac_mrac_switching_sigma(double* theta, int n_params,
                               const double* phi, double error,
                               double gamma, double sigma0, double M0);

/** ε-modification (Narendra & Annaswamy):
 *  θ(k+1) = θ(k) - γ φ(k) e(k) - γ |e(k)| θ(k).
 *  Complexity: O(n_params). */
void dac_mrac_epsilon_mod(double* theta, int n_params, const double* phi,
                           double error, double gamma);

/** Dead zone modification:
 *  If |e(k)| ≤ δ: θ unchanged (no adaptation in dead zone)
 *  Else: standard update.
 *  Prevents parameter drift from bounded disturbances.
 *  Complexity: O(1) check + O(n) update.
 *
 *  Ref: Peterson & Narendra (1982). Bounded error adaptive control.
 *       IEEE TAC, 27(6), 1161-1168. */
double dac_mrac_deadzone(double* theta, int n_params, const double* phi,
                          double error, double gamma, double delta);

/* ============================================================================
 * MRAC Performance Analysis
 * ============================================================================ */

/** Compute tracking error convergence rate.
 *  Fits exponential: |e(k)| ≈ A exp(-α k) + e_∞.
 *  Returns α (decay rate). Complexity: O(N). */
double dac_mrac_convergence_rate(const double* error_history, int N);

/** Compute parameter error norm ||θ̂ - θ*||.
 *  Complexity: O(n_params). */
double dac_mrac_param_error(const double* theta_hat,
                             const double* theta_true, int n_params);

/** Simulate MRAC closed-loop response.
 *  Runs plant + adaptive controller for N steps.
 *  y_out: output history (N), u_out: input history (N).
 *  Complexity: O(N × n_params). */
void dac_mrac_simulate(DACAdaptiveController* ctrl, DACStateSpace* plant,
                        const double* ref_signal, int N,
                        double* y_out, double* u_out);

#endif /* DAC_MRAC_H */
