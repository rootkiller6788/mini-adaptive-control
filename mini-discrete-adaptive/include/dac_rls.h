#ifndef DAC_RLS_H
#define DAC_RLS_H

#include "dac_core.h"

/* ============================================================================
 * Recursive Least Squares and Parameter Estimation Algorithms
 *
 * Theory Foundation:
 *   Recursive Least Squares (RLS):
 *     θ̂(k) = θ̂(k-1) + K(k) [y(k) - φ^T(k) θ̂(k-1)]
 *     K(k) = P(k-1) φ(k) / [λ + φ^T(k) P(k-1) φ(k)]
 *     P(k) = [I - K(k) φ^T(k)] P(k-1) / λ
 *
 *   Exponential Forgetting:
 *     Older data weighted by λ^{k-i}, λ ∈ (0,1].
 *     Effective memory length: N_eff ≈ 1/(1-λ).
 *     λ = 1: no forgetting, λ = 0.95: ~20 samples memory.
 *
 *   U-D Factorization (Bierman, 1977):
 *     P = U D U^T — numerically stable RLS for ill-conditioned problems.
 *
 *   Extended Least Squares (ELS):
 *     Handles ARMAX models (colored noise C(q^{-1})e(k)):
 *     φ(k) = [-y(k-1),...,-y(k-n), u(k-d),..., u(k-d-m), ε(k-1),..., ε(k-p)]^T
 *     where ε(k) is the prediction error.
 *
 *   Recursive Instrumental Variables (RIV):
 *     Uses instruments z(k) uncorrelated with noise but correlated with regressors.
 *     θ̂(k) = θ̂(k-1) + P(k) z(k) [y(k) - φ^T(k) θ̂(k-1)]
 *     P(k) = [P^{-1}(k-1) + z(k) φ^T(k)]^{-1}
 *
 * Key References:
 *   Ljung, L. (1999). System Identification: Theory for the User (2nd ed.). Prentice-Hall.
 *   Åström & Wittenmark (1995). Adaptive Control. Addison-Wesley.
 *   Bierman, G.J. (1977). Factorization Methods for Discrete Sequential Estimation. Academic Press.
 *   Fortescue, T.R., Kershenbaum, L.S. & Ydstie, B.E. (1981). Implementation of
 *     self-tuning regulators with variable forgetting factors. Automatica, 17(6), 831-835.
 * ============================================================================ */

/* ============================================================================
 * RLS Core Functions
 * ============================================================================ */

/** Initialize RLS parameter estimate.
 *  theta_0: initial parameter guess (NULL = zeros).
 *  P0_diag: initial covariance diagonal value (large = low confidence).
 *  lambda: forgetting factor ∈ (0, 1].
 *  Complexity: O(n²). */
DACParameterEstimate* dac_rls_init(int n_params, const double* theta_0,
                                    double P0_diag, double lambda);

/** Free RLS estimate. Complexity: O(1). */
void dac_rls_free(DACParameterEstimate* est);

/** Single RLS update step.
 *  φ: regression vector of length n_params.
 *  y: measured output.
 *  Returns prediction error ε(k) = y(k) - φ^T θ̂(k-1).
 *  Complexity: O(n²).
 *
 *  Mathematical basis (Åström & Wittenmark, §3.3):
 *    K = P φ / (λ + φ^T P φ)
 *    θ̂ ← θ̂ + K ε
 *    P ← (I - K φ^T) P / λ
 */
double dac_rls_update(DACParameterEstimate* est, const double* phi, double y);

/** RLS update with covariance regularization (prevents covariance blow-up).
 *  Adds small diagonal term to P during each update.
 *  Complexity: O(n²). */
double dac_rls_update_regularized(DACParameterEstimate* est,
                                   const double* phi, double y, double reg);

/** U-D factorized RLS update (Bierman, 1977).
 *  Numerically superior for ill-conditioned regressors.
 *  Complexity: O(n²) but with better numerical properties.
 *
 *  Instead of P = U D U^T, update U and D directly:
 *    f = U^T φ, g = D f, β_0 = λ
 *    For j = 1..n: β_j = β_{j-1} + f_j g_j
 *                  D_j ← D_j β_{j-1} / (β_j λ)
 *                  ... (see Bierman, 1977 for full algorithm)
 */
double dac_rls_update_ud(DACParameterEstimate* est, const double* phi, double y);

/** Compute prediction ŷ(k) = φ^T θ̂(k-1).
 *  Complexity: O(n). */
double dac_rls_predict(const DACParameterEstimate* est, const double* phi);

/** Compute covariance trace (measure of total uncertainty).
 *  Complexity: O(n). */
double dac_rls_covariance_trace(const DACParameterEstimate* est);

/** Compute condition number of P (ratio λ_max / λ_min).
 *  Uses power iteration and inverse power iteration.
 *  Small condition number = well-conditioned; large = near-singular.
 *  Complexity: O(n²) per iteration. */
double dac_rls_condition_number(DACParameterEstimate* est);

/** Get parameter estimate vector (copies to caller-provided buffer).
 *  Complexity: O(n). */
void dac_rls_get_theta(const DACParameterEstimate* est, double* theta_out);

/** Variable forgetting factor (Fortescue et al., 1981):
 *  λ(k) = max{λ_min, 1 - [1 - φ^T K] ε² / Σ_0}
 *  Automatically reduces forgetting when excitation is low.
 *  Complexity: O(n). */
double dac_rls_variable_forgetting(DACParameterEstimate* est,
                                    const double* phi, double error,
                                    double lambda_min, double sigma0);

/** Directional forgetting (Kulhavý, 1987):
 *  Only forgets in directions with new information.
 *  Prevents covariance wind-up in unexcited directions.
 *  Complexity: O(n²). */
void dac_rls_directional_forgetting(DACParameterEstimate* est,
                                     const double* phi, double lambda);

/* ============================================================================
 * Extended Least Squares (ELS) for ARMAX Models
 * ============================================================================ */

/** ELS initialize: includes noise model parameters.
 *  na: AR order, nb: MA order (input), nc: noise MA order, delay d.
 *  Total parameters: na + nb + nc. */
DACParameterEstimate* dac_els_init(int na, int nb, int nc, int delay,
                                    double P0_diag, double lambda);

/** ELS update step with prediction error as noise regressor.
 *  y: output, u: input, phi_arx: standard ARX regressor.
 *  Internal prediction error ε(k-1),...,ε(k-nc) used as noise regressors.
 *  Complexity: O((na+nb+nc)²). */
double dac_els_update(DACParameterEstimate* est, const double* phi_arx,
                       double y, double u);

/** Get estimated noise polynomial C(q^{-1}) coefficients.
 *  Complexity: O(nc). */
void dac_els_get_C(const DACParameterEstimate* est, double* C_out, int nc);

/* ============================================================================
 * Recursive Instrumental Variables (RIV)
 * ============================================================================ */

/** RIV initialize.
 *  Uses delayed outputs/inputs as instruments z(k). */
DACParameterEstimate* dac_riv_init(int na, int nb, int delay,
                                    double P0_diag, double lambda);

/** RIV update step: instruments = delayed model output.
 *  y: output, u: input, phi: standard regressor.
 *  z: instrument vector (typically from auxiliary model).
 *  Complexity: O(n²). */
double dac_riv_update(DACParameterEstimate* est, const double* phi,
                       const double* z, double y);

/** Generate instrument vector from auxiliary model output.
 *  aux_model_params: estimated parameters from previous step.
 *  Complexity: O(na + nb). */
void dac_riv_build_instruments(const double* aux_theta, int na, int nb,
                                const DACRingBuffer* y_buf,
                                const DACRingBuffer* u_buf,
                                int delay, double* z);

/* ============================================================================
 * Stochastic Gradient and Projection Algorithms
 * ============================================================================ */

/** Stochastic gradient (LMS-type) parameter update:
 *  θ̂(k) = θ̂(k-1) + γ φ(k) ε(k) / [c + φ^T(k) φ(k)]
 *  γ: adaptation gain, c: normalization constant.
 *  Complexity: O(n).
 *
 *  Ref: Widrow & Hoff (1960), Goodwin & Sin (1984, §3.4). */
void dac_gradient_update(double* theta, int n_params, const double* phi,
                          double e, double gamma, double c);

/** Normalized gradient with dead zone:
 *  If |ε| ≤ δ: no update (dead zone)
 *  Else: θ̂(k) = θ̂(k-1) + γ φ(k) (|ε| - δ) sign(ε) / [c + φ^T φ]
 *  Complexity: O(n).
 *
 *  Ref: Peterson & Narendra (1982). */
void dac_gradient_deadzone_update(double* theta, int n_params,
                                   const double* phi, double e,
                                   double gamma, double c, double delta);

/** Projection algorithm (Goodwin, Ramadge & Caines, 1980):
 *  θ̂(k) = θ̂(k-1) + a φ(k) ε(k) / [φ^T(k) φ(k)]
 *  where a ∈ (0, 2) ensures convergence.
 *  Complexity: O(n).
 *
 *  Special case: a = 1 gives the original projection algorithm. */
void dac_projection_update(double* theta, int n_params, const double* phi,
                            double y, double a);

/** Parameter projection onto convex set (ensures stability bounds):
 *  Proj_Θ{θ̂} = arg min_{θ∈Θ} ||θ - θ̂||
 *  where Θ = {θ : θ_min ≤ θ_i ≤ θ_max}.
 *  Complexity: O(n). */
void dac_param_projection(double* theta, int n_params,
                           const double* theta_min, const double* theta_max);

/** Covariance resetting: when trace(P) > P_max, reset to P_reset.
 *  Prevents covariance blow-up in long-duration adaptation.
 *  Complexity: O(n). */
void dac_covariance_reset(DACParameterEstimate* est, double P_reset);

/* ============================================================================
 * Kalman Filter Based Estimation
 * ============================================================================ */

/** Kalman filter parameter estimation:
 *  Treats θ as state with random walk dynamics: θ(k+1) = θ(k) + w(k).
 *  Measurement: y(k) = φ^T(k) θ(k) + v(k).
 *  Q: process noise covariance, R: measurement noise variance.
 *  Complexity: O(n²). */
DACParameterEstimate* dac_kalman_init(int n_params, const double* theta_0,
                                       double Q_diag, double R);

/** Kalman filter update step.
 *  P(k|k-1) = P(k-1) + Q (time update)
 *  K(k) = P(k|k-1) φ / [R + φ^T P(k|k-1) φ]
 *  θ̂(k) = θ̂(k-1) + K(k) [y - φ^T θ̂(k-1)]
 *  P(k) = [I - K φ^T] P(k|k-1) (measurement update)
 *  Complexity: O(n²). */
double dac_kalman_update(DACParameterEstimate* est, const double* phi,
                          double y, double Q_add, double R);

/* ============================================================================
 * Persistence of Excitation Analysis
 * ============================================================================ */

/** Compute PE condition number of regression matrix over window.
 *  R_N = (1/N) Σ φ(k) φ^T(k) — the information matrix.
 *  Returns condition number κ(R_N).
 *  κ < 10: strongly PE, κ > 100: weakly PE.
 *  Complexity: O(n²·window_len).
 *
 *  Ref: Anderson & Johnson (1982). Exponential convergence of adaptive
 *       identification and control algorithms. Automatica, 18(1), 1-13. */
double dac_pe_condition(const double* phi_history, int n_params, int window_len);

/** Check if signal is sufficiently rich of order n.
 *  A signal is PE of order n if Σ_{k=0}^{N-1} φ(k) φ^T(k) ≥ α I for some α > 0.
 *  Returns true if PE condition holds with given threshold.
 *  Complexity: O(n²·window_len). */
bool dac_pe_check_order(const double* phi_history, int n_params,
                         int window_len, double alpha_min);

/** Generate PE test signal: sum of > n/2 sinusoids.
 *  Required for parameter convergence in adaptive systems.
 *  u(k) = Σ a_i sin(ω_i k T_s).
 *  Complexity: O(n_sinusoids). */
double dac_pe_signal(double k, double Ts, const double* amplitudes,
                      const double* frequencies, int n_sinusoids);

/** Compute input signal richness (number of distinct spectral lines).
 *  Via FFT-based spectral analysis.
 *  Complexity: O(N log N). */
int dac_signal_richness(const double* u, int N);

#endif /* DAC_RLS_H */
