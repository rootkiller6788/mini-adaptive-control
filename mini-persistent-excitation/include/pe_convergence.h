/**
 * @file pe_convergence.h
 * @brief PE and Parameter Convergence — Fundamental Theorems
 *
 * Knowledge Level: L4 — Fundamental Laws
 *
 * The central result in PE theory: PE of the regression vector is
 * necessary and sufficient for exponential parameter convergence in
 * gradient-based adaptive laws.
 *
 * Theorem (Necessity, Morgan & Narendra 1977):
 *   If θ(t) → θ* exponentially, then φ(t) must be PE.
 *
 * Theorem (Sufficiency, Anderson 1977):
 *   If φ(t) is PE, then for the adaptive law θ̇ = -Γ φ e,
 *   the parameter error θ̃(t) → 0 exponentially.
 *
 * Reference: Anderson et al., "Stability of Adaptive Systems:
 * Passivity and Averaging Analysis" (1986)
 */

#ifndef PE_CONVERGENCE_H
#define PE_CONVERGENCE_H

#include "pe_core.h"

/**
 * @brief State of an adaptive parameter estimator.
 *
 * Models the adaptive law: θ̇ = -Γ·φ(t)·e(t)  (continuous)
 *                          θ(k+1) = θ(k) + Γ·φ(k)·e(k)  (discrete)
 * where e(t) = φ(t)^T·θ(t) - y(t) is the prediction error.
 */
typedef struct {
    double *theta;          /**< Current parameter estimate (dim p)            */
    double *theta_true;     /**< True parameters (dim p)                       */
    double *gamma;          /**< Adaptation gain matrix Γ (p×p, row-major)    */
    int     dim;            /**< Parameter dimension p                         */
    double  error;          /**< Current prediction error e                    */
    double  param_error_norm;/**< ||θ - θ*||                                  */
    pe_time_domain_t domain;/**< Time domain                                  */
} pe_adaptive_estimator_t;

/**
 * @brief Lyapunov function for exponential convergence analysis.
 *
 * V(θ̃) = θ̃^T·Γ⁻¹·θ̃  where θ̃ = θ - θ*.
 *
 * With the adaptive law θ̇ = -Γ·φ·e and e = φ^T·θ̃:
 *   V̇ = -2e² ≤ 0  (stability)
 *   V̇ ≤ -2α·||θ̃||²  (with PE, exponential convergence)
 *
 * @param estimator  Adaptive estimator state
 * @return           Lyapunov function value V(θ̃)
 */
double pe_lyapunov_function(const pe_adaptive_estimator_t *estimator);

/**
 * @brief Compute Lyapunov derivative and verify exponential convergence.
 *
 * Analyzes V̇ and checks the exponential convergence condition:
 *   V̇ ≤ -β·V  for some β > 0, which implies V(t) ≤ V(0)·exp(-βt).
 *
 * The convergence rate β is bounded by:
 *   β ≥ 2·α·λ_min(Γ)  where α is the PE level.
 *
 * @param estimator       Adaptive estimator state
 * @param regressor       Current regression vector φ
 * @param alpha_pe        PE level α
 * @param convergence_beta Output: estimated convergence rate β
 * @return                1 if exponential convergence verified, 0 otherwise
 */
int pe_lyapunov_exponential_check(const pe_adaptive_estimator_t *estimator,
                                   const pe_regressor_t *regressor,
                                   double alpha_pe, double *convergence_beta);

/**
 * @brief Compute parameter convergence rate bound.
 *
 * Given PE constant α and adaptation gain Γ, the exponential
 * convergence rate of ||θ̃(t)|| is bounded by:
 *   ||θ̃(t)|| ≤ ||θ̃(0)|| · exp(-α·λ_min(Γ)·t)  (continuous)
 *   ||θ̃(k)|| ≤ ||θ̃(0)|| · (1 - α·λ_min(Γ))^k  (discrete)
 *
 * @param estimator      Adaptive estimator
 * @param alpha_pe       PE constant α
 * @return               Convergence rate (exponent coefficient)
 */
double pe_convergence_rate_bound(const pe_adaptive_estimator_t *estimator,
                                  double alpha_pe);

/**
 * @brief Numerical verification of the necessity theorem.
 *
 * Sets up a counterexample search: if φ is NOT PE, can parameters
 * still converge? (They can converge asymptotically but not
 * exponentially.) This function numerically demonstrates that
 * exponential convergence fails without PE.
 *
 * @param regressors     Sequence of regression vectors
 * @param num_steps      Number of time steps
 * @param estimator      Adaptive estimator (updated in-place)
 * @param convergence_log Output: log of parameter error norm over time
 * @return               Estimated convergence type: 0=sub-exponential, 1=exponential
 */
int pe_verify_necessity(const pe_regressor_t *regressors, int num_steps,
                         pe_adaptive_estimator_t *estimator,
                         double *convergence_log);

/**
 * @brief Numerical verification of the sufficiency theorem.
 *
 * Demonstrates that when φ is PE, the gradient adaptive law
 * produces exponentially fast parameter convergence.
 *
 * @param regressors     PE regression vectors
 * @param num_steps      Number of time steps
 * @param estimator      Adaptive estimator (updated in-place)
 * @param alpha_known    Known PE level for verification
 * @return               Observed convergence rate
 */
double pe_verify_sufficiency(const pe_regressor_t *regressors, int num_steps,
                              pe_adaptive_estimator_t *estimator,
                              double alpha_known);

/**
 * @brief Uniform asymptotic stability analysis for PE-based adaptation.
 *
 * Analyzes the uniform asymptotic stability of the origin θ̃ = 0
 * for the adaptive error dynamics under PE condition.
 *
 * Uses the converse Lyapunov theorem construction:
 *   W(θ̃, t) = ∫_t^∞ ||Φ(τ,t)·θ̃||² dτ
 * where Φ is the transition matrix of the homogeneous system.
 *
 * @param estimator      Adaptive estimator
 * @param regressors     Past regressors for transition matrix
 * @param num_past       Number of past regressors
 * @param stability_margin Output: robustness margin
 * @return               1 if UAS verified, 0 otherwise
 */
int pe_uniform_asymptotic_stability(const pe_adaptive_estimator_t *estimator,
                                     const pe_regressor_t *regressors,
                                     int num_past,
                                     double *stability_margin);

/**
 * @brief Compute exponential convergence rate upper and lower bounds.
 *
 * Lower bound: β_min = 2·α·λ_min(Γ) / (λ_max(Γ⁻¹))
 * Upper bound: β_max = 2·α·λ_max(Γ) / (λ_min(Γ⁻¹))
 *
 * where α is the PE level. The actual rate lies between these bounds.
 *
 * @param estimator  Adaptive estimator
 * @param alpha_pe   PE level α
 * @param beta_lower Output: lower bound
 * @param beta_upper Output: upper bound
 */
void pe_exponential_rate_bounds(const pe_adaptive_estimator_t *estimator,
                                 double alpha_pe,
                                 double *beta_lower, double *beta_upper);

/* ─── Estimator lifecycle (implemented in pe_core.c) ────────────────────── */

int  pe_adaptive_estimator_init(pe_adaptive_estimator_t *est, int dim);
void pe_adaptive_estimator_free(pe_adaptive_estimator_t *est);

#endif /* PE_CONVERGENCE_H */
