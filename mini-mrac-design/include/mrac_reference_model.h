#ifndef MRAC_REFERENCE_MODEL_H
#define MRAC_REFERENCE_MODEL_H

/**
 * mrac_reference_model.h — Reference Model Construction and Analysis
 *
 * The reference model is the cornerstone of MRAC: it specifies the desired
 * closed-loop behavior that the adaptive controller must enforce on the plant.
 *
 * Mathematical foundations:
 *   [L1] Reference model definition: stable LTI system with bounded input r(t)
 *   [L2] Model-following problem: make y_p(t) asymptotically approach y_m(t)
 *   [L3] State-space representation with observable canonical form
 *   [L4] Hurwitz stability guaranteed by Lyapunov equation
 */

#include "mrac_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Reference Model Definitions — Construction Functions
 * =================================================================== */

/**
 * @brief Allocate a reference model with specified dimensions.
 *
 * Memory layout: A_m[n*n], B_m[n*m], C_m[p*n], x_m[n], x_m_dot[n].
 * All matrices initialized to zero; caller is responsible for setting values.
 *
 * @param n  Number of states (order of the reference model)
 * @param m  Number of inputs (reference input dimension)
 * @param p  Number of outputs
 * @return Allocated mrac_ref_model_t*, or NULL on allocation failure.
 */
mrac_ref_model_t* mrac_ref_alloc(size_t n, size_t m, size_t p);

/**
 * @brief Free all memory associated with a reference model.
 * @param model  Pointer to model (may be NULL, in which case function returns safely).
 */
void mrac_ref_free(mrac_ref_model_t* model);

/**
 * @brief Create a first-order reference model with natural frequency specification.
 *
 * Continuous transfer function: G_m(s) = omega_n / (s + omega_n)
 * State-space: dx_m/dt = -omega_n * x_m + omega_n * r
 *              y_m = x_m
 *
 * The pole at s = -omega_n ensures asymptotic stability when omega_n > 0.
 * DC gain is unity (y_m = r in steady-state for constant r).
 *
 * @param model     Pre-allocated (n=1,m=1,p=1) reference model
 * @param omega_n   Cutoff frequency (rad/s), must be > 0
 *
 * Theorem (Lyapunov): For first-order system dx/dt = -a x with a > 0,
 *   V(x) = x^2/2 => dV/dt = -a x^2 < 0 for all x != 0.
 *   Hence x=0 is globally exponentially stable.
 */
void mrac_ref_create_first_order(mrac_ref_model_t* model, double omega_n);

/**
 * @brief Create a second-order Butterworth reference model.
 *
 * Continuous transfer function:
 *   G_m(s) = omega_n^2 / (s^2 + sqrt(2)*omega_n*s + omega_n^2)
 *
 * State-space (controllable canonical form):
 *   A_m = [  0         1    ]
 *         [ -omega_n^2 -sqrt(2)*omega_n ]
 *   B_m = [0; omega_n^2]
 *   C_m = [1, 0]
 *
 * Butterworth filter has maximally flat magnitude response in passband.
 * Damping ratio zeta = 1/sqrt(2) = 0.7071 is the optimal compromise
 * between rise time and overshoot.
 *
 * @param model     Pre-allocated (n=2,m=1,p=1) reference model
 * @param omega_n   Natural frequency (rad/s), must be > 0
 */
void mrac_ref_create_butterworth(mrac_ref_model_t* model, double omega_n);

/**
 * @brief Create a second-order reference model with user-specified damping.
 *
 * A_m = [  0         1    ]
 *       [ -omega_n^2 -2*zeta*omega_n ]
 * B_m = [0; omega_n^2]
 * C_m = [1, 0]
 *
 * @param model     Pre-allocated (n=2,m=1,p=1) reference model
 * @param omega_n   Natural frequency (rad/s)
 * @param zeta      Damping ratio (0 < zeta <= 1 for stable underdamped/overdamped)
 *
 * Poles: s = -zeta*omega_n +/- j*omega_n*sqrt(1-zeta^2)
 * For zeta > 0, both poles have negative real part => stable.
 */
void mrac_ref_create_second_order(mrac_ref_model_t* model,
                                   double omega_n, double zeta);

/**
 * @brief Create a Bessel reference model with optimal step response.
 *
 * Bessel polynomials minimize settling time with zero overshoot in the
 * group delay sense. For 2nd order:
 *   G_m(s) = 3*omega_n^2 / (s^2 + 3*omega_n*s + 3*omega_n^2)
 *
 * Advantage: minimal phase distortion; ideal for tracking problems
 * where waveform fidelity matters more than rise time.
 *
 * @param model     Pre-allocated (n=2,m=1,p=1) reference model
 * @param omega_n   Corner frequency (rad/s)
 */
void mrac_ref_create_bessel(mrac_ref_model_t* model, double omega_n);

/* ===================================================================
 * L2: Reference Model Analysis — Core Concepts
 * =================================================================== */

/**
 * @brief Compute the reference model's step response analytically.
 *
 * For a stable LTI system, the step response is:
 *   y_step(t) = C_m * integral_0^t exp(A_m*(t-tau)) * B_m d_tau
 *
 * For 1st order: y_step(t) = 1 - exp(-omega_n*t)
 * For 2nd order Butterworth:
 *   y_step(t) = 1 - exp(-omega_n*t/sqrt(2)) * [cos(omega_n*t/sqrt(2)) + sin(omega_n*t/sqrt(2))]/sqrt(2)
 *
 * @param model    Reference model
 * @param t        Time points array
 * @param n_pts    Number of time points
 * @param y_out    Output array (allocated by caller, size n_pts)
 * Complexity: O(n_pts * n^2) for general case, O(n_pts) for 1st/2nd order.
 */
void mrac_ref_step_response(const mrac_ref_model_t* model,
                             const double* t, size_t n_pts,
                             double* y_out);

/**
 * @brief Compute the frequency response (Bode magnitude) of the reference model.
 *
 * |G_m(j*omega)| = |C_m * (j*omega*I - A_m)^{-1} * B_m|
 *
 * @param model    Reference model
 * @param omega    Frequency grid (rad/s)
 * @param n_freq   Number of frequency points
 * @param mag_out  Magnitude output array (allocated by caller)
 * Complexity: O(n_freq * n^3) for inversion per frequency.
 */
void mrac_ref_bode_magnitude(const mrac_ref_model_t* model,
                              const double* omega, size_t n_freq,
                              double* mag_out);

/**
 * @brief Verify if the reference model is strictly positive real (SPR).
 *
 * A transfer function H(s) is SPR if:
 *   1. H(s) is analytic in Re[s] >= 0 (no RHP poles)
 *   2. Re[H(j*omega)] > 0 for all omega
 *   3. lim_{omega->inf} omega^2 Re[H(j*omega)] > 0 (relative degree <= 1)
 *
 * SPR property is crucial for Lyapunov-based MRAC design (KYP lemma).
 *
 * @param model   Reference model
 * @param tol     Numerical tolerance for checking positivity
 * @return 1 if SPR, 0 otherwise.
 */
int mrac_ref_is_spr(const mrac_ref_model_t* model, double tol);

/**
 * @brief Extract poles (eigenvalues of A_m) of the reference model.
 *
 * For 1st order: pole = -omega_n
 * For 2nd order: poles = -zeta*omega_n +/- j*omega_n*sqrt(1-zeta^2)
 *
 * @param model        Reference model
 * @param real_parts   Output: real parts (size n)
 * @param imag_parts   Output: imag parts (size n), may be NULL if real-only
 * Complexity: O(n^3) for QR algorithm (general case).
 */
void mrac_ref_poles(const mrac_ref_model_t* model,
                     double* real_parts, double* imag_parts);

/**
 * @brief Compute bandwidth of the reference model.
 *
 * Bandwidth omega_BW: frequency where |G_m(j*omega_BW)| = -3 dB = 1/sqrt(2).
 * For 1st order: omega_BW = omega_n
 * For 2nd order Butterworth: omega_BW = omega_n
 *
 * @param model  Reference model
 * @return Bandwidth in rad/s, or -1 if computation fails.
 */
double mrac_ref_bandwidth(const mrac_ref_model_t* model);

/* ===================================================================
 * L5: Reference Model Optimization — Algorithms
 * =================================================================== */

/**
 * @brief Optimize reference model bandwidth for given plant uncertainty.
 *
 * Trade-off: faster reference model => better tracking but higher control effort
 * and more sensitivity to unmodeled dynamics.
 *
 * Uses a simple heuristic based on the waterbed effect:
 *   omega_n_opt = min(omega_plant / margin, omega_max)
 *
 * where margin accounts for structured uncertainty.
 *
 * @param plant_n    Plant natural frequency estimate
 * @param margin     Stability margin factor (typically 3-10)
 * @param omega_max  Maximum allowed bandwidth
 * @return Optimal omega_n.
 */
double mrac_ref_optimal_bandwidth(double plant_n, double margin, double omega_max);

/**
 * @brief Design reference model to match a given ITAE optimal criterion.
 *
 * ITAE (Integral of Time-weighted Absolute Error) optimal coefficients
 * provide transfer functions that minimize integral of t*|e(t)| dt.
 *
 * For 2nd order: H_ITAE(s) = omega_n^2 / (s^2 + 1.4*omega_n*s + omega_n^2)
 *
 * @param model   Reference model (n=2)
 * @param omega_n Natural frequency
 */
void mrac_ref_create_itae(mrac_ref_model_t* model, double omega_n);

#ifdef __cplusplus
}
#endif

#endif /* MRAC_REFERENCE_MODEL_H */