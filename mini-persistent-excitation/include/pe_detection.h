/**
 * @file pe_detection.h
 * @brief PE Detection and Verification — Algorithms for Testing PE Condition
 *
 * Knowledge Level: L5 — Algorithms/Methods
 *
 * Detecting whether a signal satisfies the PE condition is essential
 * for online adaptive control. Various methods exist with different
 * computational costs and statistical properties.
 *
 * Reference: Slotine & Li, "Applied Nonlinear Control" (1991), Ch. 8
 *            Tao, "Adaptive Control Design and Analysis" (2003), Ch. 3
 */

#ifndef PE_DETECTION_H
#define PE_DETECTION_H

#include "pe_core.h"

/**
 * @brief Detect PE via minimum eigenvalue of information matrix.
 *
 * Computes the information matrix R over window [k-N+1, k] and checks
 * if λ_min(R) ≥ α. This is the most fundamental PE detection method.
 *
 * Algorithm: Power iteration + deflation for eigenvalue computation.
 * Complexity: O(N·p² + p³) per window, where p = dim(φ), N = window size.
 *
 * @param regressors    Array of past regression vectors
 * @param num_regressors Number of regressors in window
 * @param result        Output verification result
 * @return              1 if PE holds, 0 otherwise
 */
int pe_detect_eigenvalue_method(const pe_regressor_t *regressors,
                                 int num_regressors,
                                 pe_verification_result_t *result);

/**
 * @brief Detect PE via condition number of information matrix.
 *
 * Checks if κ(R) = λ_max/λ_min ≤ κ_threshold.
 * A bounded condition number indicates a well-excited system.
 * This method is more robust to scaling than pure eigenvalue tests.
 *
 * @param regressors      Array of regression vectors
 * @param num_regressors  Window size
 * @param kappa_threshold Maximum allowed condition number
 * @param result          Output verification result
 * @return                1 if PE holds, 0 otherwise
 */
int pe_detect_condition_number(const pe_regressor_t *regressors,
                                int num_regressors,
                                double kappa_threshold,
                                pe_verification_result_t *result);

/**
 * @brief Recursive PE detection with exponential forgetting.
 *
 * Updates the information matrix recursively:
 *   R(k) = λ·R(k-1) + φ(k)·φ(k)^T
 * where λ ∈ (0,1] is the forgetting factor.
 *
 * Then checks the minimum eigenvalue. Suitable for online implementation.
 * Complexity: O(p²) per sample.
 *
 * @param info_matrix    Information matrix (updated in-place)
 * @param regressor      New regression vector
 * @param lambda         Forgetting factor (0 < λ ≤ 1)
 * @param alpha_threshold Minimum α for PE
 * @param result         Output verification result
 * @return               1 if PE holds, 0 otherwise
 */
int pe_detect_recursive(pe_information_matrix_t *info_matrix,
                         const pe_regressor_t *regressor,
                         double lambda, double alpha_threshold,
                         pe_verification_result_t *result);

/**
 * @brief Detect PE via determinant-to-trace ratio.
 *
 * Uses det(R)/trace(R)^p as a measure of excitation.
 * This avoids explicit eigenvalue computation and is O(p²).
 *
 * Theorem: det(R)/tr(R)^p > δ > 0 implies PE (sufficient condition).
 *
 * @param regressors      Array of regression vectors
 * @param num_regressors  Window size
 * @param delta_threshold Minimum det/tr^p ratio
 * @param result          Output verification result
 * @return                1 if PE likely holds, 0 otherwise
 */
int pe_detect_determinant_ratio(const pe_regressor_t *regressors,
                                 int num_regressors,
                                 double delta_threshold,
                                 pe_verification_result_t *result);

/**
 * @brief Sliding window PE verification with incremental update.
 *
 * Maintains a sliding window of N most recent regressors.
 * On each new sample, adds φ_new·φ_new^T and subtracts φ_old·φ_old^T.
 * Then checks λ_min of the windowed information matrix.
 *
 * @param window_regressors Circular buffer of regressors
 * @param window_size       Fixed window size N
 * @param newest_idx        Index of newest sample in circular buffer
 * @param regressor_new     New regression vector
 * @param alpha_threshold   PE level threshold
 * @param result            Output verification result
 * @return                  1 if PE holds, 0 otherwise
 */
int pe_detect_sliding_window(pe_regressor_t *window_regressors,
                              int window_size, int newest_idx,
                              const pe_regressor_t *regressor_new,
                              double alpha_threshold,
                              pe_verification_result_t *result);

/**
 * @brief Frequency-domain PE detection via spectral line counting.
 *
 * Computes the DFT of each regression component and counts
 * distinct frequency peaks. PE order = (number of distinct peaks).
 *
 * This connects the time-domain PE definition to the frequency-domain
 * interpretation: a signal is PE of order n iff its spectrum has
 * support on ≥ ⌈n/2⌉ distinct frequencies.
 *
 * @param signal_data   Signal samples (one component of regressor)
 * @param num_samples   Number of samples (should be power of 2)
 * @param sample_rate   Sampling rate [Hz]
 * @param result        Output verification result
 * @return              1 if PE holds, 0 otherwise
 */
int pe_detect_spectral_lines(const double *signal_data, int num_samples,
                              double sample_rate,
                              pe_verification_result_t *result);

/**
 * @brief Detect PE by monitoring information matrix eigenvalue growth.
 *
 * PE implies λ_min(R(t)) → ∞ as t → ∞. This method tracks the
 * growth rate of λ_min and declares PE when it grows linearly.
 *
 * Specifically checks: d/dt λ_min(R(t)) ≥ γ > 0.
 *
 * @param info_matrices  Array of information matrices at different times
 * @param num_points     Number of time points
 * @param gamma_threshold Minimum growth rate
 * @param result         Output verification result
 * @return               1 if PE holds, 0 otherwise
 */
int pe_detect_information_growth(const pe_information_matrix_t *info_matrices,
                                  int num_points, double gamma_threshold,
                                  pe_verification_result_t *result);

#endif /* PE_DETECTION_H */
