#ifndef MRAC_ADAPTATION_LAWS_H
#define MRAC_ADAPTATION_LAWS_H

/**
 * mrac_adaptation_laws.h — Parameter Adaptation Mechanisms (L5 Algorithms)
 *
 * This header implements the core adaptation laws that adjust controller
 * parameters online to minimize the tracking error. Each adaptation law
 * corresponds to a distinct design principle drawn from optimization and
 * stability theory.
 *
 * Reference:
 *   - Astrom & Wittenmark (2013), Ch 5: MIT Rule, Lyapunov designs
 *   - Ioannou & Sun (1996), Ch 4: Gradient and LS algorithms
 *   - Slotine & Li (1991), Ch 8: Composite adaptation
 */

#include "mrac_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: MIT Rule — Gradient-based sensitivity method
 *
 * The MIT (Massachusetts Institute of Technology) rule is the original
 * adaptive control mechanism. It adjusts parameters in the direction of
 * the negative gradient of the squared error:
 *
 *   d(theta)/dt = -gamma * e * (de/d(theta))
 *
 * where gamma > 0 is the adaptation gain and de/d(theta) is the
 * sensitivity derivative.
 *
 * Limitation: No guaranteed stability — may diverge for high gains or
 * non-minimum-phase plants. This motivates Lyapunov-based designs.
 * =================================================================== */

/**
 * @brief Compute the MIT rule sensitivity derivative de/d(theta).
 *
 * For a first-order plant with control u = theta * r:
 *   y = G_p(s) * u = k_p/(s + a_p) * theta * r
 *   de/d(theta) = k_p/(s + a_p) * r
 *
 * The sensitivity filter uses the plant model (possibly approximate).
 *
 * @param sens_filter_state  Current state of the sensitivity filter
 * @param r                  Reference input
 * @param a_p                Estimated plant pole
 * @param k_p                Estimated plant gain
 * @param dt                 Time step
 * @return Updated sensitivity filter state and sensitivity value.
 * Complexity: O(1) per call.
 */
double mrac_mit_sensitivity(double* sens_filter_state, double r,
                              double a_p, double k_p, double dt);

/**
 * @brief MIT rule parameter update (scalar parameter case).
 *
 * d(theta)/dt = -gamma * e * sensitivity
 *
 * @param theta         Parameter to update (in/out)
 * @param gamma         Adaptation gain (> 0)
 * @param e             Tracking error
 * @param sensitivity   Sensitivity derivative de/d(theta)
 * @param dt            Time step
 * Complexity: O(1).
 */
void mrac_mit_update_scalar(double* theta, double gamma,
                              double e, double sensitivity, double dt);

/**
 * @brief MIT rule parameter update (vector parameter case).
 *
 * d(theta_i)/dt = -gamma * e * phi_i
 *
 * where phi = [phi_1, ..., phi_n] is the regression vector
 * (the signals that multiply the parameters in the control law).
 *
 * @param theta    Parameter vector (size n_params, in/out)
 * @param gamma    Adaptation gain (scalar, same for all params)
 * @param e        Tracking error
 * @param phi      Regression vector (size n_params)
 * @param n_params Number of parameters
 * @param dt       Time step
 * Complexity: O(n_params).
 */
void mrac_mit_update_vector(double* theta, double gamma, double e,
                              const double* phi, size_t n_params, double dt);

/* ===================================================================
 * L5: Lyapunov-based adaptation — Stability-guaranteed design
 *
 * Based on Lyapunov's direct method: choose V(e, theta_tilde) > 0
 * and enforce V_dot <= 0 by selecting the adaptation law appropriately.
 *
 * Standard Lyapunov function for MRAC:
 *   V = e' P e + theta_tilde' Gamma^{-1} theta_tilde
 *
 * where A_m' P + P A_m = -Q with Q > 0 (P from Lyapunov equation).
 *
 * d(theta_hat)/dt = -Gamma * phi * B_m' P e   (direct MRAC)
 * or
 * d(theta_hat)/dt = -Gamma * phi * e_o        (output error, SPR case)
 * =================================================================== */

/**
 * @brief Solve the Lyapunov equation A' P + P A = -Q.
 *
 * Uses Bartels–Stewart algorithm for dense matrices.
 * For Q = I (identity), this finds the P matrix that satisfies the
 * continuous-time Lyapunov equation.
 *
 * @param A  System matrix (n x n, row-major)
 * @param P  Output P matrix (n x n, row-major, caller-allocated)
 * @param n  Matrix dimension
 * @return 0 on success, -1 if A is not stable or n=0.
 * Complexity: O(n^3).
 */
int mrac_lyapunov_solve_p(const double* A, double* P, size_t n);

/**
 * @brief Lyapunov-based adaptation for state-feedback MRAC.
 *
 * Update law:
 *   d(K_hat)/dt = Gamma * x_p * (B_m' P e)'
 *   d(L_hat)/dt = -Gamma * r * (B_m' P e)'
 *
 * This guarantees V_dot = -e' Q e <= 0, hence e -> 0 as t -> infinity
 * (by Barbalat's lemma, since e is uniformly continuous and e in L2).
 *
 * @param K_hat    Feedback gain (m x n, row-major, in/out)
 * @param L_hat    Feedforward gain (m x m, row-major, in/out)
 * @param Gamma    Adaptation gain matrix (or scalar gamma)
 * @param e        State tracking error (size n)
 * @param x_p      Plant state (size n)
 * @param r        Reference input (size m)
 * @param B_m      Reference model input matrix (n x m)
 * @param P        Lyapunov matrix (n x n)
 * @param n        Number of states
 * @param m        Number of inputs
 * @param dt       Time step
 * Complexity: O(n*m + n^2 + m^3).
 */
void mrac_lyapunov_update_state(mrac_control_law_t* law,
                                 const mrac_adaptation_gains_t* gains,
                                 const double* e, const double* x_p,
                                 const double* r, const double* B_m,
                                 const double* P, double dt);

/**
 * @brief Lyapunov-based adaptation with SPR output error.
 *
 * For the case where the reference model is SPR (Strictly Positive Real),
 * the adaptation simplifies to using only the output error:
 *
 *   d(theta_hat)/dt = -Gamma * phi * e_o
 *
 * where e_o = y_p - y_m is the scalar output error.
 * This is the simplest provably-stable MRAC structure.
 *
 * @param theta_hat  Parameter vector (in/out, size n_params)
 * @param phi        Regression vector (size n_params)
 * @param e_o        Output tracking error (scalar)
 * @param gamma      Adaptation gain (scalar)
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_lyapunov_update_spr(double* theta_hat, const double* phi,
                               double e_o, double gamma, size_t n_params,
                               double dt);

/* ===================================================================
 * L5: Gradient Descent — Optimization-based adaptation
 *
 * Minimize instantaneous cost J(theta) = e^2/2:
 *   d(theta)/dt = -gamma * grad_theta(J) = -gamma * e * grad_theta(e)
 *
 * Equivalent to MIT rule when sensitivity is exact.
 * =================================================================== */

/**
 * @brief Normalized gradient descent adaptation.
 *
 * Uses a normalized regressor to prevent parameter drift when signals are large:
 *
 *   d(theta)/dt = -gamma * e * phi / (m^2)
 *   m^2 = 1 + phi' phi   (normalizing signal)
 *
 * This ensures bounded parameter trajectories even without persistency of
 * excitation (Ioannou & Sun, 1996, Section 4.4).
 *
 * @param theta      Parameter vector (in/out, size n_params)
 * @param phi        Regressor vector (size n_params)
 * @param e          Error signal
 * @param gamma      Adaptation gain
 * @param n_params   Number of parameters
 * @param dt         Time step
 * Complexity: O(n_params).
 */
void mrac_gradient_update_normalized(double* theta, const double* phi,
                                      double e, double gamma,
                                      size_t n_params, double dt);

/**
 * @brief Recursive Least Squares (RLS) parameter adaptation.
 *
 * RLS minimizes the cumulative squared prediction error:
 *   J(t) = integral_0^t exp(-lambda*(t-tau)) * e^2(tau) d_tau
 *
 * Algorithm:
 *   d(theta)/dt = P * phi * e
 *   d(P)/dt = lambda * P - P * phi * phi' * P  (for constant lambda)
 *
 * RLS provides faster convergence than gradient descent at the cost of
 * O(n_params^2) complexity per step.
 *
 * @param theta    Parameter vector (in/out)
 * @param P        Covariance matrix (n_params x n_params, in/out)
 * @param phi      Regressor vector
 * @param e        Error
 * @param lambda   Forgetting factor (0 < lambda <= 1)
 * @param n_params Number of parameters
 * @param dt       Time step
 * Complexity: O(n_params^2) due to matrix-vector products.
 */
void mrac_rls_update(double* theta, double* P, const double* phi,
                      double e, double lambda, size_t n_params, double dt);

/* ===================================================================
 * L5: Composite Adaptation — Combined tracking + prediction error
 *
 * Composite adaptation uses both tracking error e and prediction error
 * epsilon to update parameters, yielding faster convergence:
 *
 *   d(theta)/dt = -Gamma * (phi * e + alpha * phi_pred * epsilon)
 *
 * where epsilon = theta_hat' phi_pred - y_pred (prediction error).
 * =================================================================== */

/**
 * @brief Composite adaptation update with tracking + prediction errors.
 *
 * Combines direct tracking error and indirect prediction error for
 * faster parameter convergence (Slotine & Li, 1991, Sec 8.7).
 *
 * @param theta       Parameter vector (in/out)
 * @param phi         Regression vector for tracking error
 * @param e           Tracking error
 * @param phi_pred    Regression vector for prediction error
 * @param epsilon     Prediction error
 * @param gamma       Adaptation gain
 * @param alpha       Weight on prediction error (0 = pure direct, 1 = equal)
 * @param n_params    Number of parameters
 * @param dt          Time step
 * Complexity: O(n_params).
 */
void mrac_composite_update(double* theta, const double* phi, double e,
                            const double* phi_pred, double epsilon,
                            double gamma, double alpha,
                            size_t n_params, double dt);

#ifdef __cplusplus
}
#endif

#endif /* MRAC_ADAPTATION_LAWS_H */