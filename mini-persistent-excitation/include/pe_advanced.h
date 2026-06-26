/**
 * @file pe_advanced.h
 * @brief Advanced PE Topics ¡ª Nonlinear, Time-Varying, Stochastic, Distributed PE
 *
 * Knowledge Level: L8 ¡ª Advanced Topics
 *
 * Beyond the classical LTI setting, PE concepts extend to:
 * - Nonlinear systems (local PE via linearization)
 * - Time-varying parameters (PE with forgetting)
 * - Stochastic frameworks (PE in expectation)
 * - Multi-agent distributed estimation
 * - Bayesian interpretation of PE
 *
 * Reference: Tao (2003), "Adaptive Control Design and Analysis", Ch. 4-7
 *            Ioannou & Sun (2012), "Robust Adaptive Control", Ch. 6
 */

#ifndef PE_ADVANCED_H
#define PE_ADVANCED_H

#include "pe_core.h"

/**
 * @brief Local PE condition for nonlinear systems.
 *
 * For a nonlinear system x_dot = f(x,u,theta), the regressor is
 * phi(x,u) = df/dtheta evaluated along trajectories.
 * Local PE: phi(x(t),u(t)) satisfies the PE condition near the operating point.
 *
 * Uses linearization around a nominal trajectory x0(t), u0(t).
 */
typedef struct {
    double *state;          /**< Current state of nonlinear system             */
    double *input;          /**< Current input                                 */
    double *jacobian;       /**< df/dtheta (dim_state x dim_param, row-major)  */
    int     state_dim;      /**< State dimension                               */
    int     param_dim;      /**< Parameter dimension                           */
    double  operating_point_tol; /**< Tolerance for local validity             */
} pe_nonlinear_context_t;

/**
 * @brief PE with time-varying parameters (Lyapunov-based analysis).
 *
 * When parameters vary slowly (theta_dot exists), we need a modified
 * PE condition. The key insight: if the parameter variation rate is
 * bounded by the PE level, exponential tracking is preserved.
 *
 * Modified condition: d/dt R(t) >= alpha*I - 2*M*|theta_dot_max|*R(t)
 * where M is a Lipschitz constant bound.
 */
typedef struct {
    double *theta;          /**< Time-varying parameter trajectory             */
    double *theta_dot;      /**< Parameter derivative (variation rate)         */
    int     dim;            /**< Parameter dimension                           */
    double  variation_bound; /**< Supremum of ||theta_dot||                   */
    double  lipschitz_bound; /**< Lipschitz constant of regressor w.r.t params */
} pe_time_varying_params_t;

/**
 * @brief Stochastic PE condition ¡ª PE in expectation.
 *
 * A stochastic signal phi(t) is PE in expectation if:
 *   E[ integral_t^{t+T} phi(tau) phi(tau)^T dtau ] >= alpha*I
 *
 * This is weaker than almost-sure PE but sufficient for convergence
 * in probability of stochastic gradient algorithms.
 */
typedef struct {
    double *expected_R;     /**< Expected information matrix                   */
    int     dim;            /**< Regressor dimension                           */
    double  confidence;     /**< Confidence level for hypothesis test          */
    int     num_trials;     /**< Monte Carlo trials for estimation             */
} pe_stochastic_pe_t;

/**
 * @brief Distributed PE ¡ª excitation in multi-agent networks.
 *
 * In cooperative estimation, each agent i has local regressor phi_i.
 * The joint PE condition requires the union of excitation across agents
 * to span the parameter space. Individual agents need not be PE.
 *
 * Condition: sum_{i=1}^N integral_t^{t+T} phi_i(tau) phi_i(tau)^T dtau >= alpha*I
 */
typedef struct {
    double **local_regressors; /**< Regressors from each agent                */
    int      num_agents;       /**< Number of agents in network               */
    int      regressor_dim;    /**< Dimension of each regressor               */
    double  *connectivity;     /**< Adjacency or weight matrix (NxN)          */
} pe_distributed_context_t;

/* ©¤©¤©¤ Nonlinear PE ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int pe_nonlinear_local_check(const pe_nonlinear_context_t *ctx,
                              const double *trajectory_states,
                              const double *trajectory_inputs,
                              int trajectory_length,
                              pe_verification_result_t *result);

double pe_nonlinear_excitation_index(const pe_nonlinear_context_t *ctx,
                                      const double *states, int num_pts);

/* ©¤©¤©¤ Time-Varying PE ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int pe_time_varying_pe_check(const pe_time_varying_params_t *params,
                              const pe_regressor_t *regressors,
                              int num_regressors,
                              pe_verification_result_t *result);

double pe_time_varying_tracking_bound(const pe_time_varying_params_t *params,
                                       double pe_level, double gamma_min);

/* ©¤©¤©¤ Stochastic PE ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int pe_stochastic_pe_test(const pe_stochastic_pe_t *spec,
                           const pe_regressor_t *samples,
                           int num_samples,
                           pe_verification_result_t *result);

double pe_stochastic_convergence_probability(const pe_stochastic_pe_t *spec,
                                              double alpha_true, int num_samples);

/* ©¤©¤©¤ Distributed PE ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int pe_distributed_joint_check(const pe_distributed_context_t *ctx,
                                const pe_regressor_t **local_regressors,
                                const int *regressor_counts,
                                pe_verification_result_t *result);

int pe_distributed_consensus_excitation(const pe_distributed_context_t *ctx,
                                         double *excitation_per_agent);

/* ©¤©¤©¤ Bayesian PE ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

double pe_bayesian_prior_information(const pe_information_matrix_t *info,
                                      const double *prior_covariance, int dim);

int pe_bayesian_pe_equivalent(const pe_information_matrix_t *likelihood_info,
                               const double *prior, int dim,
                               double *effective_pe_level);

#endif /* PE_ADVANCED_H */
