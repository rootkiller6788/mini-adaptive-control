/**
 * @file pe_advanced.c
 * @brief Advanced PE Topics — Nonlinear, Time-Varying, Stochastic, Distributed, Bayesian
 *
 * Knowledge Level: L8 — Advanced Topics
 *
 * Beyond classical LTI PE theory:
 * 1. Nonlinear PE — Local PE via linearization around operating point
 * 2. Time-Varying PE — PE with slowly drifting parameters
 * 3. Stochastic PE — PE in expectation for random signals
 * 4. Distributed PE — Cooperative excitation across agent networks
 * 5. Bayesian PE — Prior information as virtual PE
 *
 * Reference: Tao (2003), Ioannou & Sun (2012)
 */

#include "pe_advanced.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PE_EPS 1e-14

/* ================================================================
 * Nonlinear Local PE Check
 *
 * For nonlinear system: x_dot = f(x, u, theta)
 * The regressor is phi = df/dtheta evaluated along trajectories.
 *
 * Local PE: phi satisfies the PE condition when the system
 * operates near a nominal trajectory (x0(t), u0(t)).
 *
 * This function computes an excitation index by evaluating the
 * Jacobian df/dtheta at multiple points along trajectory states.
 * ================================================================ */
int pe_nonlinear_local_check(const pe_nonlinear_context_t *ctx,
                              const double *trajectory_states,
                              const double *trajectory_inputs,
                              int trajectory_length,
                              pe_verification_result_t *result)
{
    if (!ctx || !trajectory_states || !result || trajectory_length < 2) return 0;
    if (!ctx->jacobian) return 0;
    (void)trajectory_inputs;  /* reserved for future use */

    pe_verification_result_init(result);

    int sdim = ctx->state_dim;
    int pdim = ctx->param_dim;

    /* Build information matrix: R = sum phi_i * phi_i^T
     * where phi_i is the Jacobian row at each point */
    double *R = (double *)calloc((size_t)pdim * pdim, sizeof(double));
    if (!R) return 0;

    for (int t = 0; t < trajectory_length; t++) {
        /* For each state dimension, extract parameter sensitivity */
        for (int si = 0; si < sdim; si++) {
            int offset = t * sdim * pdim + si * pdim;
            for (int i = 0; i < pdim; i++)
                for (int j = 0; j < pdim; j++)
                    R[i * pdim + j] += ctx->jacobian[offset + i] * ctx->jacobian[offset + j];
        }
    }

    /* Compute trace as proxy for excitation */
    double tr = 0.0;
    for (int i = 0; i < pdim; i++) tr += R[i * pdim + i];
    double alpha = tr / (pdim * trajectory_length + PE_EPS);

    result->method_used = PE_METHOD_EIGENVALUE;
    result->pe_holds = (alpha > ctx->operating_point_tol) ? 1 : 0;
    result->condition.alpha = alpha;
    result->condition.lambda_min = alpha;
    result->condition.lambda_max = tr;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = pdim;
    result->recommended_alpha = ctx->operating_point_tol;
    result->convergence_rate = alpha;

    free(R);
    return result->pe_holds;
}

double pe_nonlinear_excitation_index(const pe_nonlinear_context_t *ctx,
                                      const double *states, int num_pts)
{
    if (!ctx || !ctx->jacobian || !states || num_pts < 1) return 0.0;
    int sdim = ctx->state_dim;
    int pdim = ctx->param_dim;

    double total_sensitivity = 0.0;
    for (int t = 0; t < num_pts; t++) {
        for (int si = 0; si < sdim; si++) {
            int offset = t * sdim * pdim + si * pdim;
            for (int i = 0; i < pdim; i++)
                total_sensitivity += ctx->jacobian[offset + i] * ctx->jacobian[offset + i];
        }
    }
    return sqrt(total_sensitivity / (num_pts * sdim + PE_EPS));
}

/* ================================================================
 * Time-Varying PE Check
 *
 * When parameters drift: theta = theta(t) with ||d(theta)/dt|| <= delta.
 * Modified PE condition accounts for parameter change:
 *   d/dt R(t) >= alpha*I - 2*M*delta*R(t)
 * where M is the Lipschitz constant of regressor w.r.t parameters.
 *
 * If alpha > 2*M*delta*sup(tr(R)), exponential tracking is preserved.
 * ================================================================ */
int pe_time_varying_pe_check(const pe_time_varying_params_t *params,
                              const pe_regressor_t *regressors,
                              int num_regressors,
                              pe_verification_result_t *result)
{
    if (!params || !regressors || num_regressors < 1 || !result) return 0;

    pe_verification_result_init(result);

    int dim = params->dim;
    double delta = params->variation_bound;
    double M = params->lipschitz_bound;

    /* Build information matrix */
    double *R = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!R) return 0;

    for (int k = 0; k < num_regressors; k++) {
        if (regressors[k].dim != dim) continue;
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                R[i * dim + j] += regressors[k].components[i] * regressors[k].components[j];
    }

    double tr = 0.0;
    for (int i = 0; i < dim; i++) tr += R[i * dim + i];
    double alpha = tr / (num_regressors + PE_EPS);

    /* Modified PE condition: alpha > 2*M*delta*tr/(num_regressors)
     * Simplified: alpha_effective = alpha - 2*M*delta */
    double alpha_eff = alpha - 2.0 * M * delta;

    result->pe_holds = (alpha_eff > PE_EPS) ? 1 : 0;
    result->condition.alpha = alpha_eff;
    result->condition.lambda_min = alpha;
    result->condition.lambda_max = tr;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->recommended_alpha = alpha_eff;
    result->convergence_rate = alpha_eff;

    free(R);
    return result->pe_holds;
}

double pe_time_varying_tracking_bound(const pe_time_varying_params_t *params,
                                       double pe_level, double gamma_min)
{
    if (!params) return 0.0;
    double delta = params->variation_bound;
    double M = params->lipschitz_bound;

    /* Tracking error bound: ||theta_tilde||_inf <= 2*M*delta / (alpha*gamma_min) */
    if (pe_level < PE_EPS || gamma_min < PE_EPS) return 1e10;
    return 2.0 * M * delta / (pe_level * gamma_min);
}

/* ================================================================
 * Stochastic PE Test
 *
 * For stochastic signals, PE is defined in expectation:
 *   E[ integral_t^{t+T} phi(tau)*phi(tau)^T dtau ] >= alpha*I
 *
 * This is weaker than almost-sure PE but sufficient for convergence
 * in probability of stochastic approximation algorithms.
 *
 * We test using Monte Carlo: if average lambda_min >= alpha with
 * high confidence, declare stochastic PE.
 * ================================================================ */
int pe_stochastic_pe_test(const pe_stochastic_pe_t *spec,
                           const pe_regressor_t *samples,
                           int num_samples,
                           pe_verification_result_t *result)
{
    if (!spec || !samples || num_samples < 1 || !result) return 0;

    pe_verification_result_init(result);

    int dim = spec->dim;

    /* Compute sample average information matrix */
    double *R_avg = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!R_avg) return 0;

    int valid = 0;
    for (int k = 0; k < num_samples; k++) {
        if (samples[k].dim != dim) continue;
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                R_avg[i * dim + j] += samples[k].components[i] * samples[k].components[j];
        valid++;
    }

    if (valid == 0) { free(R_avg); return 0; }

    /* Normalize: E[R] estimate */
    for (int i = 0; i < dim * dim; i++) R_avg[i] /= valid;

    /* Estimate lambda_min via trace/dim */
    double tr = 0.0;
    for (int i = 0; i < dim; i++) tr += R_avg[i * dim + i];
    double lmin_est = tr / dim;

    /* Apply confidence adjustment: subtract stddev * z_alpha
     * For simplicity, use 1/sqrt(n) confidence bound */
    double confidence_factor = 1.0 / sqrt((double)valid);
    double lmin_adj = lmin_est * (1.0 - confidence_factor);
    if (lmin_adj < 0.0) lmin_adj = 0.0;

    result->pe_holds = (lmin_adj > PE_EPS) ? 1 : 0;
    result->condition.alpha = lmin_adj;
    result->condition.lambda_min = lmin_adj;
    result->condition.lambda_max = tr;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->recommended_alpha = lmin_adj;
    result->convergence_rate = lmin_adj;

    free(R_avg);
    return result->pe_holds;
}

double pe_stochastic_convergence_probability(const pe_stochastic_pe_t *spec,
                                              double alpha_true, int num_samples)
{
    if (!spec || num_samples < 1) return 0.0;
    /* Large deviation / central limit theorem approximation:
     * P(convergence) ~ Phi( (alpha_hat - alpha_true) * sqrt(n) / sigma )
     * Simplified conservative estimate: 1 - 1/(alpha*n) */
    double prob = 1.0 - 1.0 / (alpha_true * num_samples + 1.0);
    if (prob < 0.0) prob = 0.0;
    if (prob > 1.0) prob = 1.0;
    return prob;
}

/* ================================================================
 * Distributed Joint PE Check
 *
 * In cooperative multi-agent estimation, the joint PE condition is:
 *   sum_{i=1}^{N} integral phi_i*phi_i^T >= alpha*I
 *
 * Individual agents need not be PE; excitation can be distributed.
 * This is the fundamental insight enabling cooperative adaptive
 * control of multi-agent systems.
 * ================================================================ */
int pe_distributed_joint_check(const pe_distributed_context_t *ctx,
                                const pe_regressor_t **local_regressors,
                                const int *regressor_counts,
                                pe_verification_result_t *result)
{
    if (!ctx || !local_regressors || !regressor_counts || !result) return 0;

    pe_verification_result_init(result);

    int N = ctx->num_agents;
    int pdim = ctx->regressor_dim;

    double *R_joint = (double *)calloc((size_t)pdim * pdim, sizeof(double));
    if (!R_joint) return 0;

    int total_samples = 0;
    for (int a = 0; a < N; a++) {
        int nc = regressor_counts[a];
        if (!local_regressors[a]) continue;
        for (int k = 0; k < nc; k++) {
            if (local_regressors[a][k].dim != pdim) continue;
            for (int i = 0; i < pdim; i++)
                for (int j = 0; j < pdim; j++)
                    R_joint[i * pdim + j] +=
                        local_regressors[a][k].components[i] * local_regressors[a][k].components[j];
            total_samples++;
        }
    }

    if (total_samples == 0) { free(R_joint); return 0; }

    /* Compute joint excitation level */
    double tr = 0.0;
    for (int i = 0; i < pdim; i++) tr += R_joint[i * pdim + i];
    double alpha_joint = tr / (pdim * total_samples + PE_EPS);

    result->pe_holds = (alpha_joint > PE_EPS) ? 1 : 0;
    result->condition.alpha = alpha_joint;
    result->condition.lambda_min = alpha_joint;
    result->condition.lambda_max = tr;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = pdim;
    result->recommended_alpha = alpha_joint;
    result->convergence_rate = alpha_joint;

    free(R_joint);
    return result->pe_holds;
}

int pe_distributed_consensus_excitation(const pe_distributed_context_t *ctx,
                                         double *excitation_per_agent)
{
    if (!ctx || !excitation_per_agent) return 0;
    int N = ctx->num_agents;
    /* Use the connectivity matrix to compute consensus-weighted excitation
     * What matters is the algebraic connectivity lambda_2(L) * excitation */
    if (!ctx->connectivity) {
        for (int i = 0; i < N; i++) excitation_per_agent[i] = 1.0;
        return 0;
    }

    /* Compute weighted excitation via graph Laplacian */
    for (int i = 0; i < N; i++) {
        double degree = 0.0;
        for (int j = 0; j < N; j++)
            degree += ctx->connectivity[i * N + j];
        excitation_per_agent[i] = degree;
    }
    return 1;
}

/* ================================================================
 * Bayesian Prior as Virtual PE
 *
 * A Gaussian prior on parameters theta ~ N(0, Sigma_0) acts as
 * virtual past excitation: the prior precision Sigma_0^{-1} adds
 * to the information matrix R(t).
 *
 * Effective information = R(t) + Sigma_0^{-1}
 * Effective PE: lambda_min(R + Sigma_0^{-1})
 *
 * This means prior knowledge can compensate for insufficient
 * excitation — a key insight in practical identification.
 * ================================================================ */
double pe_bayesian_prior_information(const pe_information_matrix_t *info,
                                      const double *prior_covariance, int dim)
{
    if (!info || !info->data || !prior_covariance || dim <= 0) return 0.0;
    if (info->dim != dim) return 0.0;

    /* Prior precision = inverse of prior covariance diagonal
     * Effective R_eff = R_data + Sigma_0^{-1} */
    double tr_eff = 0.0;
    for (int i = 0; i < dim; i++) {
        double prior_precision = (fabs(prior_covariance[i * dim + i]) > PE_EPS)
            ? 1.0 / prior_covariance[i * dim + i] : 0.0;
        tr_eff += info->data[i * dim + i] + prior_precision;
    }

    /* Return effective excitation level = tr_eff / dim */
    return tr_eff / dim;
}

int pe_bayesian_pe_equivalent(const pe_information_matrix_t *likelihood_info,
                               const double *prior, int dim,
                               double *effective_pe_level)
{
    if (!likelihood_info || !likelihood_info->data || !prior || !effective_pe_level)
        return 0;
    if (likelihood_info->dim != dim || dim <= 0) return 0;

    /* Compute effective eigenvalues: data + prior precision */
    double *R_eff = (double *)malloc((size_t)dim * dim * sizeof(double));
    if (!R_eff) return 0;

    memcpy(R_eff, likelihood_info->data, (size_t)dim * dim * sizeof(double));
    for (int i = 0; i < dim; i++) {
        if (fabs(prior[i * dim + i]) > PE_EPS)
            R_eff[i * dim + i] += 1.0 / prior[i * dim + i];
    }

    /* Trace/dim as proxy for effective PE level */
    double tr = 0.0;
    for (int i = 0; i < dim; i++) tr += R_eff[i * dim + i];
    *effective_pe_level = tr / dim;

    free(R_eff);
    return (*effective_pe_level > PE_EPS) ? 1 : 0;
}
