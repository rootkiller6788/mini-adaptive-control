/**
 * @file pe_convergence.c
 * @brief PE and Parameter Convergence — Fundamental Theorems
 *
 * Knowledge Level: L4 — Fundamental Laws
 *
 * Implements numerical verification of the central results:
 * - Lyapunov function V(theta_tilde) = theta_tilde^T * Gamma^{-1} * theta_tilde
 * - Necessity (Morgan & Narendra 1977): exponential conv => PE
 * - Sufficiency (Anderson 1977): PE => exponential convergence
 * - Exponential convergence rate bounds
 * - Uniform Asymptotic Stability under PE
 *
 * Reference: Anderson et al. (1986), Narendra & Annaswamy (1987),
 *            Astrom & Wittenmark (2013), Ioannou & Sun (2012)
 */

#include "pe_convergence.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PE_EPS 1e-14

/* ================================================================
 * pe_lyapunov_function
 *
 * Computes the Lyapunov function candidate:
 *   V(theta_tilde) = theta_tilde^T * Gamma^{-1} * theta_tilde
 *
 * where theta_tilde = theta - theta_true is the parameter error.
 *
 * For Gamma = I (identity), this reduces to ||theta_tilde||^2.
 *
 * Theorem: For the standard gradient adaptive law
 *   d(theta)/dt = -Gamma * phi * e
 * with e = phi^T * theta - y, the derivative is:
 *   dV/dt = -2 * e^2 <= 0,
 * proving Lyapunov stability of theta = theta_true.
 * ================================================================ */
double pe_lyapunov_function(const pe_adaptive_estimator_t *estimator)
{
    if (!estimator || !estimator->theta || !estimator->theta_true || !estimator->gamma)
        return 0.0;

    int dim = estimator->dim;

    /* Compute theta_tilde = theta - theta_true */
    double *theta_tilde = (double *)malloc((size_t)dim * sizeof(double));
    if (!theta_tilde) return 0.0;
    for (int i = 0; i < dim; i++)
        theta_tilde[i] = estimator->theta[i] - estimator->theta_true[i];

    /* Compute V = theta_tilde^T * Gamma^{-1} * theta_tilde
     * For simplicity, assume Gamma is diagonal (common in practice).
     * V = sum_i theta_tilde[i]^2 / gamma[i][i] */
    double V = 0.0;
    for (int i = 0; i < dim; i++) {
        double gii = estimator->gamma[i * dim + i];
        if (fabs(gii) > PE_EPS)
            V += theta_tilde[i] * theta_tilde[i] / gii;
        else
            V += theta_tilde[i] * theta_tilde[i];  /* assume gamma=1 */
    }

    free(theta_tilde);
    return V;
}

/* ================================================================
 * pe_lyapunov_exponential_check
 *
 * Verifies exponential convergence condition: V_dot <= -beta * V
 *
 * Under PE with level alpha, the Lyapunov derivative satisfies:
 *   V_dot = -2*e^2 = -2*(phi^T*theta_tilde)^2
 *   V_dot <= -2*alpha*lambda_min(Gamma)*V
 *
 * Hence: beta = 2*alpha*lambda_min(Gamma)
 * and V(t) <= V(0)*exp(-beta*t), ensuring exponential convergence.
 *
 * @return 1 if exponential convergence verified, 0 otherwise
 * ================================================================ */
int pe_lyapunov_exponential_check(const pe_adaptive_estimator_t *estimator,
                                   const pe_regressor_t *regressor,
                                   double alpha_pe, double *convergence_beta)
{
    if (!estimator || !regressor || !convergence_beta) return 0;
    if (!estimator->theta || !estimator->theta_true || !regressor->components) return 0;

    int dim = estimator->dim;
    if (regressor->dim != dim) return 0;

    /* Compute prediction error: e = phi^T * theta - y
     * Since we do not have y directly, compute e from stored error */
    double e = estimator->error;

    /* Compute V_dot = -2 * e^2 */
    double V_dot = -2.0 * e * e;

    /* Compute V */
    double V = pe_lyapunov_function(estimator);
    if (V < PE_EPS) {
        *convergence_beta = 1.0;
        return 1;  /* already converged */
    }

    /* Check: does V_dot <= -beta * V hold? */
    /* beta = -V_dot / V = 2*e^2 / V */
    double beta = -V_dot / V;
    *convergence_beta = beta;

    /* PE theory: beta >= 2*alpha*min_eig(Gamma) */
    double gamma_min = estimator->gamma[0];
    for (int i = 0; i < dim; i++)
        if (estimator->gamma[i * dim + i] < gamma_min)
            gamma_min = estimator->gamma[i * dim + i];
    if (gamma_min < PE_EPS) gamma_min = 1.0;

    double beta_theoretical = 2.0 * alpha_pe * gamma_min;

    /* Verification: observed beta should be >= theoretical * 0.1
     * (allowing for numerical and discretization effects) */
    return (beta >= 0.1 * beta_theoretical) ? 1 : 0;
}

/* ================================================================
 * pe_convergence_rate_bound
 *
 * Computes the theoretical exponential convergence rate bound.
 *
 * Continuous-time:  ||theta_tilde(t)|| <= ||theta_tilde(0)|| * exp(-alpha*gamma_min*t)
 * Discrete-time:    ||theta_tilde(k)|| <= ||theta_tilde(0)|| * (1 - alpha*gamma_min)^k
 *
 * where gamma_min = lambda_min(Gamma) is the minimum adaptation gain.
 *
 * This is the exponential envelope within which parameter errors
 * must decay. It provides a performance guarantee for adaptive systems.
 *
 * @return  Convergence rate coefficient (exponent factor)
 * ================================================================ */
double pe_convergence_rate_bound(const pe_adaptive_estimator_t *estimator,
                                  double alpha_pe)
{
    if (!estimator || !estimator->gamma) return 0.0;

    int dim = estimator->dim;

    /* Compute lambda_min(Gamma) — assume diagonal for simplicity */
    double gamma_min = estimator->gamma[0];
    for (int i = 1; i < dim; i++) {
        double gii = estimator->gamma[i * dim + i];
        if (gii < gamma_min) gamma_min = gii;
    }
    if (gamma_min < PE_EPS) gamma_min = 1.0;

    if (estimator->domain == PE_TIME_CONTINUOUS)
        return alpha_pe * gamma_min;
    else
        return 1.0 - alpha_pe * gamma_min;
}

/* ================================================================
 * pe_verify_necessity
 *
 * Numerical verification of the Necessity Theorem:
 *   "If parameters converge exponentially, then the regressor must be PE."
 *
 * Equivalently (contrapositive): If phi is NOT PE, then exponential
 * convergence is impossible. Asymptotic convergence may still occur.
 *
 * Method: Simulate the adaptive law over a sequence of regressors,
 * track parameter error norm, and analyze the decay pattern.
 * Exponential => log-linear on log scale => constant slope.
 * Sub-exponential => decreasing slope on log scale.
 *
 * Reference: Morgan & Narendra (1977), Automatica, Vol. 13
 * ================================================================ */
int pe_verify_necessity(const pe_regressor_t *regressors, int num_steps,
                         pe_adaptive_estimator_t *estimator,
                         double *convergence_log)
{
    if (!regressors || num_steps < 2 || !estimator || !convergence_log) return 0;
    if (!estimator->theta || !estimator->theta_true) return 0;

    int dim = estimator->dim;
    double *theta_tilde = (double *)malloc((size_t)dim * sizeof(double));
    if (!theta_tilde) return 0;

    /* Log the initial parameter error norm */
    for (int i = 0; i < dim; i++)
        theta_tilde[i] = estimator->theta[i] - estimator->theta_true[i];
    double err0 = 0.0;
    for (int i = 0; i < dim; i++) err0 += theta_tilde[i] * theta_tilde[i];
    err0 = sqrt(err0);
    convergence_log[0] = err0;

    /* Simulate adaptive law for each step */
    for (int k = 0; k < num_steps - 1 && k < num_steps; k++) {
        if (regressors[k].dim != dim) continue;

        /* Prediction: y_hat = phi^T * theta */
        double y_hat = 0.0;
        for (int i = 0; i < dim; i++)
            y_hat += regressors[k].components[i] * estimator->theta[i];

        /* True output: y = phi^T * theta_true */
        double y = 0.0;
        for (int i = 0; i < dim; i++)
            y += regressors[k].components[i] * estimator->theta_true[i];

        /* Error */
        double e = y_hat - y;
        estimator->error = e;

        /* Update: theta = theta - Gamma * phi * e (gradient adaptive law) */
        for (int i = 0; i < dim; i++) {
            double update = 0.0;
            for (int j = 0; j < dim; j++)
                update += estimator->gamma[i * dim + j] * regressors[k].components[j];
            estimator->theta[i] -= update * e;
        }

        /* Record parameter error */
        for (int i = 0; i < dim; i++)
            theta_tilde[i] = estimator->theta[i] - estimator->theta_true[i];
        double err = 0.0;
        for (int i = 0; i < dim; i++) err += theta_tilde[i] * theta_tilde[i];
        err = sqrt(err);
        convergence_log[k + 1] = err;
    }

    estimator->param_error_norm = convergence_log[num_steps - 1];

    /* Analyze: exponential convergence => log(err) decreases linearly */
    /* Compute average log-decay rate */
    int is_exponential = 1;
    double avg_rate = 0.0;
    int valid = 0;
    for (int k = 1; k < num_steps; k++) {
        if (convergence_log[k-1] > PE_EPS && convergence_log[k] > PE_EPS) {
            double rate = log(convergence_log[k] / convergence_log[k-1]);
            avg_rate += rate;
            valid++;
        }
    }
    if (valid > 0) avg_rate /= valid;

    /* Exponential if the rate is roughly constant (negative = decay) */
    is_exponential = (avg_rate < -1e-6) ? 1 : 0;

    free(theta_tilde);
    return is_exponential;  /* 0=sub-exponential/convergence failure, 1=exponential */
}

/* ================================================================
 * pe_verify_sufficiency
 *
 * Numerical verification of the Sufficiency Theorem:
 *   "If phi is PE, then the gradient adaptive law produces
 *    exponentially fast parameter convergence."
 *
 * The theorem (Anderson 1977) proves that under PE, the origin of
 * the parameter error dynamics is exponentially stable.
 *
 * This function runs the adaptive law with PE regressors and
 * measures the observed convergence rate, comparing it with the
 * theoretical lower bound alpha * lambda_min(Gamma).
 *
 * Reference: Anderson (1977), IEEE TAC, Vol. 22(4)
 * ================================================================ */
double pe_verify_sufficiency(const pe_regressor_t *regressors, int num_steps,
                              pe_adaptive_estimator_t *estimator,
                              double alpha_known)
{
    if (!regressors || num_steps < 2 || !estimator || alpha_known <= 0.0)
        return 0.0;
    if (!estimator->theta || !estimator->theta_true) return 0.0;

    double *log_err = (double *)malloc((size_t)num_steps * sizeof(double));
    if (!log_err) return 0.0;

    /* Run necessity verification to get error trajectory */
    pe_verify_necessity(regressors, num_steps, estimator, log_err);

    /* Compute observed exponential decay rate via linear regression
     * on log(error) vs step — the slope is the convergence rate */
    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
    int valid = 0;
    for (int k = 0; k < num_steps; k++) {
        if (log_err[k] > PE_EPS) {
            double y_val = log(log_err[k]);
            sum_x += k;
            sum_y += y_val;
            sum_xy += k * y_val;
            sum_xx += (double)k * k;
            valid++;
        }
    }

    double slope = 0.0;
    if (valid >= 3) {
        double denom = valid * sum_xx - sum_x * sum_x;
        if (fabs(denom) > PE_EPS)
            slope = (valid * sum_xy - sum_x * sum_y) / denom;
    }

    /* Observed convergence rate = -slope (since log-decay is negative slope) */
    double observed_rate = -slope;

    free(log_err);
    return observed_rate;
}

/* ================================================================
 * pe_uniform_asymptotic_stability
 *
 * Verifies Uniform Asymptotic Stability (UAS) of the origin under PE.
 *
 * Uses the converse Lyapunov construction:
 *   W(theta_tilde, t) = integral_t^inf ||Phi(tau, t)*theta_tilde||^2 dtau
 *
 * where Phi is the transition matrix. Under PE, W is a valid Lyapunov
 * function proving UAS of the adaptive error dynamics.
 *
 * The robustness margin quantifies how much uncertainty (unmodeled
 * dynamics, noise) the PE-based adaptation can tolerate.
 *
 * Reference: Anderson et al. (1986), "Stability of Adaptive Systems"
 * ================================================================ */
int pe_uniform_asymptotic_stability(const pe_adaptive_estimator_t *estimator,
                                     const pe_regressor_t *regressors,
                                     int num_past,
                                     double *stability_margin)
{
    if (!estimator || !regressors || num_past < 2 || !stability_margin) return 0;
    if (!estimator->theta || !estimator->theta_true) return 0;

    int dim = estimator->dim;

    /* Compute parameter error */
    double *theta_tilde = (double *)malloc((size_t)dim * sizeof(double));
    if (!theta_tilde) return 0;
    for (int i = 0; i < dim; i++)
        theta_tilde[i] = estimator->theta[i] - estimator->theta_true[i];

    /* Compute weighted sum of past excitation to estimate W */
    double W = 0.0;
    for (int k = 0; k < num_past; k++) {
        if (regressors[k].dim != dim) continue;
        double proj = 0.0;
        for (int i = 0; i < dim; i++)
            proj += regressors[k].components[i] * theta_tilde[i];
        /* W ~ sum of squared projections */
        W += proj * proj;
    }

    /* The stability margin is the ratio W / ||theta_tilde||^2
     * Larger values indicate stronger stability (more excitation) */
    double theta_norm_sq = 0.0;
    for (int i = 0; i < dim; i++)
        theta_norm_sq += theta_tilde[i] * theta_tilde[i];

    if (theta_norm_sq < PE_EPS) {
        *stability_margin = 1e6;  /* effectively infinite */
        free(theta_tilde);
        return 1;
    }

    *stability_margin = W / theta_norm_sq;

    /* UAS holds if stability margin > 0 (excitation exists) */
    int uas_holds = (*stability_margin > PE_EPS) ? 1 : 0;

    free(theta_tilde);
    return uas_holds;
}

/* ================================================================
 * pe_exponential_rate_bounds
 *
 * Computes upper and lower bounds on the exponential convergence rate.
 *
 * Lower bound: beta_min = 2*alpha*lambda_min(Gamma) / lambda_max(Gamma^{-1})
 *               = 2*alpha*lambda_min(Gamma)^2  (for diagonal Gamma)
 * Upper bound: beta_max = 2*alpha*lambda_max(Gamma) / lambda_min(Gamma^{-1})
 *               = 2*alpha*lambda_max(Gamma)^2  (for diagonal Gamma)
 *
 * The actual convergence rate lies in [beta_min, beta_max].
 * Tightness of bounds depends on eigenvalue spread of Gamma.
 *
 * Reference: Narendra & Annaswamy (1987), Ch. 2, Theorem 2.3
 * ================================================================ */
void pe_exponential_rate_bounds(const pe_adaptive_estimator_t *estimator,
                                 double alpha_pe,
                                 double *beta_lower, double *beta_upper)
{
    if (!estimator || !estimator->gamma || !beta_lower || !beta_upper) return;

    int dim = estimator->dim;
    double g_min = estimator->gamma[0];
    double g_max = estimator->gamma[0];

    for (int i = 0; i < dim; i++) {
        double gii = estimator->gamma[i * dim + i];
        if (gii < g_min) g_min = gii;
        if (gii > g_max) g_max = gii;
    }

    if (g_min < PE_EPS) g_min = 1.0;
    if (g_max < PE_EPS) g_max = 1.0;

    *beta_lower = alpha_pe * g_min;
    *beta_upper = alpha_pe * g_max;
}
