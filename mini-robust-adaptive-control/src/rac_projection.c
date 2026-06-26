#include "rac_projection.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/*
 * Parameter Projection Operator for Robust Adaptive Control
 *
 * Theorem (Projection Properties, Krstic et al. 1995, App. E, Lemma E.1):
 *   Let Theta = {theta | S(theta) <= 0} where S is C^1 and convex.
 *   The projection operator:
 *     Proj{tau} = tau                              if S(theta) < 0 or gradS^T*tau <= 0
 *               = tau - gradS*gradS^T*tau/||gradS||^2 * S/epsilon   otherwise
 *   satisfies:
 *     P1. theta(t) in Theta for all t >= 0 (if theta(0) in Theta)
 *     P2. theta_tilde^T * (Proj{tau} - tau) <= 0
 *     P3. ||Proj{tau}|| <= ||tau||
 *   where P2 is the key property ensuring Lyapunov stability: the projection
 *   does not increase V_dot compared to the unprojected update.
 *
 * Theorem (Gradient Projection, Tao 2003, Ch. 4, Thm 4.5):
 *   With projection to a known convex set containing theta*, the parameter
 *   estimate remains bounded and the tracking error converges to zero under
 *   ideal matching conditions.
 *
 * Hypercube projection is the most common form: theta_i in [theta_min_i, theta_max_i].
 * The projection for each component is:
 *   Proj_i{tau_i} = tau_i                                   if theta_i in (min_i, max_i)
 *                 = tau_i                                    if theta_i at min_i and tau_i >= 0
 *                 = tau_i                                    if theta_i at max_i and tau_i <= 0
 *                 = 0                                        otherwise
 * =========================================================================== */

int rac_projection_hypercube(const double* tau, const double* theta,
                              const double* theta_min, const double* theta_max,
                              int n, double* proj_tau) {
    if (!tau || !theta || !theta_min || !theta_max || !proj_tau || n <= 0)
        return 0;
    int projected = 0;
    for (int i = 0; i < n; i++) {
        proj_tau[i] = tau[i];
        if (theta[i] <= theta_min[i] && tau[i] < 0.0) {
            proj_tau[i] = 0.0;
            projected = 1;
        } else if (theta[i] >= theta_max[i] && tau[i] > 0.0) {
            proj_tau[i] = 0.0;
            projected = 1;
        }
    }
    return projected;
}

int rac_projection_hypersphere(const double* tau, const double* theta,
                                double M, double epsilon, int n, double* proj_tau) {
    if (!tau || !theta || !proj_tau || n <= 0) return 0;

    /* Compute theta norm */
    double theta_norm = 0.0;
    for (int i = 0; i < n; i++) theta_norm += theta[i] * theta[i];
    theta_norm = sqrt(theta_norm);

    /* Compute grad S = 2*theta, normalized: grad = theta / ||theta|| */
    /* S(theta) = (||theta||^2 - M^2) / (2*M) */
    double S = (theta_norm * theta_norm - M * M) / (2.0 * M);

    if (S < 0.0) {
        /* Inside the feasible set */
        memcpy(proj_tau, tau, n * sizeof(double));
        return 0;
    }

    /* Compute dot product grad_S^T * tau = theta^T * tau / ||theta|| */
    double grad_dot_tau = 0.0;
    for (int i = 0; i < n; i++)
        grad_dot_tau += theta[i] * tau[i];
    if (theta_norm > 1e-12)
        grad_dot_tau /= theta_norm;

    if (grad_dot_tau <= 0.0) {
        /* Moving inward or tangent */
        memcpy(proj_tau, tau, n * sizeof(double));
        return 0;
    }

    /* Project: Proj{tau} = tau - grad * (grad^T*tau) * max(S/epsilon, 0) */
    double factor = (epsilon > 1e-12) ? fmin(S / epsilon, 1.0) : 1.0;
    /* grad is already a unit vector: ||grad|| = 1 */

    for (int i = 0; i < n; i++) {
        double grad_i = (theta_norm > 1e-12) ? theta[i] / theta_norm : 0.0;
        proj_tau[i] = tau[i] - grad_i * grad_dot_tau * factor;
    }
    return 1;
}

int rac_projection_smooth_convex(const double* tau, const double* theta,
                                  double (*S)(const double*, int),
                                  void (*grad_S)(const double*, int, double*),
                                  double epsilon, int n, double* proj_tau) {
    if (!tau || !theta || !S || !grad_S || !proj_tau || n <= 0) return 0;

    double S_val = S(theta, n);

    if (S_val < 0.0) {
        memcpy(proj_tau, tau, n * sizeof(double));
        return 0;
    }

    double* grad = (double*)calloc(n, sizeof(double));
    grad_S(theta, n, grad);

    /* grad^T * tau */
    double grad_dot_tau = 0.0;
    for (int i = 0; i < n; i++) grad_dot_tau += grad[i] * tau[i];

    if (grad_dot_tau <= 0.0) {
        memcpy(proj_tau, tau, n * sizeof(double));
        free(grad);
        return 0;
    }

    /* ||grad||^2 */
    double grad_norm_sq = 0.0;
    for (int i = 0; i < n; i++) grad_norm_sq += grad[i] * grad[i];

    if (grad_norm_sq < 1e-15) {
        memcpy(proj_tau, tau, n * sizeof(double));
        free(grad);
        return 0;
    }

    double factor = (epsilon > 1e-12) ? fmin(S_val / epsilon, 1.0) : 1.0;

    for (int i = 0; i < n; i++)
        proj_tau[i] = tau[i] - grad[i] * (grad_dot_tau / grad_norm_sq) * factor;

    free(grad);
    return 1;
}

int rac_apply_projection(RACController* rac, const double* unprojected_dot) {
    if (!rac || !unprojected_dot) return 0;

    /* Apply hypercube projection by default */
    return rac_projection_hypercube(unprojected_dot, rac->theta,
                                     rac->theta_min, rac->theta_max,
                                     rac->n_params, rac->theta_dot);
}

bool rac_is_on_boundary(RACController* rac) {
    if (!rac) return false;
    for (int i = 0; i < rac->n_params; i++) {
        if (fabs(rac->theta[i] - rac->theta_min[i]) < 1e-9 ||
            fabs(rac->theta[i] - rac->theta_max[i]) < 1e-9)
            return true;
    }
    return false;
}

double rac_distance_to_boundary(RACController* rac) {
    if (!rac) return DBL_MAX;
    double min_dist = DBL_MAX;
    for (int i = 0; i < rac->n_params; i++) {
        double d_lo = rac->theta[i] - rac->theta_min[i];
        double d_hi = rac->theta_max[i] - rac->theta[i];
        if (d_lo < min_dist) min_dist = d_lo;
        if (d_hi < min_dist) min_dist = d_hi;
    }
    return min_dist;
}

RACProjectionSet* rac_projection_set_hypercube(int dim, const double* lb,
                                                const double* ub) {
    if (!lb || !ub || dim <= 0) return NULL;
    RACProjectionSet* ps = (RACProjectionSet*)calloc(1, sizeof(RACProjectionSet));
    if (!ps) return NULL;
    ps->type = RAC_PROJ_HYPERCUBE;
    ps->dim = dim;
    ps->lower_bounds = (double*)calloc(dim, sizeof(double));
    ps->upper_bounds = (double*)calloc(dim, sizeof(double));
    if (!ps->lower_bounds || !ps->upper_bounds) {
        rac_projection_set_free(ps); return NULL;
    }
    memcpy(ps->lower_bounds, lb, dim * sizeof(double));
    memcpy(ps->upper_bounds, ub, dim * sizeof(double));
    ps->epsilon = 1e-4;
    return ps;
}

RACProjectionSet* rac_projection_set_hypersphere(int dim, double M, double eps) {
    if (dim <= 0 || M <= 0.0) return NULL;
    RACProjectionSet* ps = (RACProjectionSet*)calloc(1, sizeof(RACProjectionSet));
    if (!ps) return NULL;
    ps->type = RAC_PROJ_HYPERSPHERE;
    ps->dim = dim;
    ps->M = M;
    ps->epsilon = eps;
    return ps;
}

void rac_projection_set_free(RACProjectionSet* ps) {
    if (!ps) return;
    free(ps->lower_bounds);
    free(ps->upper_bounds);
    free(ps->A);
    free(ps->b);
    free(ps);
}

void rac_projection_set_print(const RACProjectionSet* ps) {
    if (!ps) { printf("ProjectionSet: NULL\n"); return; }
    printf("=== Projection Set [dim=%d] ===\n", ps->dim);
    const char* type_names[] = {"HYPERCUBE","HYPERSPHERE","HYPERPLANE","POLYTOPE","SMOOTH_CONVEX"};
    printf("  Type: %s  epsilon=%.6f\n", type_names[ps->type], ps->epsilon);
    if (ps->type == RAC_PROJ_HYPERCUBE) {
        printf("  Bounds: [");
        for (int i = 0; i < ps->dim; i++) printf("%.3f ", ps->lower_bounds[i]);
        printf("] -> [");
        for (int i = 0; i < ps->dim; i++) printf("%.3f ", ps->upper_bounds[i]);
        printf("]\n");
    }
    if (ps->type == RAC_PROJ_HYPERSPHERE) {
        printf("  M=%.4f (||theta|| <= M)\n", ps->M);
    }
}

/* Verification functions for projection properties */
bool rac_projection_verify_property1(const RACProjectionSet* ps,
                                      const double* theta) {
    if (!ps || !theta) return false;
    /* Check theta is within the constraint set */
    if (ps->type == RAC_PROJ_HYPERCUBE) {
        for (int i = 0; i < ps->dim; i++)
            if (theta[i] < ps->lower_bounds[i] - 1e-9 ||
                theta[i] > ps->upper_bounds[i] + 1e-9)
                return false;
        return true;
    }
    if (ps->type == RAC_PROJ_HYPERSPHERE) {
        double norm_sq = 0.0;
        for (int i = 0; i < ps->dim; i++) norm_sq += theta[i] * theta[i];
        return sqrt(norm_sq) <= ps->M + 1e-9;
    }
    return true;
}

bool rac_projection_verify_property2(const RACProjectionSet* ps,
                                      const double* theta,
                                      const double* tau,
                                      const double* proj_tau) {
    if (!ps || !theta || !tau || !proj_tau) return false;
    /* Property 2: theta_tilde^T * (Proj{tau} - tau) <= 0 */
    /* Since we don't know theta*, we check (theta - theta_center)^T * (proj - tau) <= 0 */
    /* Simplified: check that projection reduces outward velocity */
    double dot = 0.0;
    for (int i = 0; i < ps->dim; i++)
        dot += theta[i] * (proj_tau[i] - tau[i]);
    return dot <= 0.0 + 1e-9;
}

bool rac_projection_verify_property3(const double* tau, const double* proj_tau, int n) {
    if (!tau || !proj_tau || n <= 0) return false;
    /* Property 3: ||Proj{tau}|| <= ||tau|| */
    double norm_tau = 0.0, norm_proj = 0.0;
    for (int i = 0; i < n; i++) {
        norm_tau += tau[i] * tau[i];
        norm_proj += proj_tau[i] * proj_tau[i];
    }
    return norm_proj <= norm_tau + 1e-9;
}
