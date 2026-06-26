#ifndef RAC_PROJECTION_H
#define RAC_PROJECTION_H

#include "rac_core.h"

/*
 * Parameter Projection for Robust Adaptive Control (L4 + L5)
 *
 * Theorem (Projection Operator Properties, Krstic et al. 1995, App. E):
 *   Given a convex set Theta = {theta in R^n : S(theta) <= 0} where
 *   S is a smooth convex function, the projection operator Proj{tau}
 *   satisfies:
 *     1. theta(t) in Theta for all t >= 0
 *     2. tilde{theta}^T * (Proj{tau} - tau) <= 0
 *     3. ||Proj{tau}|| <= ||tau||
 *   Property 2 ensures the Lyapunov derivative remains non-positive.
 *
 * Theorem (Gradient Projection, Tao 2003, Ch. 4):
 *   With projection, if theta* in Theta, then the parameter error
 *   remains bounded and the tracking error converges to zero under
 *   ideal conditions (no unmodeled dynamics).
 */

/* L3: Projection boundary types */
typedef enum {
    RAC_PROJ_HYPERCUBE = 0,       /* Box constraints: theta_min_i <= theta_i <= theta_max_i */
    RAC_PROJ_HYPERSPHERE = 1,     /* ||theta|| <= M */
    RAC_PROJ_HYPERPLANE = 2,      /* Single linear constraint: a^T * theta <= b */
    RAC_PROJ_POLYTOPE = 3,        /* Multiple linear constraints */
    RAC_PROJ_SMOOTH_CONVEX = 4    /* General smooth convex function S(theta) <= 0 */
} RACProjectionType;

/* L3: Projection constraint set descriptor */
typedef struct {
    RACProjectionType type;
    double* lower_bounds;         /* For hypercube: theta_min */
    double* upper_bounds;         /* For hypercube: theta_max */
    double M;                      /* For hypersphere: radius */
    double* A;                     /* For polytope: constraint matrix */
    double* b;                     /* For polytope: constraint vector */
    int n_constraints;            /* Number of polytope constraints */
    double (*S)(const double* theta, int n);           /* Smooth convex function */
    void (*grad_S)(const double* theta, int n, double* grad); /* Gradient of S */
    double epsilon;               /* Boundary layer width */
    int dim;                      /* Parameter dimension */
} RACProjectionSet;

/* L5: Projection operator implementation */

/* Compute Proj{theta_dot} for hypercube constraints.
 * tau: the unprojected update direction
 * theta: current parameter estimate
 * Returns 1 if projection was active (parameter on boundary), 0 otherwise. */
int rac_projection_hypercube(const double* tau, const double* theta,
                              const double* theta_min, const double* theta_max,
                              int n, double* proj_tau);

/* Compute Proj{tau} for hypersphere constraint ||theta|| <= M.
 * Implements: Proj{tau} = tau if ||theta|| < M or grad^T tau <= 0,
 *              else tau - grad * (grad^T tau) / ||grad||^2 * (||theta|| - M) / epsilon */
int rac_projection_hypersphere(const double* tau, const double* theta,
                                double M, double epsilon, int n, double* proj_tau);

/* Compute Proj{tau} for general smooth convex constraint S(theta) <= 0.
 * Proj{tau} = tau                                       if S < 0 or grad_S^T tau <= 0
 *            = tau - grad_S * (grad_S^T tau) / ||grad_S||^2 * S   otherwise
 * Ref: Krstic et al. (1995), Appendix E, Lemma E.1 */
int rac_projection_smooth_convex(const double* tau, const double* theta,
                                  double (*S)(const double*, int),
                                  void (*grad_S)(const double*, int, double*),
                                  double epsilon, int n, double* proj_tau);

/* Apply projection to the controller's parameter update.
 * Modifies rac->theta_dot in place to satisfy projection constraints.
 * Returns 1 if projection was active. */
int rac_apply_projection(RACController* rac, const double* unprojected_dot);

/* L5: Check if parameter is on the projection boundary */
bool rac_is_on_boundary(RACController* rac);

/* L5: Compute distance to projection boundary */
double rac_distance_to_boundary(RACController* rac);

/* L5: Create a default projection set for hypercube bounds */
RACProjectionSet* rac_projection_set_hypercube(int dim, const double* lb,
                                                const double* ub);
RACProjectionSet* rac_projection_set_hypersphere(int dim, double M, double eps);
void rac_projection_set_free(RACProjectionSet* ps);
void rac_projection_set_print(const RACProjectionSet* ps);

/* L4: Verify projection properties (for testing) */
bool rac_projection_verify_property1(const RACProjectionSet* ps,
                                      const double* theta);
bool rac_projection_verify_property2(const RACProjectionSet* ps,
                                      const double* theta,
                                      const double* tau,
                                      const double* proj_tau);
bool rac_projection_verify_property3(const double* tau, const double* proj_tau, int n);

#endif /* RAC_PROJECTION_H */
