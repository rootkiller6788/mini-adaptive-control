import os
base = r"F:\nano-everything\mini-complex-control-theory\14. mini-adaptive-control\mini-robust-adaptive-control"
def w(rp, ct):
    with open(os.path.join(base, rp), "w", encoding="utf-8") as f:
        f.write(ct)
    return ct.count("\n")
t = 0
t += w("include/rac_robust_modification.h", """#ifndef RAC_ROBUST_MODIFICATION_H
#define RAC_ROBUST_MODIFICATION_H

#include "rac_core.h"

/*
 * Robust Modification Algorithms for Adaptive Control (L5)
 *
 * Implements the five canonical robustification methods:
 *   1. sigma-modification    (Ioannou & Kokotovic 1983)
 *   2. e-modification        (Narendra & Annaswamy 1987)
 *   3. switching-sigma       (Ioannou & Tsakalis 1986)
 *   4. dead-zone             (Peterson & Narendra 1982)
 *   5. normalization         (Praly 1983, Kreisselmeier 1985)
 *
 * Each method guarantees boundedness of all signals in the presence
 * of unmodeled dynamics and bounded disturbances.
 *
 * Theorem (sigma-modification): For the adaptive law
 *   dtheta/dt = -sigma * Gamma * theta + Gamma * phi * e
 * with sigma > 0, the equilibrium (e=0, theta=theta*) is
 * globally uniformly ultimately bounded.
 * Ref: Ioannou & Sun (1996), Theorem 8.4.1
 *
 * Theorem (e-modification): Replacing sigma with |e|*nu yields
 * similar robustness with reduced steady-state error when nu is
 * chosen appropriately.
 * Ref: Narendra & Annaswamy (1987), Theorem 1
 */

typedef struct {
    RACModificationType type;
    double sigma;
    double e_mod_nu;
    double switching_threshold_M0;
    double deadzone_width_d0;
    double normalization_nu;
    double leakage_lambda;
    double bounded_gain_rho;
    double composite_weight;
    bool is_active;
    char* description;
} RACRobustModConfig;

/* -------------------------------------------------------------------------
 * L2: Modification concept - each robust modification addresses parameter
 * drift by adding a damping or bounding term to the standard adaptive law
 * ------------------------------------------------------------------------- */

/** Compute sigma-modification term: -sigma * Gamma * theta
 *  Prevents parameter drift when excitation is low.
 *  theta_out = theta - sigma * Gamma * theta_old * dt */
void rac_sigma_modification(RACController* rac, const RACVector* phi,
                            double e1, double dt);

/** Compute e-modification term: -nu * |e1| * Gamma * theta
 *  Scales damping with tracking error magnitude. */
void rac_e_modification(RACController* rac, const RACVector* phi,
                        double e1, double dt);

/** Switching-sigma: sigma = 0 if ||theta|| < M0, else sigma0 * (||theta||/M0 - 1)
 *  Only activates when parameters leave a safe ball.
 *  Theorem: Guarantees ||theta(t)|| <= max(M0, ||theta(0)||) + epsilon.
 *  Ref: Ioannou & Tsakalis (1986) */
void rac_switching_sigma_modification(RACController* rac, const RACVector* phi,
                                       double e1, double dt);

/** Dead-zone modification: stops adaptation when |e1| < d0
 *  Prevents noise and unmodeled dynamics from driving adaptation.
 *  dtheta = 0 if |e1| < d0, else standard gradient update.
 *  Theorem: With d0 > sup|eta(t)|, tracking error converges to residual set
 *  of size O(d0). Ref: Peterson & Narendra (1982) */
void rac_deadzone_modification(RACController* rac, const RACVector* phi,
                               double e1, double dt);

/** Normalization: m^2 = 1 + n_s^2, where n_s bounds regressor growth.
 *  Ensures normalized regressor phi/m is bounded regardless of signals.
 *  Ref: Praly (1983) */
void rac_normalized_gradient_update(RACController* rac, const RACVector* phi,
                                     double e1, double dt);

/** Leakage: dtheta/dt = -lambda*(theta - theta0) + Gamma*phi*e
 *  Attracts parameters toward a priori estimate theta0. */
void rac_leakage_modification(RACController* rac, const RACVector* phi,
                              double e1, double dt);

/** Bounded-gain forgetting: covariance matrix P(t) is kept bounded
 *  by limiting its maximum eigenvalue.
 *  d/dt(P^{-1}) = -rho*P^{-1} + phi*phi^T, with P_min <= P <= P_max */
void rac_bounded_gain_forgetting(RACController* rac, const RACVector* phi,
                                  double dt);

/** Composite sigma+e modification: combines sigma and e-modification.
 *  dtheta/dt = -sigma*Gamma*theta - nu*|e1|*Gamma*theta + Gamma*phi*e */
void rac_composite_sigma_e_modification(RACController* rac, const RACVector* phi,
                                         double e1, double dt);

/* -------------------------------------------------------------------------
 * L5: Robust Adaptive Law Dispatcher
 * ------------------------------------------------------------------------- */

/** Apply the configured robust modification to the parameter update.
 *  Dispatches to the appropriate method based on rac->mod_type.
 *  This is the main entry point called from rac_step(). */
void rac_apply_robust_modification(RACController* rac, const RACVector* phi,
                                    double e1, double dt);

/* -------------------------------------------------------------------------
 * L5: Bursting Detection and Prevention
 *
 * Bursting: intermittent large transients in adaptive systems caused
 * by parameter drift during low excitation periods followed by sudden
 * re-excitation. The robust modifications above prevent bursting.
 * Ref: Anderson (1985), "Adaptive systems, lack of persistency of
 * excitation and bursting phenomena"
 * ------------------------------------------------------------------------- */

/** Detect if the system is currently experiencing a bursting event.
 *  Criteria: sudden increase in tracking error RMS > 5x baseline
 *  accompanied by rapid parameter change ||dtheta/dt|| > threshold. */
bool rac_bursting_detect(RACController* rac, double error_threshold_factor,
                         double drift_threshold);

/** Return the number of bursting events detected so far. */
int rac_bursting_count(RACController* rac);

/** Reset bursting counter. */
void rac_bursting_reset(RACController* rac);

/* -------------------------------------------------------------------------
 * L5: Robust modification analysis utilities
 * ------------------------------------------------------------------------- */

/** Compute the damping level: amount of parameter update suppression.
 *  Returns value in [0, 1] where 0 = full suppression, 1 = no modification. */
double rac_damping_level(RACController* rac);

/** Check if the current modification is active (e.g., inside dead-zone,
 *  outside projection boundary, sigma switched on). */
bool rac_modification_is_active(RACController* rac);

/** Print the configuration of the current robust modification. */
void rac_modification_print(RACController* rac);

/** Create a default robust modification configuration. */
RACRobustModConfig* rac_robust_config_create(void);
void rac_robust_config_free(RACRobustModConfig* cfg);
void rac_robust_config_print(const RACRobustModConfig* cfg);

#endif /* RAC_ROBUST_MODIFICATION_H */
""")
print(f"Total after rac_robust_modification.h: {t} lines")