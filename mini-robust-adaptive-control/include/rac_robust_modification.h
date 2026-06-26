#ifndef RAC_ROBUST_MODIFICATION_H
#define RAC_ROBUST_MODIFICATION_H

#include "rac_core.h"

/*
 * Robust Modification Algorithms for Adaptive Control (L5)
 *
 * The five canonical robustification methods that guarantee boundedness
 * of all signals in the presence of unmodeled dynamics and bounded disturbances:
 *   1. sigma-modification    (Ioannou & Kokotovic 1983)
 *   2. e-modification        (Narendra & Annaswamy 1987)
 *   3. switching-sigma       (Ioannou & Tsakalis 1986)
 *   4. dead-zone             (Peterson & Narendra 1982)
 *   5. normalization         (Praly 1983)
 *
 * Theorem (sigma-mod, Ioannou & Sun 1996, Thm 8.4.1):
 *   With dtheta/dt = -sigma*Gamma*theta + Gamma*phi*e, sigma > 0,
 *   all signals are globally uniformly ultimately bounded.
 *
 * Theorem (e-mod, Narendra & Annaswamy 1987, Thm 1):
 *   Replacing sigma with nu*|e1| yields robustness with reduced
 *   steady-state error when nu is chosen appropriately.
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

/* L5: Apply sigma-modification: -sigma * Gamma * theta */
void rac_sigma_modification(RACController* rac, const RACVector* phi,
                            double e1, double dt);

/* L5: Apply e-modification: -nu * |e1| * Gamma * theta */
void rac_e_modification(RACController* rac, const RACVector* phi,
                        double e1, double dt);

/* L5: Switching-sigma: sigma=0 if ||theta|| < M0, else ramps up */
void rac_switching_sigma_modification(RACController* rac, const RACVector* phi,
                                       double e1, double dt);

/* L5: Dead-zone: stops adaptation when |e1| < d0 */
void rac_deadzone_modification(RACController* rac, const RACVector* phi,
                               double e1, double dt);

/* L5: Normalized gradient: m^2 = 1 + n_s^2 bounds regressor */
void rac_normalized_gradient_update(RACController* rac, const RACVector* phi,
                                     double e1, double dt);

/* L5: Leakage: dtheta/dt = -lambda*(theta - theta0) + Gamma*phi*e */
void rac_leakage_modification(RACController* rac, const RACVector* phi,
                              double e1, double dt);

/* L5: Bounded-gain forgetting keeps P(t) bounded */
void rac_bounded_gain_forgetting(RACController* rac, const RACVector* phi,
                                  double dt);

/* L5: Composite sigma+e modification */
void rac_composite_sigma_e_modification(RACController* rac, const RACVector* phi,
                                         double e1, double dt);

/* L5: Main dispatcher - applies configured robust modification */
void rac_apply_robust_modification(RACController* rac, const RACVector* phi,
                                    double e1, double dt);

/* L5: Bursting detection - Anderson (1985) */
bool rac_bursting_detect(RACController* rac, double error_factor, double drift_thresh);
int rac_bursting_count(RACController* rac);
void rac_bursting_reset(RACController* rac);

/* L5: Analysis utilities */
double rac_damping_level(RACController* rac);
bool rac_modification_is_active(RACController* rac);
void rac_modification_print(RACController* rac);

/* L5: Configuration lifecycle */
RACRobustModConfig* rac_robust_config_create(void);
void rac_robust_config_free(RACRobustModConfig* cfg);
void rac_robust_config_print(const RACRobustModConfig* cfg);

#endif /* RAC_ROBUST_MODIFICATION_H */
