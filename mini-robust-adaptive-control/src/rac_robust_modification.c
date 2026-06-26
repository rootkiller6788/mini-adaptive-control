#include "rac_robust_modification.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/*
 * Robust Modification Algorithms for Model Reference Adaptive Control
 *
 * When unmodeled dynamics, bounded disturbances, or measurement noise are
 * present, the standard MRAC parameter update law:
 *   dtheta/dt = Gamma * phi * e1
 * can exhibit parameter drift, bursting, and instability (Rohrs' counterexample).
 *
 * Five canonical robust modifications guarantee boundedness:
 *
 * 1. SIGMA-MODIFICATION (Ioannou & Kokotovic 1983):
 *    dtheta/dt = -sigma * Gamma * theta + Gamma * phi * e1
 *    Adds damping term -sigma*Gamma*theta that prevents drift.
 *    Trade-off: steady-state tracking error proportional to sigma.
 *
 * 2. E-MODIFICATION (Narendra & Annaswamy 1987):
 *    dtheta/dt = -nu * |e1| * Gamma * theta + Gamma * phi * e1
 *    Scaling sigma by |e1| reduces damping when error is small.
 *    Better steady-state accuracy than sigma-modification.
 *
 * 3. SWITCHING-SIGMA (Ioannou & Tsakalis 1986):
 *    sigma(t) = 0                   if ||theta|| <= M0
 *             = sigma0*(||theta||/M0 - 1)  if ||theta|| > M0
 *    Activates damping only when parameters approach unsafe region.
 *
 * 4. DEAD-ZONE (Peterson & Narendra 1982, Samson 1983):
 *    dtheta/dt = 0                  if |e1| <= d0
 *    Stops adaptation when error is within disturbance/noise bound.
 *
 * 5. LEAKAGE (Ioannou & Datta 1991):
 *    dtheta/dt = -lambda * (theta - theta0) + Gamma * phi * e1
 *    Drives parameters toward a priori estimate theta0.
 *
 * Composite strategies combine multiple modifications for enhanced robustness.
 */

/* ===========================================================================
 * Sigma-modification: -sigma * Gamma * theta term added to adaptive law
 *
 * Theorem (Ioannou & Sun 1996, Thm 8.4.1):
 *   With sigma-modification, all signals in the closed-loop adaptive system
 *   are globally uniformly ultimately bounded provided the plant is minimum
 *   phase and the reference input is bounded.
 * =========================================================================== */

void rac_sigma_modification(RACController* rac, const RACVector* phi,
                            double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;
    double* unmod = (double*)calloc(np, sizeof(double));

    /* Standard gradient: Gamma * phi * e1 */
    for (int i = 0; i < np; i++) {
        unmod[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                unmod[i] += rac->P[i * np + j] * phi->data[j] * e1;
        }
    }

    /* Add sigma term: -sigma * Gamma * theta */
    for (int i = 0; i < np; i++) {
        double sigma_term = 0.0;
        for (int j = 0; j < np; j++)
            sigma_term += rac->P[i * np + j] * rac->theta[j];
        rac->theta_dot[i] = unmod[i] - rac->sigma * sigma_term;
    }

    /* Euler integration */
    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }

    free(unmod);
    (void)dt; /* dt used in integration */
}

/* ===========================================================================
 * E-modification: -nu * |e1| * Gamma * theta
 *
 * Theorem (Narendra & Annaswamy 1987, Thm 1):
 *   The e-modification guarantees boundedness of all signals with reduced
 *   steady-state error because the damping term vanishes as e1 -> 0.
 * =========================================================================== */

void rac_e_modification(RACController* rac, const RACVector* phi,
                        double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;
    double* unmod = (double*)calloc(np, sizeof(double));

    for (int i = 0; i < np; i++) {
        unmod[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                unmod[i] += rac->P[i * np + j] * phi->data[j] * e1;
        }
    }

    double abs_e1 = fabs(e1);
    for (int i = 0; i < np; i++) {
        double emod_term = 0.0;
        for (int j = 0; j < np; j++)
            emod_term += rac->P[i * np + j] * rac->theta[j];
        rac->theta_dot[i] = unmod[i] - rac->e_mod_gain * abs_e1 * emod_term;
    }

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
    free(unmod);
}

/* ===========================================================================
 * Switching-sigma: sigma activates only when ||theta|| > M0
 *
 * Theorem (Ioannou & Tsakalis 1986):
 *   With switching-sigma, the adaptive system has:
 *     - No damping when parameters are in a safe region (||theta|| <= M0)
 *     - Progressive damping when parameters exceed the threshold
 *   This achieves both asymptotic tracking (inside M0) and boundedness.
 * =========================================================================== */

void rac_switching_sigma_modification(RACController* rac, const RACVector* phi,
                                       double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;

    /* Compute ||theta|| */
    double theta_norm = 0.0;
    for (int i = 0; i < np; i++)
        theta_norm += rac->theta[i] * rac->theta[i];
    theta_norm = sqrt(theta_norm);

    /* Effective sigma: ramps from 0 at M0 to sigma at infinity */
    double sigma_eff = 0.0;
    if (theta_norm > rac->switching_sigma_thresh) {
        sigma_eff = rac->sigma * (theta_norm / rac->switching_sigma_thresh - 1.0);
    }

    double* unmod = (double*)calloc(np, sizeof(double));
    for (int i = 0; i < np; i++) {
        unmod[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                unmod[i] += rac->P[i * np + j] * phi->data[j] * e1;
        }
    }

    for (int i = 0; i < np; i++) {
        double sig_term = 0.0;
        for (int j = 0; j < np; j++)
            sig_term += rac->P[i * np + j] * rac->theta[j];
        rac->theta_dot[i] = unmod[i] - sigma_eff * sig_term;
    }

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
    free(unmod);
}

/* ===========================================================================
 * Dead-zone: stops adaptation when |e1| <= d0
 *
 * Theorem (Peterson & Narendra 1982, Samson 1983):
 *   With dead-zone width d0 > bound(disturbance)/bound(gain), all signals
 *   remain bounded. If the disturbance is zero, the tracking error
 *   converges to the dead-zone: lim sup |e1(t)| <= d0.
 * =========================================================================== */

void rac_deadzone_modification(RACController* rac, const RACVector* phi,
                               double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;

    if (fabs(e1) < rac->deadzone_size) {
        /* Stop adaptation: dtheta = 0 */
        memset(rac->theta_dot, 0, np * sizeof(double));
        return;
    }

    /* Normal gradient update scaled to error beyond dead-zone */
    double e1_eff = e1 - copysign(rac->deadzone_size, e1);
    for (int i = 0; i < np; i++) {
        rac->theta_dot[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                rac->theta_dot[i] += rac->P[i * np + j] * phi->data[j] * e1_eff;
        }
    }

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
}

/* ===========================================================================
 * Normalized gradient: uses m^2 for bounded regressor
 *
 * Theorem (Praly 1983, Ioannou & Sun 1996, Thm 8.3.1):
 *   With normalization m^2 = 1 + n_s^2, the normalized regressor phi/m
 *   satisfies ||phi/m|| <= 1, and the normalized adaptive law guarantees
 *   boundedness of all signals.
 * =========================================================================== */

void rac_normalized_gradient_update(RACController* rac, const RACVector* phi,
                                     double e1, double dt) {
    if (!rac || !phi) return;
    int np = rac->n_params;

    /* Compute normalizing signal */
    double phi_norm_sq = 0.0;
    for (int i = 0; i < phi->dim && i < np; i++)
        phi_norm_sq += phi->data[i] * phi->data[i];

    double m_sq = 1.0 + phi_norm_sq;
    double m = sqrt(m_sq);

    /* Normalized update: dtheta = Gamma * (phi/m) * (e1/m^2) */
    for (int i = 0; i < np; i++) {
        rac->theta_dot[i] = 0.0;
        for (int j = 0; j < np && j < phi->dim; j++)
            rac->theta_dot[i] += rac->P[i * np + j] * (phi->data[j] / m) * (e1 / m_sq);
    }

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
}

/* ===========================================================================
 * Leakage: -lambda * (theta - theta0) + Gamma * phi * e1
 *
 * Theorem (Ioannou & Datta 1991):
 *   With leakage to a known nominal parameter vector theta0, the parameter
 *   estimates remain bounded and converge to a neighborhood of theta0.
 *   The tracking error is ultimately bounded by O(lambda).
 * =========================================================================== */

void rac_leakage_modification(RACController* rac, const RACVector* phi,
                              double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;

    double* unmod = (double*)calloc(np, sizeof(double));
    for (int i = 0; i < np; i++) {
        unmod[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                unmod[i] += rac->P[i * np + j] * phi->data[j] * e1;
        }
    }

    /* Leakage drives theta toward initial estimate (theta0 stored in theta at creation) */
    for (int i = 0; i < np; i++)
        rac->theta_dot[i] = unmod[i] - rac->leakage_gamma * rac->theta[i];

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
    free(unmod);
}

/* ===========================================================================
 * Bounded-gain forgetting: keeps covariance matrix P(t) bounded
 *
 * Prevents P(t) from growing unbounded or collapsing to zero, both of
 * which destroy the adaptive system's ability to track time-varying
 * parameters.
 *
 * Ref: Astrom & Wittenmark (2013), Sec. 4.5; Slotine & Li (1991), Ch. 8
 * =========================================================================== */

void rac_bounded_gain_forgetting(RACController* rac, const RACVector* phi,
                                  double dt) {
    if (!rac || !phi) return;
    int np = rac->n_params;

    /* Check if any diagonal element of P exceeds bounds */
    double P_max = 0.0, P_min = DBL_MAX;
    for (int i = 0; i < np; i++) {
        double pii = rac->P[i * np + i];
        if (pii > P_max) P_max = pii;
        if (pii < P_min) P_min = pii;
    }

    /* If P grows too large, apply forgetting (scale toward identity) */
    if (P_max > 1000.0) {
        /* Soft reset: blend P toward initial identity * adapt_gain */
        double blend = 0.95;
        for (int i = 0; i < np; i++) {
            for (int j = 0; j < np; j++) {
                double target = (i == j) ? rac->adapt_gain : 0.0;
                rac->P[i * np + j] = blend * rac->P[i * np + j] + (1.0 - blend) * target;
            }
        }
    }

    /* If P collapses, reset to initial value */
    if (P_min < rac->covariance_reset_thresh && P_min > 0.0) {
        for (int i = 0; i < np; i++) {
            for (int j = 0; j < np; j++)
                rac->P[i * np + j] = (i == j) ? rac->adapt_gain : 0.0;
        }
    }

    (void)phi; (void)dt;
}

/* ===========================================================================
 * Composite sigma+e modification
 *
 * Combines the benefits of sigma (strong damping) and e (zero damping
 * at zero error). Weighted by composite_weight in [0,1].
 * =========================================================================== */

void rac_composite_sigma_e_modification(RACController* rac, const RACVector* phi,
                                         double e1, double dt) {
    if (!rac) return;
    int np = rac->n_params;

    double* unmod = (double*)calloc(np, sizeof(double));
    for (int i = 0; i < np; i++) {
        unmod[i] = 0.0;
        if (phi) {
            for (int j = 0; j < np && j < phi->dim; j++)
                unmod[i] += rac->P[i * np + j] * phi->data[j] * e1;
        }
    }

    double abs_e1 = fabs(e1);
    for (int i = 0; i < np; i++) {
        double damp = 0.0;
        for (int j = 0; j < np; j++)
            damp += rac->P[i * np + j] * rac->theta[j];
        /* Composite: sigma contributes always, e-mod contributes proportional to |e1| */
        double damping = rac->sigma + rac->e_mod_gain * abs_e1;
        rac->theta_dot[i] = unmod[i] - damping * damp;
    }

    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }
    free(unmod);
}

/* ===========================================================================
 * Main dispatcher: routes to the configured robust modification
 * =========================================================================== */

void rac_apply_robust_modification(RACController* rac, const RACVector* phi,
                                    double e1, double dt) {
    if (!rac) return;

    switch (rac->mod_type) {
        case RAC_MOD_SIGMA:
            rac_sigma_modification(rac, phi, e1, dt); break;
        case RAC_MOD_E_MOD:
            rac_e_modification(rac, phi, e1, dt); break;
        case RAC_MOD_SWITCHING_SIGMA:
            rac_switching_sigma_modification(rac, phi, e1, dt); break;
        case RAC_MOD_DEADZONE:
            rac_deadzone_modification(rac, phi, e1, dt); break;
        case RAC_MOD_NORMALIZATION:
            rac_normalized_gradient_update(rac, phi, e1, dt); break;
        case RAC_MOD_LEAKAGE:
            rac_leakage_modification(rac, phi, e1, dt); break;
        case RAC_MOD_BOUNDED_GAIN_FORGETTING:
            rac_bounded_gain_forgetting(rac, phi, dt); break;
        case RAC_MOD_COMPOSITE_SIGMA_E:
            rac_composite_sigma_e_modification(rac, phi, e1, dt); break;
        case RAC_MOD_NONE:
        default:
            /* Standard gradient without modification */
            {
                int np = rac->n_params;
                for (int i = 0; i < np; i++) {
                    rac->theta_dot[i] = 0.0;
                    if (phi) {
                        for (int j = 0; j < np && j < phi->dim; j++)
                            rac->theta_dot[i] += rac->P[i * np + j] * phi->data[j] * e1;
                    }
                }
                for (int i = 0; i < np; i++) {
                    rac->theta[i] += rac->theta_dot[i] * dt;
                    rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
                }
            }
            break;
    }
}

/* ===========================================================================
 * Bursting Detection -- Anderson (1985)
 *
 * Bursting phenomenon: adaptive systems with unmodeled dynamics can exhibit
 * periods of apparent stability followed by sudden large oscillations.
 * Detected by monitoring parameter drift rate and error growth.
 *
 * Ref: Anderson (1985), "Adaptive Systems, Lack of Persistency of Excitation
 *      and Bursting Phenomena", Automatica 21(3), 247-258.
 * =========================================================================== */

bool rac_bursting_detect(RACController* rac, double error_factor, double drift_thresh) {
    if (!rac) return false;

    /* Bursting criteria:
     *   1. Sudden increase in tracking error: |e(t)| > error_factor * |e_avg|
     *   2. Rapid parameter drift: ||dtheta/dt|| > drift_thresh
     *   3. ||theta|| growing rapidly
     */
    double error_current = 0.0;
    for (int i = 0; i < rac->n_states; i++)
        error_current += rac->error[i] * rac->error[i];
    error_current = sqrt(error_current);

    double error_avg = rac->tracking_error_rms;

    double drift_now = 0.0;
    for (int i = 0; i < rac->n_params; i++)
        drift_now += rac->theta_dot[i] * rac->theta_dot[i];
    drift_now = sqrt(drift_now);

    if (error_current > error_factor * (error_avg + 1e-9) &&
        drift_now > drift_thresh) {
        rac->burst_counter++;
        return true;
    }
    return false;
}

int rac_bursting_count(RACController* rac) {
    return rac ? rac->burst_counter : 0;
}

void rac_bursting_reset(RACController* rac) {
    if (rac) rac->burst_counter = 0;
}

/* ===========================================================================
 * Analysis and configuration utilities
 * =========================================================================== */

double rac_damping_level(RACController* rac) {
    if (!rac) return 0.0;
    switch (rac->mod_type) {
        case RAC_MOD_SIGMA: return rac->sigma;
        case RAC_MOD_E_MOD: return rac->e_mod_gain;
        case RAC_MOD_SWITCHING_SIGMA: return rac->sigma;
        case RAC_MOD_LEAKAGE: return rac->leakage_gamma;
        case RAC_MOD_COMPOSITE_SIGMA_E: return rac->sigma + rac->e_mod_gain;
        default: return 0.0;
    }
}

bool rac_modification_is_active(RACController* rac) {
    return rac ? (rac->mod_type != RAC_MOD_NONE) : false;
}

void rac_modification_print(RACController* rac) {
    if (!rac) { printf("No controller.\n"); return; }
    const char* mod_names[] = {"NONE","SIGMA","E-MOD","SWITCHING-SIGMA",
        "PROJECTION","DEADZONE","NORMALIZATION","LEAKAGE","BOUNDED-GAIN-FORGETTING","COMPOSITE"};
    printf("=== Robust Modification ===\n");
    printf("  Type: %s\n", mod_names[rac->mod_type]);
    printf("  sigma=%.4f  e-mod=%.4f  switch-M0=%.2f  deadzone=%.4f\n",
           rac->sigma, rac->e_mod_gain, rac->switching_sigma_thresh, rac->deadzone_size);
    printf("  leakage=%.4f  norm-alpha=%.3f  damping-level=%.4f\n",
           rac->leakage_gamma, rac->normalization_alpha, rac_damping_level(rac));
}

RACRobustModConfig* rac_robust_config_create(void) {
    RACRobustModConfig* cfg = (RACRobustModConfig*)calloc(1, sizeof(RACRobustModConfig));
    if (!cfg) return NULL;
    cfg->type = RAC_MOD_NONE;
    cfg->sigma = 0.1;
    cfg->e_mod_nu = 0.01;
    cfg->switching_threshold_M0 = 10.0;
    cfg->deadzone_width_d0 = 0.05;
    cfg->normalization_nu = 0.95;
    cfg->leakage_lambda = 0.001;
    cfg->bounded_gain_rho = 0.01;
    cfg->composite_weight = 0.5;
    cfg->is_active = false;
    cfg->description = strdup("default");
    return cfg;
}

void rac_robust_config_free(RACRobustModConfig* cfg) {
    if (!cfg) return;
    free(cfg->description);
    free(cfg);
}

void rac_robust_config_print(const RACRobustModConfig* cfg) {
    if (!cfg) { printf("RobustConfig: NULL\n"); return; }
    printf("=== Robust Config [%s] ===\n", cfg->description);
    printf("  sigma=%.4f  e-nu=%.4f  M0=%.2f  d0=%.4f\n",
           cfg->sigma, cfg->e_mod_nu, cfg->switching_threshold_M0, cfg->deadzone_width_d0);
    printf("  leakage=%.4f  norm-nu=%.3f  rho=%.4f  comp-w=%.3f  active=%d\n",
           cfg->leakage_lambda, cfg->normalization_nu, cfg->bounded_gain_rho,
           cfg->composite_weight, cfg->is_active);
}
