#ifndef RAC_NORMALIZATION_H
#define RAC_NORMALIZATION_H

#include "rac_core.h"

/*
 * Dynamic Normalization for Robust Adaptive Control (L5)
 *
 * Normalization bounds the regressor vector in adaptive laws to prevent
 * instability from signal growth. The key idea: replace phi with phi/m
 * where m(t) is a normalizing signal that bounds the growth of all
 * internal signals.
 *
 * Theorem (Normalized Gradient, Praly 1983):
 *   With m^2 = 1 + n_s^2 where n_s bounds ||phi||, the normalized
 *   regressor phi/m satisfies ||phi/m|| <= 1 for all t.
 *   The adaptive law with dead-zone and normalization guarantees
 *   boundedness of all signals.
 *
 * Theorem (Kreisselmeier 1985):
 *   Adding a forgetting factor alpha in (0, 1) to the normalization:
 *     m^2(t+1) = alpha * m^2(t) + (1-alpha) * max(||phi||^2, 1)
 *   provides a computable bound on signal growth.
 *
 * Ref: Ioannou & Sun (1996), Section 8.3
 */

/* L3: Normalization signal state */
typedef struct {
    double m_squared;              /* Current m^2 value */
    double m;                      /* sqrt(m_squared) */
    double alpha;                  /* Forgetting factor in [0, 1) */
    double n_s;                    /* Signal bound estimate */
    double phi_norm_max;           /* ||phi||_max observed */
    int update_count;             /* Number of updates performed */
    bool use_exponential;          /* Use exponential forgetting */
    bool use_max_bounding;         /* Use max(||phi||, 1) bounding */
} RACNormalizer;

/* L5: Create a normalizer with specified forgetting factor.
 *     alpha = 0: no forgetting, m grows monotonically
 *     alpha in (0,1): exponential forgetting, recommended 0.95-0.99 */
RACNormalizer* rac_normalizer_create(double alpha);
void rac_normalizer_free(RACNormalizer* norm);

/* L5: Update the normalizing signal based on current regressor norm.
 *     Called at each adaptation step before the parameter update.
 *     Returns the normalization factor m(t). */
double rac_normalizer_update(RACNormalizer* norm, double phi_norm);

/* L5: Normalize the regressor vector: phi_n = phi / m.
 *     Returns the normalization factor used (m), or 1.0 if m < 1. */
double rac_normalize_regressor(RACNormalizer* norm, const RACVector* phi,
                                RACVector* phi_normalized);

/* L5: Normalize the tracking error: e1_n = e1 / m^2.
 *     For use with normalized gradient law: dtheta/dt = Gamma * phi * e1 / m^2 */
double rac_normalize_error(RACNormalizer* norm, double e1);

/* L5: Compute the normalizing signal with forgetting:
 *     m^2(k+1) = alpha * m^2(k) + (1-alpha) * ||phi(k)||^2
 *     with floor m^2 >= 1. */
double rac_normalizer_step(RACNormalizer* norm, double phi_norm_sq);

/* L5: Reset the normalizer to initial state */
void rac_normalizer_reset(RACNormalizer* norm);

/* L5: Print normalizer state */
void rac_normalizer_print(const RACNormalizer* norm);

/* L4: Verify normalization property: ||phi/m|| <= 1
 *     Returns true if property holds. */
bool rac_normalizer_verify_bound(const RACNormalizer* norm,
                                  const RACVector* phi);

#endif /* RAC_NORMALIZATION_H */
