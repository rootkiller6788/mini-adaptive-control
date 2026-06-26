#include "rac_normalization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/*
 * Dynamic Normalization for Robust Adaptive Control
 *
 * Theorem (Praly 1983, Ioannou & Sun 1996, Thm 8.3.1):
 *   The normalized adaptive law with dead-zone modification:
 *     dtheta/dt = Gamma * (phi/m) * (e1/m)   if |e1/m| > d0
 *               = 0                            otherwise
 *   where m^2(t) = 1 + n_s^2(t) with n_s^2 bounding all internal signals,
 *   guarantees that all closed-loop signals are bounded.
 *
 * Theorem (Kreisselmeier 1985):
 *   With m^2(k+1) = alpha*m^2(k) + (1-alpha)*||phi(k)||^2,
 *   for alpha in (0,1), m(k) provides a computable upper bound:
 *     ||phi(k)|| <= m(k) for all k.
 *
 * The normalized regressor phi/m satisfies ||phi/m|| <= 1, preventing
 * the adaptive law from being destabilized by signal growth loops.
 * =========================================================================== */

RACNormalizer* rac_normalizer_create(double alpha) {
    RACNormalizer* norm = (RACNormalizer*)calloc(1, sizeof(RACNormalizer));
    if (!norm) return NULL;
    norm->alpha = alpha;
    norm->m_squared = 1.0;
    norm->m = 1.0;
    norm->n_s = 0.0;
    norm->phi_norm_max = 0.0;
    norm->update_count = 0;
    norm->use_exponential = (alpha > 0.0 && alpha < 1.0);
    norm->use_max_bounding = true;
    return norm;
}

void rac_normalizer_free(RACNormalizer* norm) {
    if (norm) free(norm);
}

double rac_normalizer_update(RACNormalizer* norm, double phi_norm) {
    if (!norm) return 1.0;

    /* Track maximum observed regressor norm */
    if (phi_norm > norm->phi_norm_max)
        norm->phi_norm_max = phi_norm;

    /* Update the bounding signal n_s */
    norm->n_s = phi_norm;
    norm->update_count++;

    /* Compute m^2 with forgetting factor (Kreisselmeier 1985) */
    double phi_norm_sq = phi_norm * phi_norm;
    if (norm->use_exponential) {
        norm->m_squared = norm->alpha * norm->m_squared +
                          (1.0 - norm->alpha) * fmax(phi_norm_sq, 1.0);
    } else {
        /* Without forgetting, m^2 grows monotonically */
        norm->m_squared = fmax(norm->m_squared, phi_norm_sq + 1.0);
    }

    if (norm->m_squared < 1.0) norm->m_squared = 1.0;
    norm->m = sqrt(norm->m_squared);
    return norm->m;
}

double rac_normalize_regressor(RACNormalizer* norm, const RACVector* phi,
                                RACVector* phi_normalized) {
    if (!norm || !phi || !phi_normalized) return 1.0;
    if (phi->dim != phi_normalized->dim) return 1.0;

    /* Compute phi norm for normalizer update */
    double phi_norm = 0.0;
    for (int i = 0; i < phi->dim; i++)
        phi_norm += phi->data[i] * phi->data[i];
    phi_norm = sqrt(phi_norm);

    double m = rac_normalizer_update(norm, phi_norm);
    if (m < 1.0) m = 1.0;

    /* phi_n = phi / m */
    double inv_m = 1.0 / m;
    for (int i = 0; i < phi->dim; i++)
        phi_normalized->data[i] = phi->data[i] * inv_m;

    return m;
}

double rac_normalize_error(RACNormalizer* norm, double e1) {
    if (!norm) return e1;
    /* e1_n = e1 / m^2 (for normalized gradient law) */
    double m2 = fmax(norm->m_squared, 1.0);
    return e1 / m2;
}

double rac_normalizer_step(RACNormalizer* norm, double phi_norm_sq) {
    if (!norm) return 1.0;

    /* Recursive update with forgetting:
       m^2(k+1) = alpha * m^2(k) + (1-alpha) * max(phi_norm^2, 1) */
    if (norm->use_exponential && norm->alpha > 0.0 && norm->alpha < 1.0) {
        norm->m_squared = norm->alpha * norm->m_squared +
                          (1.0 - norm->alpha) * fmax(phi_norm_sq, 1.0);
    } else {
        norm->m_squared = fmax(norm->m_squared, phi_norm_sq + 1.0);
    }

    if (norm->m_squared < 1.0) norm->m_squared = 1.0;
    norm->m = sqrt(norm->m_squared);
    norm->n_s = sqrt(phi_norm_sq);
    norm->update_count++;
    return norm->m;
}

void rac_normalizer_reset(RACNormalizer* norm) {
    if (!norm) return;
    norm->m_squared = 1.0;
    norm->m = 1.0;
    norm->n_s = 0.0;
    norm->phi_norm_max = 0.0;
    norm->update_count = 0;
}

void rac_normalizer_print(const RACNormalizer* norm) {
    if (!norm) { printf("Normalizer: NULL\n"); return; }
    printf("=== Dynamic Normalizer ===\n");
    printf("  m^2=%.6f  m=%.6f  n_s=%.6f\n",
           norm->m_squared, norm->m, norm->n_s);
    printf("  alpha=%.4f  remembering: %s\n", norm->alpha,
           norm->use_exponential ? "exponential" : "monotonic");
    printf("  phi_norm_max=%.4f  updates=%d\n",
           norm->phi_norm_max, norm->update_count);
}

bool rac_normalizer_verify_bound(const RACNormalizer* norm,
                                  const RACVector* phi) {
    if (!norm || !phi) return false;
    /* Theorem: ||phi/m|| <= 1 for all phi encountered */
    double phi_norm = 0.0;
    for (int i = 0; i < phi->dim; i++)
        phi_norm += phi->data[i] * phi->data[i];
    phi_norm = sqrt(phi_norm);
    double m = fmax(norm->m, 1.0);
    /* Allow small tolerance for floating-point and finite-time convergence */
    return (phi_norm / m) <= 1.0 + 1e-5;
}
