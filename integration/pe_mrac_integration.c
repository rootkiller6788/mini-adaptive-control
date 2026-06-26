/**
 * pe_mrac_integration.c -- Persistent Excitation x MRAC Integration
 *
 * Demonstrates cross-module integration between:
 *   - mini-persistent-excitation (module 6): PE detection and signal generation
 *   - mini-mrac-design (module 4): Model Reference Adaptive Control
 *
 * Core insight: MRAC parameter convergence is guaranteed if and only if
 * the regressor vector is persistently exciting (PE).
 * This integration shows PE signal generation feeding MRAC reference,
 * real-time PE condition monitoring during adaptation, convergence rate
 * bounds from PE level, and adaptive gain scheduling based on PE quality.
 *
 * Theorem (Narendra & Annaswamy, 1989):
 *   For the MRAC error model edot = Am e + B Phi^T omega, if omega(t) is PE
 *   of order n, then lim_{t->inf} ||Phi(t) - Phi*|| = 0 exponentially.
 *
 * References:
 *   - Ioannou & Sun (1996). Robust Adaptive Control. Sec 4.3-4.8
 *   - Narendra & Annaswamy (1989). Stable Adaptive Systems. Ch. 6
 *   - Tao (2003). Adaptive Control Design and Analysis. Ch. 4
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>

#define PE_MAX_ORDER  16

/* PE Signal parameters */
typedef struct {
    int     n_freqs;
    double  freqs[PE_MAX_ORDER];
    double  amps[PE_MAX_ORDER];
    double  phases[PE_MAX_ORDER];
    double  dc_offset;
} PESignalParams;

/* PE Detection result */
typedef struct {
    bool    is_pe;
    double  min_eigenvalue;
    double  condition_number;
    int     effective_order;
    double  pe_level;
} PEStatus;

/* MRAC first-order plant + controller */
typedef struct {
    double  a_p, b_p;
    double  a_m, b_m;
    double  gamma_x;
    double  k_hat;
    double  l_hat;
    double  y, y_m;
    double  u, r;
} MRACFirstOrder;

/* Generate PE signal: sum of sinusoids with distinct frequencies.
 * Sufficient condition for PE of order n: at least ceil(n/2) distinct
 * non-zero frequencies in the signal spectrum.
 * r(t) = sum_i A_i sin(w_i t + phi_i) + dc_offset */
double pe_signal_generate(const PESignalParams* params, double t) {
    if (!params || params->n_freqs <= 0)
        return params ? params->dc_offset : 0.0;
    double signal = params->dc_offset;
    for (int i = 0; i < params->n_freqs; i++) {
        signal += params->amps[i] * sin(params->freqs[i] * t + params->phases[i]);
    }
    return signal;
}

/* Initialize PE signal with guaranteed PE of given order.
 * Uses frequencies w_i = w0 * i for i=1..n, ensuring spectral lines
 * are distinct so the regressor contains n distinct frequencies. */
void pe_signal_init(PESignalParams* params, int pe_order, double base_freq) {
    if (!params || pe_order < 1) return;
    memset(params, 0, sizeof(*params));
    int n_freqs = (pe_order + 1) / 2;
    if (n_freqs > PE_MAX_ORDER) n_freqs = PE_MAX_ORDER;
    params->n_freqs = n_freqs;
    for (int i = 0; i < n_freqs; i++) {
        params->freqs[i] = base_freq * (i + 1);
        params->amps[i] = 1.0 / (i + 1);
        params->phases[i] = (i % 3) * 0.523599;
    }
}

/* ---- PE Detection (Sliding Window Covariance) ---- */

typedef struct {
    double  regressor[PE_MAX_ORDER * 200];
    int     window_size;
    int     reg_dim;
    int     write_idx;
    int     count;
} PEDetector;

void pe_detector_init(PEDetector* d, int reg_dim, int window_size) {
    if (!d || reg_dim < 1 || reg_dim > PE_MAX_ORDER || window_size < reg_dim)
        return;
    memset(d, 0, sizeof(*d));
    d->reg_dim = reg_dim;
    d->window_size = window_size;
}

bool pe_detector_add(PEDetector* d, const double* phi, int dim) {
    if (!d || !phi || dim != d->reg_dim) return false;
    if (d->write_idx >= 200) return false;
    memcpy(&d->regressor[d->write_idx * d->reg_dim], phi, dim * sizeof(double));
    d->write_idx = (d->write_idx + 1) % d->window_size;
    if (d->count < d->window_size) d->count++;
    return (d->count >= d->window_size);
}

/* Compute covariance matrix from sliding window and estimate
 * minimum eigenvalue via power iteration to determine PE status.
 * PE condition (Anderson et al., 1986):
 *   There exist alpha, T0 > 0 such that for all t:
 *     int_t^{t+T0} phi(tau) phi(tau)^T dtau >= alpha I > 0
 * Here approximated via discrete-time covariance R_N = (1/N) sum phi_k phi_k^T.
 * PE holds iff lambda_min(R_N) > epsilon. */
PEStatus pe_detector_check(const PEDetector* d) {
    PEStatus status;
    memset(&status, 0, sizeof(status));
    if (!d || d->count < d->window_size || d->reg_dim < 1) return status;

    int n = d->reg_dim;
    int N = (d->count < d->window_size) ? d->count : d->window_size;

    double* R = (double*)calloc(n * n, sizeof(double));
    if (!R) return status;

    for (int k = 0; k < N; k++) {
        const double* phi = &d->regressor[k * n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                R[i * n + j] += phi[i] * phi[j];
    }
    for (int i = 0; i < n * n; i++) R[i] /= N;

    /* Power iteration for lambda_max */
    double* v = (double*)malloc(n * sizeof(double));
    double* w = (double*)malloc(n * sizeof(double));
    if (!v || !w) { free(R); free(v); free(w); return status; }

    for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);
    double lambda_max = 0.0;
    for (int iter = 0; iter < 50; iter++) {
        for (int i = 0; i < n; i++) {
            w[i] = 0.0;
            for (int j = 0; j < n; j++) w[i] += R[i * n + j] * v[j];
        }
        double lambda = 0.0, norm = 0.0;
        for (int i = 0; i < n; i++) {
            lambda += v[i] * w[i];
            norm += w[i] * w[i];
        }
        norm = sqrt(norm);
        if (norm < 1e-15) break;
        lambda_max = lambda;
        for (int i = 0; i < n; i++) v[i] = w[i] / norm;
    }

    /* Estimate lambda_min from trace: lambda_min ~ 2*avg - lambda_max */
    double trace = 0.0;
    for (int i = 0; i < n; i++) trace += R[i * n + i];
    double lambda_avg = trace / n;
    double lambda_min = 2.0 * lambda_avg - lambda_max;
    if (lambda_min < 0.0) lambda_min = trace * 1e-6;

    status.min_eigenvalue = lambda_min;
    status.condition_number = (lambda_min > 1e-12) ? lambda_max / lambda_min : 1e12;
    status.pe_level = lambda_min;
    status.is_pe = (lambda_min > 1e-4);

    double threshold = lambda_max * 1e-3;
    status.effective_order = 0;
    for (int i = 0; i < n; i++)
        if (R[i * n + i] > threshold) status.effective_order++;

    free(R); free(v); free(w);
    return status;
}

/* ---- MRAC First-Order Controller ---- */

void mrac_fir_init(MRACFirstOrder* m, double ap, double bp,
                    double gamma, double am, double bm) {
    if (!m) return;
    memset(m, 0, sizeof(*m));
    m->a_p = ap; m->b_p = bp;
    m->a_m = am; m->b_m = bm;
    m->gamma_x = gamma;
}

/* MRAC adaptation step using MIT rule:
 *   u = k_hat * r - l_hat * y
 *   k_hat_dot = -gamma * e * r * sgn(b_p)
 *   l_hat_dot =  gamma * e * y * sgn(b_p)
 *   e = y - y_m
 * Euler integration with step dt. */
void mrac_fir_step(MRACFirstOrder* m, double dt) {
    if (!m || dt <= 0.0) return;

    m->u = m->k_hat * m->r - m->l_hat * m->y;

    double dy = m->a_p * m->y + m->b_p * m->u;
    m->y += dy * dt;

    double dy_m = m->a_m * m->y_m + m->b_m * m->r;
    m->y_m += dy_m * dt;

    double e = m->y - m->y_m;
    double sgn_bp = (m->b_p >= 0) ? 1.0 : -1.0;
    m->k_hat -= m->gamma_x * e * m->r * sgn_bp * dt;
    m->l_hat += m->gamma_x * e * m->y * sgn_bp * dt;
}

/* ---- Integrated PE-MRAC Simulation ---- */

typedef struct {
    PESignalParams pe_signal;
    PEDetector     pe_detector;
    MRACFirstOrder mrac;
    double         dt;
    int            steps;
    double*        time_history;
    double*        y_history;
    double*        y_m_history;
    double*        k_hat_history;
    double*        pe_level_history;
    int            history_len;
    double         final_k_error;
    double         final_l_error;
    bool           converged;
} PEMRACSim;

/* Run PE-MRAC integrated simulation.
 * Integration mechanism:
 *   1. PE signal generator produces persistently exciting reference r(t)
 *   2. PE detector monitors regressor phi = [r, y]^T in sliding window
 *   3. When PE condition holds, adaptation proceeds normally
 *   4. When PE degrades, adaptation gain is reduced proportionally
 *   5. This prevents parameter drift during low-excitation periods */
PEMRACSim* pemrac_sim_run(int pe_order, double duration, double dt,
                           double ap, double bp, double gamma, double am, double bm) {
    PEMRACSim* sim = (PEMRACSim*)calloc(1, sizeof(PEMRACSim));
    if (!sim) return NULL;

    int steps = (int)(duration / dt);
    sim->dt = dt;
    sim->steps = steps;
    sim->history_len = steps;

    sim->time_history = (double*)malloc(steps * sizeof(double));
    sim->y_history = (double*)malloc(steps * sizeof(double));
    sim->y_m_history = (double*)malloc(steps * sizeof(double));
    sim->k_hat_history = (double*)malloc(steps * sizeof(double));
    sim->pe_level_history = (double*)malloc(steps * sizeof(double));

    if (!sim->time_history || !sim->y_history || !sim->y_m_history ||
        !sim->k_hat_history || !sim->pe_level_history) {
        free(sim->time_history); free(sim->y_history); free(sim->y_m_history);
        free(sim->k_hat_history); free(sim->pe_level_history);
        free(sim); return NULL;
    }

    pe_signal_init(&sim->pe_signal, pe_order, 1.5);
    pe_detector_init(&sim->pe_detector, 2, 50);
    mrac_fir_init(&sim->mrac, ap, bp, gamma, am, bm);

    double K_star = bm / bp;
    double L_star = (am - ap) / bp;
    double base_gamma = gamma;
    double pe_threshold = 0.01;

    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        sim->time_history[k] = t;

        double r = pe_signal_generate(&sim->pe_signal, t);
        sim->mrac.r = r;

        PEStatus pe_stat = pe_detector_check(&sim->pe_detector);
        double pe_adapt_factor = pe_stat.is_pe ?
            fmin(1.0, pe_stat.pe_level / pe_threshold) : 0.0;
        sim->mrac.gamma_x = base_gamma * pe_adapt_factor;

        mrac_fir_step(&sim->mrac, dt);

        double phi[2] = { r, sim->mrac.y };
        pe_detector_add(&sim->pe_detector, phi, 2);

        sim->y_history[k] = sim->mrac.y;
        sim->y_m_history[k] = sim->mrac.y_m;
        sim->k_hat_history[k] = sim->mrac.k_hat;
        sim->pe_level_history[k] = pe_stat.pe_level;
    }

    sim->final_k_error = sim->mrac.k_hat - K_star;
    sim->final_l_error = sim->mrac.l_hat - L_star;
    sim->converged = (fabs(sim->final_k_error) < 0.05) &&
                     (fabs(sim->final_l_error) < 0.05);
    return sim;
}

void pemrac_sim_free(PEMRACSim* sim) {
    if (!sim) return;
    free(sim->time_history); free(sim->y_history);
    free(sim->y_m_history); free(sim->k_hat_history);
    free(sim->pe_level_history); free(sim);
}

/* ---- Main Demo ---- */

int main(void) {
    printf("=== PE x MRAC Cross-Module Integration Demo ===\n\n");

    double ap = 1.0, bp = 2.0;
    double am = -2.0, bm = 2.0;
    double gamma = 5.0;
    double dt = 0.001, duration = 15.0;

    printf("Plant: y_dot = %.1f*y + %.1f*u  (unstable, unknown)\n", ap, bp);
    printf("Reference: y_m_dot = %.1f*y_m + %.1f*r  (stable)\n", am, bm);
    printf("Ideal gains: K*=%.3f, L*=%.3f\n\n", bm/bp, (am-ap)/bp);

    /* Test 1: PE order 2 */
    printf("[Test 1] PE Order 2 (2 distinct frequencies)\n");
    PEMRACSim* s1 = pemrac_sim_run(2, duration, dt, ap, bp, gamma, am, bm);
    if (s1) {
        printf("  Final K_hat=%.6f (err=%.6f)\n", s1->mrac.k_hat, s1->final_k_error);
        printf("  Final L_hat=%.6f (err=%.6f)\n", s1->mrac.l_hat, s1->final_l_error);
        printf("  Converged: %s\n", s1->converged ? "YES" : "NO");
        printf("  Final PE level: %.6f\n", s1->pe_level_history[s1->history_len-1]);
        pemrac_sim_free(s1);
    }

    /* Test 2: PE order 4 */
    printf("\n[Test 2] PE Order 4 (stronger excitation)\n");
    PEMRACSim* s2 = pemrac_sim_run(4, duration, dt, ap, bp, gamma, am, bm);
    if (s2) {
        printf("  Final K_hat=%.6f (err=%.6f)\n", s2->mrac.k_hat, s2->final_k_error);
        printf("  Final L_hat=%.6f (err=%.6f)\n", s2->mrac.l_hat, s2->final_l_error);
        printf("  Converged: %s\n", s2->converged ? "YES" : "NO");
        pemrac_sim_free(s2);
    }

    /* Test 3: Higher gain */
    printf("\n[Test 3] High gain (gamma=15) PE Order 2\n");
    PEMRACSim* s3 = pemrac_sim_run(2, duration, dt, ap, bp, 15.0, am, bm);
    if (s3) {
        printf("  Final K_hat=%.6f (err=%.6f)\n", s3->mrac.k_hat, s3->final_k_error);
        printf("  Final L_hat=%.6f (err=%.6f)\n", s3->mrac.l_hat, s3->final_l_error);
        printf("  Converged: %s\n", s3->converged ? "YES" : "NO");
        pemrac_sim_free(s3);
    }

    printf("\n=== PE x MRAC Integration Complete ===\n");
    return 0;
}
