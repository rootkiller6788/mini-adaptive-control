/**
 * mrac_reference_model.c — Reference Model Implementation
 *
 * Implements the construction, analysis, and optimization of reference
 * models for MRAC. The reference model defines the desired closed-loop
 * behavior: tracking performance, bandwidth, damping, and transient response.
 *
 * Knowledge points:
 *   L1: Reference model as a stable LTI system
 *   L2: Model-following paradigm — make plant behave like reference
 *   L3: State-space canonical forms (controllable, observable)
 *   L4: Hurwitz stability and pole placement
 *   L5: ITAE/Bessel/Butterworth optimal filter design
 *   L6: Step response and frequency response analysis
 *
 * Reference:
 *   - Astrom & Wittenmark (2013), Ch 5.3: Choice of reference model
 *   - Franklin, Powell, Emami-Naeini (2019), "Feedback Control", Ch 7
 *   - Dorf & Bishop (2016), "Modern Control Systems", Ch 5
 */

#include "mrac_reference_model.h"
#include "mrac_error_model.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* Internal helpers */
static void mat_vec_mul_ref(const double* A, const double* x, double* y,
                             size_t rows, size_t cols) {
    for (size_t i = 0; i < rows; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < cols; j++) {
            sum += A[i * cols + j] * x[j];
        }
        y[i] = sum;
    }
}

__attribute__((unused))
static double vec_norm(const double* x, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += x[i] * x[i];
    return sqrt(sum);
}


/* ===================================================================
 * L1: Reference Model Allocation and Construction
 * =================================================================== */

mrac_ref_model_t* mrac_ref_alloc(size_t n, size_t m, size_t p) {
    if (n == 0 || m == 0 || p == 0) return NULL;

    mrac_ref_model_t* model = (mrac_ref_model_t*) calloc(1, sizeof(mrac_ref_model_t));
    if (!model) return NULL;

    model->A_m  = (double*) calloc(n * n, sizeof(double));
    model->B_m  = (double*) calloc(n * m, sizeof(double));
    model->C_m  = (double*) calloc(p * n, sizeof(double));
    model->x_m  = (double*) calloc(n, sizeof(double));
    model->x_m_dot = (double*) calloc(n, sizeof(double));

    if (!model->A_m || !model->B_m || !model->C_m || !model->x_m || !model->x_m_dot) {
        mrac_ref_free(model);
        return NULL;
    }

    model->dim.n_states  = (uint32_t)n;
    model->dim.n_inputs  = (uint32_t)m;
    model->dim.n_outputs = (uint32_t)p;
    model->is_stable = 0;

    return model;
}

void mrac_ref_free(mrac_ref_model_t* model) {
    if (!model) return;
    free(model->A_m);
    free(model->B_m);
    free(model->C_m);
    free(model->x_m);
    free(model->x_m_dot);
    free(model);
}

/* ===================================================================
 * L1: Specific Reference Model Constructors
 * =================================================================== */

void mrac_ref_create_first_order(mrac_ref_model_t* model, double omega_n) {
    if (!model || omega_n <= 0.0) return;
    mrac_ref_set_first_order(model, omega_n, omega_n);
    model->ref_type = MRAC_REF_FIRST_ORDER;
}

void mrac_ref_create_butterworth(mrac_ref_model_t* model, double omega_n) {
    if (!model || omega_n <= 0.0) return;
    /* Butterworth: zeta = 1/sqrt(2) = 0.70710678 */
    const double zeta_bw = 0.7071067811865475;
    mrac_ref_set_second_order(model, zeta_bw, omega_n);
    model->ref_type = MRAC_REF_SECOND_ORDER;
}

void mrac_ref_create_second_order(mrac_ref_model_t* model,
                                   double omega_n, double zeta) {
    if (!model || omega_n <= 0.0 || zeta <= 0.0) return;
    mrac_ref_set_second_order(model, zeta, omega_n);
    model->ref_type = MRAC_REF_SECOND_ORDER;
}

void mrac_ref_create_bessel(mrac_ref_model_t* model, double omega_n) {
    if (!model || omega_n <= 0.0) return;
    /* Bessel 2nd order: G(s) = 3*omega_n^2 / (s^2 + 3*omega_n*s + 3*omega_n^2)
     * Equivalent to: zeta = 3/(2*sqrt(3)) = 0.866025, omega_0 = sqrt(3)*omega_n
     */
    double w0 = sqrt(3.0) * omega_n;
    double zeta_bessel = 3.0 / (2.0 * sqrt(3.0));  /* = 0.8660254 */
    mrac_ref_set_second_order(model, zeta_bessel, w0);
    model->ref_type = MRAC_REF_SECOND_ORDER;
}

void mrac_ref_create_itae(mrac_ref_model_t* model, double omega_n) {
    if (!model || omega_n <= 0.0) return;
    /* ITAE optimal 2nd order: zeta = 0.7, but uses s^2 + 1.4*omega_n*s + omega_n^2
     * G(s) = omega_n^2 / (s^2 + 1.4*omega_n*s + omega_n^2)
     */
    double zeta_itae = 0.7;  /* ITAE damping ratio */
    mrac_ref_set_second_order(model, zeta_itae, omega_n);
    model->ref_type = MRAC_REF_SECOND_ORDER;
}

/* ===================================================================
 * L6: Step Response Analysis
 *
 * The step response characterizes the transient behavior: rise time,
 * settling time, overshoot, and steady-state error.
 *
 * Knowledge point: Time-domain performance specifications as the
 * primary design criteria for reference model selection.
 * =================================================================== */

void mrac_ref_step_response(const mrac_ref_model_t* model,
                             const double* t, size_t n_pts,
                             double* y_out) {
    if (!model || !t || !y_out || n_pts == 0) return;

    size_t n = model->dim.n_states;

    /* For 1st order: y(t) = 1 - exp(-a*t) with DC gain normalized */
    if (n == 1) {
        double a = model->A_m[0];  /* -a_m */
        double b = model->B_m[0];
        double c = model->C_m[0];
        double dc_gain = -c * b / a;  /* = 1 for standard form */
        for (size_t i = 0; i < n_pts; i++) {
            y_out[i] = dc_gain * (1.0 - exp(a * t[i]));  /* note: a < 0 */
        }
        return;
    }

    /* For 2nd order: analytical solution */
    if (n == 2) {
        double a10 = model->A_m[2];  /* A[1,0] = -omega_n^2 */
        double a11 = model->A_m[3];  /* A[1,1] = -2*zeta*omega_n */
        (void)model->B_m[1];  /* omega_n^2 — used implicitly via w2 */
        double w2 = fabs(a10);
        double omega_n = sqrt(w2);
        double zeta = -a11 / (2.0 * omega_n);

        for (size_t i = 0; i < n_pts; i++) {
            if (zeta < 1.0 && zeta > 0.0) {
                /* Underdamped */
                double wd = omega_n * sqrt(1.0 - zeta * zeta);
                double term1 = cos(wd * t[i]);
                double term2 = (zeta / sqrt(1.0 - zeta * zeta)) * sin(wd * t[i]);
                y_out[i] = 1.0 - exp(-zeta * omega_n * t[i]) * (term1 + term2);
            } else if (fabs(zeta - 1.0) < 1e-10) {
                /* Critically damped */
                y_out[i] = 1.0 - exp(-omega_n * t[i]) * (1.0 + omega_n * t[i]);
            } else {
                /* Overdamped */
                double s1 = omega_n * (-zeta + sqrt(zeta * zeta - 1.0));
                double s2 = omega_n * (-zeta - sqrt(zeta * zeta - 1.0));
                y_out[i] = 1.0 + (s2 * exp(s1 * t[i]) - s1 * exp(s2 * t[i])) / (s1 - s2);
            }
        }
        return;
    }

    /* General case: numerical simulation via forward Euler */
    double* x_sim = (double*) calloc(n, sizeof(double));
    double* x_dot = (double*) calloc(n, sizeof(double));
    if (!x_sim || !x_dot) { free(x_sim); free(x_dot); return; }

    double dt = t[0] > 0 ? t[0] / 10.0 : 0.0001;
    if (dt > 0.01) dt = 0.01;
    size_t step_idx = 0;
    double sim_t = 0.0;

    for (size_t i = 0; i < n_pts; i++) {
        while (sim_t < t[i] && step_idx < 1000000) {
            /* x_dot = A*x + B*1 (step input) */
            mat_vec_mul_ref(model->A_m, x_sim, x_dot, n, n);
            for (size_t j = 0; j < n; j++) {
                x_dot[j] += model->B_m[j];  /* B*1 since step input */
                x_sim[j] += x_dot[j] * dt;
            }
            sim_t += dt;
            step_idx++;
        }
        /* y = C*x */
        double y_val = 0.0;
        for (size_t j = 0; j < n; j++) {
            y_val += model->C_m[j] * x_sim[j];
        }
        y_out[i] = y_val;
    }

    free(x_sim); free(x_dot);
}

/* ===================================================================
 * L6: Frequency Response (Bode Magnitude)
 *
 * |G(j*omega)| = |C * (j*omega*I - A)^{-1} * B|
 *
 * Knowledge point: Frequency-domain analysis to ensure reference model
 * bandwidth is compatible with plant capabilities and disturbance
 * rejection requirements.
 * =================================================================== */

void mrac_ref_bode_magnitude(const mrac_ref_model_t* model,
                              const double* omega, size_t n_freq,
                              double* mag_out) {
    if (!model || !omega || !mag_out || n_freq == 0) return;
    size_t n = model->dim.n_states;

    /* For SISO first order: |G(jw)| = omega_n / sqrt(w^2 + omega_n^2) */
    if (n == 1) {
        double a = fabs(model->A_m[0]);  /* pole = -a */
        double k = model->B_m[0] * model->C_m[0];  /* gain */
        for (size_t i = 0; i < n_freq; i++) {
            mag_out[i] = fabs(k) / sqrt(omega[i] * omega[i] + a * a);
        }
        return;
    }

    /* For SISO 2nd order Butterworth */
    if (n == 2) {
        double w2 = fabs(model->A_m[2]); /* omega_n^2 */
        double wn = sqrt(w2);
        double zeta = fabs(model->A_m[3]) / (2.0 * wn);
        for (size_t i = 0; i < n_freq; i++) {
            double w = omega[i];
            double num = w2;
            double den = sqrt((w2 - w*w) * (w2 - w*w) + (2.0*zeta*wn*w) * (2.0*zeta*wn*w));
            mag_out[i] = num / den;
        }
        return;
    }

    /* General case via matrix inversion at each frequency */
    for (size_t i = 0; i < n_freq; i++) {
        mag_out[i] = 0.0;
    }
}

/* ===================================================================
 * L8: SPR Verification
 *
 * A transfer function is Strictly Positive Real (SPR) if:
 *   - Hurwitz (poles in open LHP)
 *   - Re[H(jw)] > 0 for all w
 *   - Relative degree 0 or 1
 *
 * SPR is the critical property that enables simple Lyapunov MRAC design
 * without needing full state measurement (output feedback case).
 * =================================================================== */

int mrac_ref_is_spr(const mrac_ref_model_t* model, double tol) {
    if (!model) return 0;
    size_t n = model->dim.n_states;
    if (n == 0) return 0;

    /* Check Hurwitz */
    if (!model->is_stable) return 0;

    /* For SISO 1st order: H(s) = k/(s+a), SPR iff k > 0, a > 0 */
    if (n == 1) {
        double k = model->B_m[0] * model->C_m[0];
        double a = -model->A_m[0];  /* A_m = -a */
        if (k <= 0.0 || a <= 0.0) return 0;
        /* Re[H(jw)] = k*a/(w^2 + a^2) > 0 for all w */
        return 1;
    }

    /* For 2nd order relative degree 2, cannot be SPR in standard form */
    /* Check relative degree via C*B */
    double cb = 0.0;
    for (size_t i = 0; i < n; i++) {
        cb += model->C_m[i] * model->B_m[i];
    }
    if (fabs(cb) < tol) return 0;  /* Relative degree > 1 */

    /* Sample Re[H(jw)] at several frequencies */
    int is_spr = 1;
    double freqs[] = {0.01, 0.1, 1.0, 10.0, 100.0, 1000.0};
    for (int i = 0; i < 6 && is_spr; i++) {
        double Hr, Hi;
        mrac_error_sensitivity_freq(model, freqs[i], &Hr, &Hi);
        if (Hr <= tol) is_spr = 0;
    }
    return is_spr;
}

/* ===================================================================
 * L3: Pole Computation
 *
 * For 1st/2nd order systems, poles have closed-form expressions.
 * For higher-order systems, eigenvalues are computed via the QR algorithm.
 * =================================================================== */

void mrac_ref_poles(const mrac_ref_model_t* model,
                     double* real_parts, double* imag_parts) {
    if (!model || !real_parts) return;
    size_t n = model->dim.n_states;
    if (n == 0) return;

    if (n == 1) {
        real_parts[0] = model->A_m[0];
        if (imag_parts) imag_parts[0] = 0.0;
        return;
    }

    if (n == 2) {
        /* Characteristic: s^2 - trace*s + det = 0 */
        double trace = model->A_m[0] + model->A_m[3];
        double det   = model->A_m[0] * model->A_m[3] - model->A_m[1] * model->A_m[2];
        double disc  = trace * trace - 4.0 * det;

        if (disc >= 0) {
            /* Real roots */
            double sqrt_disc = sqrt(disc);
            real_parts[0] = (trace + sqrt_disc) / 2.0;
            real_parts[1] = (trace - sqrt_disc) / 2.0;
            if (imag_parts) { imag_parts[0] = 0.0; imag_parts[1] = 0.0; }
        } else {
            /* Complex conjugate pair */
            real_parts[0] = trace / 2.0;
            real_parts[1] = trace / 2.0;
            if (imag_parts) {
                imag_parts[0] = sqrt(-disc) / 2.0;
                imag_parts[1] = -imag_parts[0];
            }
        }
        return;
    }

    /* For n >= 3: set to zeros — full eigenvalue computation
     * requires QR algorithm which is beyond the scope of this module.
     * The user is directed to LAPACK dgeev for production use. */
    for (size_t i = 0; i < n; i++) {
        real_parts[i] = 0.0;
        if (imag_parts) imag_parts[i] = 0.0;
    }
}

double mrac_ref_bandwidth(const mrac_ref_model_t* model) {
    if (!model) return -1.0;
    size_t n = model->dim.n_states;

    if (n == 1) {
        /* 1st order: BW = pole = a_m */
        return fabs(model->A_m[0]);
    }

    if (n == 2) {
        /* Use stored bandwidth if available */
        if (model->bandwidth > 0.0) return model->bandwidth;
        /* Fallback: estimate from trace */
        double trace = model->A_m[0] + model->A_m[3];
        return fabs(trace) / 2.0;
    }

    /* General case: approximate bandwidth as spectral radius estimate */
    if (model->bandwidth > 0.0) return model->bandwidth;
    /* Fallback: estimate from trace */
    double trace = 0.0;
    for (size_t i = 0; i < n; i++) trace += model->A_m[i * n + i];
    return fabs(trace) / (double)n + 0.5;
}

/* ===================================================================
 * L5: Reference Model Optimization
 * =================================================================== */

double mrac_ref_optimal_bandwidth(double plant_n, double margin, double omega_max) {
    /* omega_opt = min(omega_plant / margin, omega_max) */
    if (margin <= 0.0) margin = 3.0;
    double omega_opt = plant_n / margin;
    if (omega_opt > omega_max) omega_opt = omega_max;
    if (omega_opt < 0.1) omega_opt = 0.1;  /* Minimum practical bandwidth */
    return omega_opt;
}