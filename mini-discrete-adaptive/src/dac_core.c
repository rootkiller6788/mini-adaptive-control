#include "dac_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * Internal Math Helpers
 * ============================================================================ */

#define DAC_PI 3.14159265358979323846

static double dac_max(double a, double b) { return a > b ? a : b; }
static double dac_min(double a, double b) { return a < b ? a : b; }
static double dac_abs(double x) { return x < 0 ? -x : x; }

/* Householder transformation for QR decomposition */
static double dac_householder(double* v, int n) {
    double norm = 0.0, beta, sigma;
    for (int i = 0; i < n; i++) norm += v[i] * v[i];
    norm = sqrt(norm);
    if (norm < DAC_EPS) return 0.0;
    sigma = (v[0] > 0) ? -norm : norm;
    v[0] -= sigma;
    beta = 1.0 / (sigma * v[0]);
    return beta;
}

/* ============================================================================
 * State-Space Implementation
 * ============================================================================ */

DACStateSpace* dac_ss_create(int n, int m, int p) {
    DACStateSpace* ss = (DACStateSpace*)calloc(1, sizeof(DACStateSpace));
    if (!ss) return NULL;
    ss->n_states = n;
    ss->n_inputs = m;
    ss->n_outputs = p;
    ss->A = (double*)calloc(n * n, sizeof(double));
    ss->B = (double*)calloc(n * m, sizeof(double));
    ss->C = (double*)calloc(p * n, sizeof(double));
    ss->x = (double*)calloc(n, sizeof(double));
    ss->y = (double*)calloc(p, sizeof(double));
    return ss;
}

void dac_ss_free(DACStateSpace* ss) {
    if (!ss) return;
    free(ss->A); free(ss->B); free(ss->C);
    free(ss->x); free(ss->y);
    free(ss);
}

void dac_ss_set_A(DACStateSpace* ss, const double* A_data) {
    if (!ss || !A_data) return;
    int n = ss->n_states;
    memcpy(ss->A, A_data, n * n * sizeof(double));
}

void dac_ss_set_B(DACStateSpace* ss, const double* B_data) {
    if (!ss || !B_data) return;
    int n = ss->n_states, m = ss->n_inputs;
    memcpy(ss->B, B_data, n * m * sizeof(double));
}

void dac_ss_set_C(DACStateSpace* ss, const double* C_data) {
    if (!ss || !C_data) return;
    int n = ss->n_states, p = ss->n_outputs;
    memcpy(ss->C, C_data, p * n * sizeof(double));
}

void dac_ss_set_x0(DACStateSpace* ss, const double* x0) {
    if (!ss || !x0) return;
    memcpy(ss->x, x0, ss->n_states * sizeof(double));
}

void dac_ss_step(DACStateSpace* ss, const double* u, double* y_out) {
    if (!ss) return;
    int n = ss->n_states, m = ss->n_inputs, p = ss->n_outputs;
    double* xn = (double*)calloc(n, sizeof(double));

    /* x_{k+1} = A x_k */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            xn[i] += ss->A[i * n + j] * ss->x[j];
        }
    }
    /* + B u_k */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            xn[i] += ss->B[i * m + j] * u[j];
        }
    }
    /* y_k = C x_k */
    for (int i = 0; i < p; i++) {
        y_out[i] = 0.0;
        for (int j = 0; j < n; j++) {
            y_out[i] += ss->C[i * n + j] * ss->x[j];
        }
    }
    memcpy(ss->x, xn, n * sizeof(double));
    memcpy(ss->y, y_out, p * sizeof(double));
    free(xn);
}

void dac_ss_simulate(DACStateSpace* ss, const double* u_matrix,
                      int N, double* y_matrix) {
    if (!ss || !u_matrix || !y_matrix) return;
    int m = ss->n_inputs, p = ss->n_outputs;
    double* u_step = (double*)calloc(m, sizeof(double));
    double* y_step = (double*)calloc(p, sizeof(double));

    for (int k = 0; k < N; k++) {
        for (int j = 0; j < m; j++)
            u_step[j] = u_matrix[k * m + j];
        dac_ss_step(ss, u_step, y_step);
        for (int j = 0; j < p; j++)
            y_matrix[k * p + j] = y_step[j];
    }
    free(u_step); free(y_step);
}

/* ============================================================================
 * QR Algorithm for Eigenvalues / Stability
 * ============================================================================ */

static void dac_qr_step(double* H, int n, int max_iter) {
    double* Q = (double*)calloc(n * n, sizeof(double));
    double* R = (double*)calloc(n * n, sizeof(double));
    double* tmp = (double*)calloc(n * n, sizeof(double));
    double* v = (double*)calloc(n, sizeof(double));

    for (int iter = 0; iter < max_iter; iter++) {
        /* QR decomposition via Householder reflections */
        memcpy(tmp, H, n * n * sizeof(double));
        memset(Q, 0, n * n * sizeof(double));
        for (int i = 0; i < n; i++) Q[i * n + i] = 1.0;

        for (int col = 0; col < n - 1; col++) {
            int len = n - col;
            for (int i = 0; i < len; i++) v[i] = tmp[(col + i) * n + col];
            double beta = dac_householder(v, len);
            if (dac_abs(beta) < DAC_EPS) continue;

            /* Apply Householder reflection: H ← (I - β v v^T) H */
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int i = 0; i < len; i++)
                    s += v[i] * tmp[(col + i) * n + j];
                s *= beta;
                for (int i = 0; i < len; i++)
                    tmp[(col + i) * n + j] -= s * v[i];
            }
            /* Accumulate Q */
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int i = 0; i < len; i++)
                    s += v[i] * Q[(col + i) * n + j];
                s *= beta;
                for (int i = 0; i < len; i++)
                    Q[(col + i) * n + j] -= s * v[i];
            }
            v[0] = 0.0;
        }

        /* R = Q^T * H (upper triangular), then H' = R * Q for next iteration */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                R[i * n + j] = 0.0;
                for (int k2 = 0; k2 < n; k2++)
                    R[i * n + j] += Q[k2 * n + i] * H[k2 * n + j];
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                H[i * n + j] = 0.0;
                for (int k2 = 0; k2 < n; k2++)
                    H[i * n + j] += R[i * n + k2] * Q[k2 * n + j];
            }
        }

        /* Check convergence of sub-diagonal */
        double sub_norm = 0.0;
        for (int i = 1; i < n; i++)
            for (int j = 0; j < i; j++)
                sub_norm += H[i * n + j] * H[i * n + j];
        if (sqrt(sub_norm) < DAC_EIGEN_TOL) break;
    }
    free(Q); free(R); free(tmp); free(v);
}

DACStability dac_ss_stability(DACStateSpace* ss) {
    if (!ss) return DAC_UNSTABLE;
    int n = ss->n_states;
    double* H = (double*)malloc(n * n * sizeof(double));
    memcpy(H, ss->A, n * n * sizeof(double));

    dac_qr_step(H, n, 200);

    double max_eigen_mag = 0.0;
    bool has_unit = false;
    /* Extract eigenvalues from diagonal (and 2×2 blocks for complex pairs) */
    int i = 0;
    while (i < n) {
        double mag;
        if (i < n - 1 && dac_abs(H[(i + 1) * n + i]) > DAC_EIGEN_TOL) {
            /* 2×2 block → complex conjugate pair */
            double a = H[i * n + i], b = H[i * n + i + 1];
            double c = H[(i + 1) * n + i], d_ = H[(i + 1) * n + i + 1];
            double trace = a + d_, det = a * d_ - b * c;
            double disc = trace * trace - 4.0 * det;
            if (disc < 0) {
                mag = sqrt(det); /* |λ| = sqrt(det) for complex pair */
            } else {
                double root1 = (trace + sqrt(disc)) / 2.0;
                double root2 = (trace - sqrt(disc)) / 2.0;
                mag = dac_max(dac_abs(root1), dac_abs(root2));
            }
            i += 2;
        } else {
            mag = dac_abs(H[i * n + i]);
            i += 1;
        }
        if (mag > max_eigen_mag) max_eigen_mag = mag;
        if (dac_abs(mag - 1.0) < 0.001) has_unit = true;
    }

    free(H);
    if (max_eigen_mag < 1.0 - DAC_EIGEN_TOL) return DAC_STABLE;
    if (has_unit && max_eigen_mag <= 1.0 + DAC_EIGEN_TOL) return DAC_MARGINAL;
    return DAC_UNSTABLE;
}

/* ============================================================================
 * Controllability & Observability
 * ============================================================================ */

static int dac_matrix_rank(const double* M, int rows, int cols) {
    /* Rank via SVD approximation: count singular values > ε */
    double* MtM = (double*)calloc(cols * cols, sizeof(double));
    for (int i = 0; i < cols; i++) {
        for (int j = 0; j < cols; j++) {
            double s = 0.0;
            for (int k2 = 0; k2 < rows; k2++)
                s += M[k2 * cols + i] * M[k2 * cols + j];
            MtM[i * cols + j] = s;
        }
    }
    /* QR on MtM to get eigenvalues */
    double* H = (double*)malloc(cols * cols * sizeof(double));
    memcpy(H, MtM, cols * cols * sizeof(double));
    dac_qr_step(H, cols, 100);

    int rank = 0;
    for (int i = 0; i < cols; i++) {
        if (dac_abs(H[i * cols + i]) > DAC_EIGEN_TOL) rank++;
    }
    free(MtM); free(H);
    return rank;
}

int dac_ss_controllability(DACStateSpace* ss) {
    if (!ss) return 0;
    int n = ss->n_states, m = ss->n_inputs;
    double* C_o = (double*)calloc(n * (n * m), sizeof(double));

    /* Build [B, AB, A²B, ..., A^{n-1}B] */
    double* AkB = (double*)calloc(n * m, sizeof(double));
    memcpy(AkB, ss->B, n * m * sizeof(double));

    for (int k2 = 0; k2 < n; k2++) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                C_o[i * (n * m) + k2 * m + j] = AkB[i * m + j];

        /* Compute A^{k+1} B = A * (A^k B) */
        double* next = (double*)calloc(n * m, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                for (int l = 0; l < n; l++)
                    next[i * m + j] += ss->A[i * n + l] * AkB[l * m + j];
        memcpy(AkB, next, n * m * sizeof(double));
        free(next);
    }

    int rank = dac_matrix_rank(C_o, n, n * m);
    free(C_o); free(AkB);
    return rank;
}

int dac_ss_observability(DACStateSpace* ss) {
    if (!ss) return 0;
    int n = ss->n_states, p = ss->n_outputs;

    /* Build [C; CA; CA²; ...; CA^{n-1}] */
    double* O_b = (double*)calloc((p * n) * n, sizeof(double));
    double* CAk = (double*)calloc(p * n, sizeof(double));
    memcpy(CAk, ss->C, p * n * sizeof(double));

    for (int k2 = 0; k2 < n; k2++) {
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O_b[(k2 * p + i) * n + j] = CAk[i * n + j];

        /* Compute C * A^{k+1} */
        double* next = (double*)calloc(p * n, sizeof(double));
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                for (int l = 0; l < n; l++)
                    next[i * n + j] += CAk[i * n + l] * ss->A[l * n + j];
        memcpy(CAk, next, p * n * sizeof(double));
        free(next);
    }

    int rank = dac_matrix_rank(O_b, p * n, n);
    free(O_b); free(CAk);
    return rank;
}

void dac_ss_print(const DACStateSpace* ss) {
    if (!ss) { printf("StateSpace: NULL\n"); return; }
    int n = ss->n_states, m = ss->n_inputs, p = ss->n_outputs;
    printf("=== State-Space Model ===\n");
    printf("States: %d, Inputs: %d, Outputs: %d\n", n, m, p);
    printf("A matrix (%dx%d):\n", n, n);
    for (int i = 0; i < n && i < 8; i++) {
        for (int j = 0; j < n && j < 8; j++)
            printf("%8.4f ", ss->A[i * n + j]);
        printf("\n");
    }
    printf("B matrix (%dx%d):\n", n, m);
    for (int i = 0; i < n && i < 8; i++) {
        for (int j = 0; j < m; j++)
            printf("%8.4f ", ss->B[i * m + j]);
        printf("\n");
    }
    printf("Current state x: ");
    for (int i = 0; i < n; i++) printf("%.4f ", ss->x[i]);
    printf("\n");
    DACStability stab = dac_ss_stability((DACStateSpace*)ss);
    printf("Stability: %s\n",
           stab == DAC_STABLE ? "Stable" :
           stab == DAC_MARGINAL ? "Marginal" : "Unstable");
}

/* ============================================================================
 * Polynomial Operations
 * ============================================================================ */

DACPolynomial dac_poly_create(int order) {
    DACPolynomial p;
    p.order = order;
    p.coeffs = (double*)calloc(order + 1, sizeof(double));
    return p;
}

void dac_poly_free(DACPolynomial* p) {
    if (!p) return;
    free(p->coeffs);
    p->coeffs = NULL;
    p->order = 0;
}

double dac_poly_eval(const DACPolynomial* p, double z) {
    if (!p || !p->coeffs) return 0.0;
    /* Horner's method: a_0 + a_1 z^{-1} + ... + a_n z^{-n} */
    double z_inv = (dac_abs(z) < DAC_EPS) ? 0.0 : 1.0 / z;
    double result = p->coeffs[p->order];
    for (int i = p->order - 1; i >= 0; i--) {
        result = result * z_inv + p->coeffs[i];
    }
    return result;
}

DACPolynomial dac_poly_mul(const DACPolynomial* a, const DACPolynomial* b) {
    int na = a->order, nb = b->order;
    DACPolynomial c = dac_poly_create(na + nb);
    for (int i = 0; i <= na; i++) {
        for (int j = 0; j <= nb; j++) {
            c.coeffs[i + j] += a->coeffs[i] * b->coeffs[j];
        }
    }
    return c;
}

DACPolynomial dac_poly_add(const DACPolynomial* a, const DACPolynomial* b) {
    int max_ord = dac_max(a->order, b->order);
    DACPolynomial c = dac_poly_create(max_ord);
    for (int i = 0; i <= a->order; i++) c.coeffs[i] += a->coeffs[i];
    for (int i = 0; i <= b->order; i++) c.coeffs[i] += b->coeffs[i];
    return c;
}

DACTransferFunction dac_tf_create(const double* num, int num_order,
                                   const double* den, int den_order,
                                   int delay) {
    DACTransferFunction tf;
    tf.num = dac_poly_create(num_order);
    tf.den = dac_poly_create(den_order);
    memcpy(tf.num.coeffs, num, (num_order + 1) * sizeof(double));
    memcpy(tf.den.coeffs, den, (den_order + 1) * sizeof(double));
    tf.delay = delay;
    return tf;
}

void dac_tf_free(DACTransferFunction* tf) {
    if (!tf) return;
    dac_poly_free(&tf->num);
    dac_poly_free(&tf->den);
}

double dac_tf_freq_response(const DACTransferFunction* tf, double omega, double Ts) {
    if (!tf) return 0.0;
    /* Evaluate at z = e^{jωT_s} */
    double theta = omega * Ts;
    double num_re = 0.0, num_im = 0.0;
    double den_re = 0.0, den_im = 0.0;

    for (int i = 0; i <= tf->num.order; i++) {
        double a = tf->num.coeffs[i];
        double angle = -i * theta;
        num_re += a * cos(angle);
        num_im += a * sin(angle);
    }
    for (int i = 0; i <= tf->den.order; i++) {
        double a = tf->den.coeffs[i];
        double angle = -i * theta;
        den_re += a * cos(angle);
        den_im += a * sin(angle);
    }

    double num_mag = sqrt(num_re * num_re + num_im * num_im);
    double den_mag = sqrt(den_re * den_re + den_im * den_im);
    if (den_mag < DAC_EPS) return 1e10;
    return num_mag / den_mag;
}

bool dac_tf_is_minimum_phase(const DACTransferFunction* tf) {
    if (!tf) return false;
    /* All zeros of B(q^{-1}) inside unit circle.
     * Check via Jury's stability test on reversed polynomial. */
    int n = tf->num.order;
    if (n == 0) return true;

    double* poly = (double*)malloc((n + 1) * sizeof(double));
    /* B(z) = b_0 z^n + b_1 z^{n-1} + ... + b_n (direct from q^{-1} coeffs) */
    for (int i = 0; i <= n; i++)
        poly[i] = tf->num.coeffs[i];

    /* Jury's test for |z| < 1 */
    double* jury = (double*)malloc((n + 1) * sizeof(double));
    memcpy(jury, poly, (n + 1) * sizeof(double));
    int m = n;

    while (m > 0) {
        if (dac_abs(jury[0]) < DAC_EPS) {
            double* shifted = (double*)calloc(m, sizeof(double));
            for (int i = 1; i <= m; i++) shifted[i-1] = jury[i];
            memcpy(jury, shifted, m * sizeof(double));
            free(shifted);
            m--;
            continue;
        }
        double ratio = jury[m] / jury[0];
        if (dac_abs(ratio) >= 1.0) { free(poly); free(jury); return false; }
        for (int i = 0; i < m; i++)
            jury[i] = jury[i] - ratio * jury[m - i];
        m--;
    }

    free(poly); free(jury);
    return true;
}

/* ============================================================================
 * Adaptive Controller Implementation
 * ============================================================================ */

DACAdaptiveController* dac_controller_create(int n_params, DACStrategy strategy) {
    DACAdaptiveController* ctrl =
        (DACAdaptiveController*)calloc(1, sizeof(DACAdaptiveController));
    if (!ctrl) return NULL;

    ctrl->n_params = n_params;
    ctrl->strategy = strategy;
    ctrl->theta = (double*)calloc(n_params, sizeof(double));
    ctrl->P = (double*)calloc(n_params * n_params, sizeof(double));
    for (int i = 0; i < n_params; i++)
        ctrl->P[i * n_params + i] = 1000.0; /* High initial uncertainty */

    ctrl->estimator_type = DAC_EST_RLS;
    ctrl->robust_mod = DAC_MOD_NONE;
    ctrl->forgetting_factor = DAC_DEFAULT_FORGETTING;
    ctrl->sigma = DAC_DEFAULT_SIGMA;
    ctrl->deadzone = DAC_DEFAULT_DEADZONE;

    ctrl->history_len = DAC_MAX_HISTORY;
    ctrl->u_history = (double*)calloc(DAC_MAX_HISTORY, sizeof(double));
    ctrl->y_history = (double*)calloc(DAC_MAX_HISTORY, sizeof(double));
    ctrl->history_idx = 0;

    ctrl->controller_order = dac_max(2, n_params / 3);
    ctrl->controller_num = (double*)calloc(ctrl->controller_order + 1, sizeof(double));
    ctrl->controller_den = (double*)calloc(ctrl->controller_order + 1, sizeof(double));
    ctrl->feedforward_num = (double*)calloc(ctrl->controller_order + 1, sizeof(double));

    ctrl->ref_model = NULL;
    ctrl->state = DAC_STATE_INIT;
    ctrl->tracking_error = 0.0;
    ctrl->parameter_error = 0.0;
    ctrl->converged = false;
    ctrl->k = 0;
    ctrl->Ts = DAC_DEFAULT_TS;
    ctrl->ise = 0.0;
    ctrl->iae = 0.0;
    ctrl->parameter_drift = 0.0;

    return ctrl;
}

void dac_controller_free(DACAdaptiveController* ctrl) {
    if (!ctrl) return;
    free(ctrl->theta); free(ctrl->P);
    free(ctrl->controller_num); free(ctrl->controller_den);
    free(ctrl->feedforward_num);
    free(ctrl->u_history); free(ctrl->y_history);
    if (ctrl->ref_model) {
        dac_tf_free(&ctrl->ref_model->tf);
        free(ctrl->ref_model->xm);
        free(ctrl->ref_model->ym);
        free(ctrl->ref_model);
    }
    free(ctrl);
}

void dac_controller_set_estimator(DACAdaptiveController* ctrl,
                                   DACEstimatorType est_type) {
    if (!ctrl) return;
    ctrl->estimator_type = est_type;
}

void dac_controller_set_robust_mod(DACAdaptiveController* ctrl,
                                    DACRobustMod mod, double param) {
    if (!ctrl) return;
    ctrl->robust_mod = mod;
    if (mod == DAC_MOD_SIGMA || mod == DAC_MOD_SWITCHING_SIGMA)
        ctrl->sigma = param;
    else if (mod == DAC_MOD_DEADZONE)
        ctrl->deadzone = param;
}

void dac_controller_set_forgetting(DACAdaptiveController* ctrl, double lambda) {
    if (!ctrl) return;
    if (lambda > 1.0) lambda = 1.0;
    if (lambda < 0.8) lambda = 0.8;
    ctrl->forgetting_factor = lambda;
}

void dac_controller_set_ref_model(DACAdaptiveController* ctrl,
                                   const DACReferenceModel* ref) {
    if (!ctrl || !ref) return;
    if (ctrl->ref_model) {
        dac_tf_free(&ctrl->ref_model->tf);
        free(ctrl->ref_model->xm);
        free(ctrl->ref_model->ym);
        free(ctrl->ref_model);
    }
    ctrl->ref_model = (DACReferenceModel*)malloc(sizeof(DACReferenceModel));
    ctrl->ref_model->tf = dac_tf_create(
        ref->tf.num.coeffs, ref->tf.num.order,
        ref->tf.den.coeffs, ref->tf.den.order, ref->tf.delay);
    ctrl->ref_model->n_states = ref->n_states;
    ctrl->ref_model->settling_time = ref->settling_time;
    ctrl->ref_model->damping_ratio = ref->damping_ratio;
    ctrl->ref_model->xm = (double*)calloc(ref->n_states, sizeof(double));
    ctrl->ref_model->ym = (double*)calloc(ref->n_states, sizeof(double));
    if (ref->xm) memcpy(ctrl->ref_model->xm, ref->xm,
                        ref->n_states * sizeof(double));
}

void dac_controller_set_Ts(DACAdaptiveController* ctrl, double Ts) {
    if (!ctrl) return;
    ctrl->Ts = Ts;
}

static double dac_compute_simple_control(DACAdaptiveController* ctrl,
                                          double y, double r) {
    /* Simple proportional + feedforward control */
    double u = r * 0.5;
    (void)y;
    if (ctrl->n_params >= 2) {
        u = ctrl->theta[0] * r - ctrl->theta[1] * y;
    }
    return u;
}

static double dac_compute_mrac_gradient(DACAdaptiveController* ctrl,
                                         double y, double r) {
    if (!ctrl->ref_model) return r;
    double u = 0.0;
    int np = ctrl->n_params;
    /* Direct MRAC: u = θ_r r + θ_y y + Σ θ_{u,i} u(k-i) */
    u = ctrl->theta[0] * r;
    if (np > 1) u += ctrl->theta[1] * y;
    for (int i = 2; i < np && i - 2 < ctrl->history_len; i++) {
        double u_hist = (ctrl->history_idx >= i - 1) ?
            ctrl->u_history[(ctrl->history_idx - (i - 1) + DAC_MAX_HISTORY) % DAC_MAX_HISTORY] : 0.0;
        u += ctrl->theta[i] * u_hist;
    }
    return u;
}

double dac_controller_compute(DACAdaptiveController* ctrl, double y, double r) {
    if (!ctrl) return 0.0;
    switch (ctrl->strategy) {
        case DAC_STR_DIRECT:
        case DAC_STR_INDIRECT:
            return dac_compute_simple_control(ctrl, y, r);
        case DAC_MRAC_GRADIENT:
        case DAC_MRAC_SPR_LYAPUNOV:
            return dac_compute_mrac_gradient(ctrl, y, r);
        default:
            return dac_compute_simple_control(ctrl, y, r);
    }
}

void dac_controller_update(DACAdaptiveController* ctrl, double y, double u) {
    if (!ctrl) return;
    int np = ctrl->n_params;

    /* Build regression vector phi */
    double* phi = (double*)calloc(np, sizeof(double));
    phi[0] = y;
    if (np > 1) phi[1] = u;

    /* RLS update */
    double lambda = ctrl->forgetting_factor;
    double* Pphi = (double*)calloc(np, sizeof(double));
    for (int i = 0; i < np; i++)
        for (int j = 0; j < np; j++)
            Pphi[i] += ctrl->P[i * np + j] * phi[j];

    double den = lambda;
    for (int i = 0; i < np; i++)
        den += phi[i] * Pphi[i];
    if (den < DAC_EPS) den = DAC_EPS;

    double e = y;
    for (int i = 0; i < np && i < 2; i++)
        e -= phi[i] * ctrl->theta[i];

    for (int i = 0; i < np; i++)
        ctrl->theta[i] += (e / den) * Pphi[i];

    for (int i = 0; i < np; i++)
        for (int j = 0; j < np; j++)
            ctrl->P[i * np + j] = (ctrl->P[i * np + j] -
                Pphi[i] * Pphi[j] / den) / lambda;

    /* Robust modifications */
    if (ctrl->robust_mod == DAC_MOD_SIGMA) {
        for (int i = 0; i < np; i++)
            ctrl->theta[i] -= ctrl->sigma * ctrl->theta[i];
    } else if (ctrl->robust_mod == DAC_MOD_DEADZONE &&
               dac_abs(e) <= ctrl->deadzone) {
        /* No update within dead zone (already applied above, but reset) */
        /* (RLS update already done; dead zone is pre-check in practice) */
    }

    /* Store history */
    if (ctrl->history_idx < DAC_MAX_HISTORY) {
        ctrl->y_history[ctrl->history_idx] = y;
        ctrl->u_history[ctrl->history_idx] = u;
        ctrl->history_idx++;
    } else {
        memmove(ctrl->y_history, ctrl->y_history + 1,
                (DAC_MAX_HISTORY - 1) * sizeof(double));
        memmove(ctrl->u_history, ctrl->u_history + 1,
                (DAC_MAX_HISTORY - 1) * sizeof(double));
        ctrl->y_history[DAC_MAX_HISTORY - 1] = y;
        ctrl->u_history[DAC_MAX_HISTORY - 1] = u;
    }

    ctrl->tracking_error = e;
    ctrl->ise += e * e;
    ctrl->iae += dac_abs(e);
    ctrl->k++;

    /* State classification */
    if (ctrl->k < 50) ctrl->state = DAC_STATE_TUNING;
    else if (dac_abs(e) < ctrl->deadzone * 2) ctrl->state = DAC_STATE_CONVERGED;
    else ctrl->state = DAC_STATE_TUNING;

    free(phi); free(Pphi);
}

double dac_controller_step(DACAdaptiveController* ctrl, double y, double r) {
    if (!ctrl) return 0.0;
    double u = dac_controller_compute(ctrl, y, r);

    /* Clamp control */
    if (u > 100.0) u = 100.0;
    if (u < -100.0) u = -100.0;

    dac_controller_update(ctrl, y, u);
    return u;
}

DACPersistExcitation dac_check_pe(const DACAdaptiveController* ctrl) {
    if (!ctrl || ctrl->k < ctrl->n_params) return DAC_PE_NONE;

    /* Build information matrix R_N */
    int np = ctrl->n_params;
    double* R = (double*)calloc(np * np, sizeof(double));
    int samples = dac_min(ctrl->k, DAC_MAX_HISTORY);
    int start = dac_max(0, ctrl->k - samples);

    for (int t = start; t < ctrl->k; t++) {
        double yt = ctrl->y_history[t % DAC_MAX_HISTORY];
        double ut = ctrl->u_history[t % DAC_MAX_HISTORY];
        for (int i = 0; i < np && i < 2; i++) {
            for (int j = 0; j < np && j < 2; j++) {
                double vi = (i == 0) ? yt : ut;
                double vj = (j == 0) ? yt : ut;
                R[i * np + j] += vi * vj;
            }
        }
    }
    for (int i = 0; i < np; i++)
        for (int j = 0; j < np; j++)
            R[i * np + j] /= (double)samples;

    double trace = 0.0;
    for (int i = 0; i < np; i++) trace += R[i * np + i];

    if (trace < DAC_EPS || samples < np) { free(R); return DAC_PE_NONE; }

    /* Condition number estimate via power iteration */
    double* v = (double*)calloc(np, sizeof(double));
    v[0] = 1.0;
    double lambda_max = 0.0;
    for (int iter = 0; iter < 20; iter++) {
        double* nv = (double*)calloc(np, sizeof(double));
        for (int i = 0; i < np; i++)
            for (int j = 0; j < np; j++)
                nv[i] += R[i * np + j] * v[j];
        double norm = 0.0;
        for (int i = 0; i < np; i++) norm += nv[i] * nv[i];
        norm = sqrt(norm);
        if (norm < DAC_EPS) break;
        for (int i = 0; i < np; i++) v[i] = nv[i] / norm;
        lambda_max = norm;
        free(nv);
    }
    free(v); free(R);

    if (lambda_max > 1.0 / DAC_PE_THRESHOLD) return DAC_PE_STRONG;
    if (lambda_max > 0.5 / DAC_PE_THRESHOLD) return DAC_PE_MODERATE;
    if (lambda_max > 0.1 / DAC_PE_THRESHOLD) return DAC_PE_WEAK;
    return DAC_PE_NONE;
}

DACAdaptiveState dac_get_state(const DACAdaptiveController* ctrl) {
    return ctrl ? ctrl->state : DAC_STATE_INIT;
}

void dac_controller_reset(DACAdaptiveController* ctrl) {
    if (!ctrl) return;
    memset(ctrl->theta, 0, ctrl->n_params * sizeof(double));
    for (int i = 0; i < ctrl->n_params; i++)
        for (int j = 0; j < ctrl->n_params; j++)
            ctrl->P[i * ctrl->n_params + j] = (i == j) ? 1000.0 : 0.0;
    ctrl->history_idx = 0;
    ctrl->k = 0;
    ctrl->ise = 0.0; ctrl->iae = 0.0;
    ctrl->state = DAC_STATE_INIT;
    ctrl->converged = false;
}

void dac_controller_print(const DACAdaptiveController* ctrl) {
    if (!ctrl) { printf("AdaptiveController: NULL\n"); return; }
    printf("=== Adaptive Controller ===\n");
    printf("Strategy: %d, Step k=%d, Ts=%.4f\n", ctrl->strategy, ctrl->k, ctrl->Ts);
    printf("Parameters (n=%d): ", ctrl->n_params);
    for (int i = 0; i < ctrl->n_params && i < 8; i++)
        printf("%.4f ", ctrl->theta[i]);
    printf("\nTracking error: %.6f, State: %d\n",
           ctrl->tracking_error, ctrl->state);
    printf("ISE=%.4f, IAE=%.4f, λ=%.3f\n",
           ctrl->ise, ctrl->iae, ctrl->forgetting_factor);
}

/* ============================================================================
 * Ring Buffer Implementation
 * ============================================================================ */

DACRingBuffer* dac_buffer_create(int capacity) {
    DACRingBuffer* buf = (DACRingBuffer*)calloc(1, sizeof(DACRingBuffer));
    if (!buf) return NULL;
    buf->capacity = capacity;
    buf->data = (double*)calloc(capacity, sizeof(double));
    buf->head = 0;
    buf->count = 0;
    return buf;
}

void dac_buffer_free(DACRingBuffer* buf) {
    if (!buf) return;
    free(buf->data);
    free(buf);
}

void dac_buffer_push(DACRingBuffer* buf, double value) {
    if (!buf) return;
    buf->head = (buf->head + 1) % buf->capacity;
    buf->data[buf->head] = value;
    if (buf->count < buf->capacity) buf->count++;
}

double dac_buffer_get(const DACRingBuffer* buf, int idx) {
    if (!buf || idx < 0 || idx >= buf->count) return 0.0;
    int pos = (buf->head - idx + buf->capacity) % buf->capacity;
    return buf->data[pos];
}

double* dac_buffer_to_array(const DACRingBuffer* buf, int* out_count) {
    if (!buf || !out_count) return NULL;
    *out_count = buf->count;
    double* arr = (double*)malloc(buf->count * sizeof(double));
    for (int i = 0; i < buf->count; i++) {
        int pos = (buf->head - i + buf->capacity) % buf->capacity;
        arr[i] = buf->data[pos];
    }
    return arr;
}

void dac_buffer_clear(DACRingBuffer* buf) {
    if (!buf) return;
    memset(buf->data, 0, buf->capacity * sizeof(double));
    buf->head = 0;
    buf->count = 0;
}

/* ============================================================================
 * Regression Vector Implementation
 * ============================================================================ */

DACRegressionVector* dac_reg_create(int na, int nb, int delay) {
    DACRegressionVector* reg =
        (DACRegressionVector*)calloc(1, sizeof(DACRegressionVector));
    if (!reg) return NULL;
    reg->na = na;
    reg->nb = nb;
    reg->delay = delay;
    reg->phi = (double*)calloc(na + nb, sizeof(double));
    return reg;
}

void dac_reg_free(DACRegressionVector* reg) {
    if (!reg) return;
    free(reg->phi);
    free(reg);
}

void dac_reg_build(DACRegressionVector* reg,
                   const DACRingBuffer* y_buf,
                   const DACRingBuffer* u_buf) {
    if (!reg || !y_buf || !u_buf) return;
    int na = reg->na, nb = reg->nb, d = reg->delay;
    /* φ(k) = [-y(k-1), ..., -y(k-na), u(k-d), ..., u(k-d-nb+1)] */
    for (int i = 0; i < na; i++)
        reg->phi[i] = -dac_buffer_get(y_buf, i + 1);
    for (int i = 0; i < nb; i++)
        reg->phi[na + i] = dac_buffer_get(u_buf, i + d);
}
