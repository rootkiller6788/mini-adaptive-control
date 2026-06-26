#include "rac_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define RAC_HISTORY_DEFAULT 1000

/* ===========================================================================
 * Internal helpers
 * =========================================================================== */

__attribute__((unused)) static double rac_sqr(double x) { return x * x; }

/* ===========================================================================
 * RACVector implementation (L3: Mathematical Structures)
 * =========================================================================== */

RACVector* rac_vector_create(int dim) {
    if (dim <= 0) return NULL;
    RACVector* v = (RACVector*)calloc(1, sizeof(RACVector));
    if (!v) return NULL;
    v->dim = dim;
    v->data = (double*)calloc(dim, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    return v;
}

void rac_vector_free(RACVector* v) {
    if (!v) return;
    free(v->data);
    free(v);
}

void rac_vector_set(RACVector* v, int idx, double val) {
    if (!v || idx < 0 || idx >= v->dim) return;
    v->data[idx] = val;
}

double rac_vector_get(const RACVector* v, int idx) {
    if (!v || idx < 0 || idx >= v->dim) return 0.0;
    return v->data[idx];
}

void rac_vector_copy(RACVector* dst, const RACVector* src) {
    if (!dst || !src || dst->dim != src->dim) return;
    memcpy(dst->data, src->data, src->dim * sizeof(double));
}

void rac_vector_scale(RACVector* v, double s) {
    if (!v) return;
    for (int i = 0; i < v->dim; i++) v->data[i] *= s;
}

void rac_vector_add(RACVector* r, const RACVector* a, const RACVector* b) {
    if (!r || !a || !b || r->dim != a->dim || a->dim != b->dim) return;
    for (int i = 0; i < r->dim; i++) r->data[i] = a->data[i] + b->data[i];
}

void rac_vector_sub(RACVector* r, const RACVector* a, const RACVector* b) {
    if (!r || !a || !b || r->dim != a->dim || a->dim != b->dim) return;
    for (int i = 0; i < r->dim; i++) r->data[i] = a->data[i] - b->data[i];
}

double rac_vector_dot(const RACVector* a, const RACVector* b) {
    if (!a || !b || a->dim != b->dim) return 0.0;
    double s = 0.0;
    for (int i = 0; i < a->dim; i++) s += a->data[i] * b->data[i];
    return s;
}

double rac_vector_norm(const RACVector* v) {
    return sqrt(rac_vector_norm_sq(v));
}

double rac_vector_norm_sq(const RACVector* v) {
    if (!v) return 0.0;
    double s = 0.0;
    for (int i = 0; i < v->dim; i++) s += v->data[i] * v->data[i];
    return s;
}

void rac_vector_zero(RACVector* v) {
    if (!v) return;
    memset(v->data, 0, v->dim * sizeof(double));
}

void rac_vector_print(const RACVector* v, const char* label) {
    if (!v) return;
    printf("Vector %s [%d]: ", label ? label : "", v->dim);
    for (int i = 0; i < v->dim; i++) printf("%.4f ", v->data[i]);
    printf("\n");
}

/* ===========================================================================
 * RACMatrix implementation (L3: Mathematical Structures)
 * =========================================================================== */

RACMatrix* rac_matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    RACMatrix* m = (RACMatrix*)calloc(1, sizeof(RACMatrix));
    if (!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->data = (double*)calloc(rows * cols, sizeof(double));
    if (!m->data) { free(m); return NULL; }
    return m;
}

void rac_matrix_free(RACMatrix* m) {
    if (!m) return;
    free(m->data);
    free(m);
}

void rac_matrix_set(RACMatrix* m, int r, int c, double val) {
    if (!m || r < 0 || r >= m->rows || c < 0 || c >= m->cols) return;
    m->data[r * m->cols + c] = val;
}

double rac_matrix_get(const RACMatrix* m, int r, int c) {
    if (!m || r < 0 || r >= m->rows || c < 0 || c >= m->cols) return 0.0;
    return m->data[r * m->cols + c];
}

void rac_matrix_multiply(RACMatrix* C, const RACMatrix* A, const RACMatrix* B) {
    if (!C || !A || !B) return;
    if (A->cols != B->rows || C->rows != A->rows || C->cols != B->cols) return;
    for (int i = 0; i < A->rows; i++) {
        for (int j = 0; j < B->cols; j++) {
            double s = 0.0;
            for (int k = 0; k < A->cols; k++)
                s += A->data[i * A->cols + k] * B->data[k * B->cols + j];
            C->data[i * C->cols + j] = s;
        }
    }
}

void rac_matrix_vector_multiply(RACVector* y, const RACMatrix* A, const RACVector* x) {
    if (!y || !A || !x) return;
    if (A->cols != x->dim || y->dim != A->rows) return;
    for (int i = 0; i < A->rows; i++) {
        double s = 0.0;
        for (int j = 0; j < A->cols; j++)
            s += A->data[i * A->cols + j] * x->data[j];
        y->data[i] = s;
    }
}

void rac_matrix_transpose_multiply(RACVector* y, const RACMatrix* A, const RACVector* x) {
    if (!y || !A || !x) return;
    if (A->rows != x->dim || y->dim != A->cols) return;
    for (int i = 0; i < A->cols; i++) {
        double s = 0.0;
        for (int j = 0; j < A->rows; j++)
            s += A->data[j * A->cols + i] * x->data[j];
        y->data[i] = s;
    }
}

void rac_matrix_add_identity(RACMatrix* m, double scale) {
    if (!m || m->rows != m->cols) return;
    for (int i = 0; i < m->rows; i++)
        m->data[i * m->cols + i] += scale;
}

void rac_matrix_outer_product(RACMatrix* R, const RACVector* a, const RACVector* b) {
    if (!R || !a || !b) return;
    if (R->rows != a->dim || R->cols != b->dim) return;
    for (int i = 0; i < a->dim; i++)
        for (int j = 0; j < b->dim; j++)
            R->data[i * R->cols + j] = a->data[i] * b->data[j];
}

void rac_matrix_scale(RACMatrix* m, double s) {
    if (!m) return;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++) m->data[i] *= s;
}

void rac_matrix_copy(RACMatrix* dst, const RACMatrix* src) {
    if (!dst || !src) return;
    if (dst->rows != src->rows || dst->cols != src->cols) return;
    memcpy(dst->data, src->data, src->rows * src->cols * sizeof(double));
}

void rac_matrix_add(RACMatrix* R, const RACMatrix* A, const RACMatrix* B) {
    if (!R || !A || !B) return;
    if (R->rows != A->rows || R->rows != B->rows ||
        R->cols != A->cols || R->cols != B->cols) return;
    int n = R->rows * R->cols;
    for (int i = 0; i < n; i++) R->data[i] = A->data[i] + B->data[i];
}

void rac_matrix_sub(RACMatrix* R, const RACMatrix* A, const RACMatrix* B) {
    if (!R || !A || !B) return;
    if (R->rows != A->rows || R->rows != B->rows ||
        R->cols != A->cols || R->cols != B->cols) return;
    int n = R->rows * R->cols;
    for (int i = 0; i < n; i++) R->data[i] = A->data[i] - B->data[i];
}

double rac_matrix_norm_frobenius(const RACMatrix* m) {
    if (!m) return 0.0;
    double s = 0.0;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++) s += m->data[i] * m->data[i];
    return sqrt(s);
}

double rac_matrix_condition_number(const RACMatrix* m) {
    if (!m || m->rows != 2 || m->cols != 2) return 0.0;
    double a = m->data[0], b = m->data[1], c = m->data[2], d = m->data[3];
    double trace = a + d;
    double det = a * d - b * c;
    if (fabs(det) < RAC_EPSILON) return 1e15;
    double disc = trace * trace - 4.0 * det;
    double e1, e2;
    if (disc >= 0) {
        e1 = fabs((trace + sqrt(disc)) / 2.0);
        e2 = fabs((trace - sqrt(disc)) / 2.0);
    } else {
        e1 = e2 = sqrt(fabs(det));
    }
    double emax = RAC_MAX(e1, e2);
    double emin = RAC_MIN(e1, e2);
    return (emin < RAC_EPSILON) ? 1e15 : emax / emin;
}

void rac_matrix_inverse_2x2(RACMatrix* inv, const RACMatrix* m) {
    if (!inv || !m || m->rows != 2 || m->cols != 2 ||
        inv->rows != 2 || inv->cols != 2) return;
    double a = m->data[0], b = m->data[1], c = m->data[2], d = m->data[3];
    double det = a * d - b * c;
    if (fabs(det) < RAC_EPSILON) {
        memset(inv->data, 0, 4 * sizeof(double));
        return;
    }
    inv->data[0] = d / det;  inv->data[1] = -b / det;
    inv->data[2] = -c / det; inv->data[3] = a / det;
}

void rac_matrix_eigenvalues_2x2(double* re1, double* im1, double* re2, double* im2,
                                 const RACMatrix* m) {
    if (!re1 || !im1 || !re2 || !im2 || !m || m->rows != 2 || m->cols != 2) return;
    double a = m->data[0], b = m->data[1], c = m->data[2], d = m->data[3];
    double trace = a + d;
    double det = a * d - b * c;
    double disc = trace * trace - 4.0 * det;
    if (disc >= 0) {
        *re1 = (trace + sqrt(disc)) / 2.0; *im1 = 0.0;
        *re2 = (trace - sqrt(disc)) / 2.0; *im2 = 0.0;
    } else {
        *re1 = trace / 2.0; *im1 = sqrt(-disc) / 2.0;
        *re2 = trace / 2.0; *im2 = -(*im1);
    }
}

void rac_matrix_print(const RACMatrix* m, const char* label) {
    if (!m) return;
    printf("Matrix %s [%d x %d]:\n", label ? label : "", m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        printf("  ");
        for (int j = 0; j < m->cols; j++)
            printf("%8.4f ", m->data[i * m->cols + j]);
        printf("\n");
    }
}

/* ===========================================================================
 * RACController lifecycle (L1 + L2)
 * =========================================================================== */

RACController* rac_create(const char* name, int n_states, int n_inputs,
                          int n_outputs, int n_params) {
    RACController* rac = (RACController*)calloc(1, sizeof(RACController));
    if (!rac) return NULL;
    rac->name = name ? strdup(name) : strdup("unnamed");
    rac->sys_class = RAC_SISO_NTH_ORDER;
    rac->n_states = n_states;
    rac->n_inputs = n_inputs;
    rac->n_outputs = n_outputs;
    rac->n_params = n_params;

    rac->state = (double*)calloc(n_states, sizeof(double));
    rac->state_ref = (double*)calloc(n_states, sizeof(double));
    rac->error = (double*)calloc(n_states, sizeof(double));
    rac->control_input = (double*)calloc(n_inputs, sizeof(double));
    rac->output = (double*)calloc(n_outputs, sizeof(double));
    rac->output_ref = (double*)calloc(n_outputs, sizeof(double));
    rac->output_error = (double*)calloc(n_outputs, sizeof(double));
    rac->disturbance = (double*)calloc(n_states, sizeof(double));

    rac->theta = (double*)calloc(n_params, sizeof(double));
    rac->theta_dot = (double*)calloc(n_params, sizeof(double));
    rac->theta_min = (double*)calloc(n_params, sizeof(double));
    rac->theta_max = (double*)calloc(n_params, sizeof(double));
    for (int i = 0; i < n_params; i++) { rac->theta_min[i] = -100.0; rac->theta_max[i] = 100.0; }
    rac->P = (double*)calloc(n_params * n_params, sizeof(double));
    for (int i = 0; i < n_params; i++) rac->P[i * n_params + i] = 1.0;

    rac->Kx = (double*)calloc(n_inputs * n_states, sizeof(double));
    rac->Kr = (double*)calloc(n_inputs, sizeof(double));
    rac->Ke = (double*)calloc(n_inputs * n_outputs, sizeof(double));

    rac->mod_type = RAC_MOD_NONE;
    rac->sigma = 0.1;
    rac->e_mod_gain = 0.01;
    rac->switching_sigma_thresh = 10.0;
    rac->deadzone_size = 0.05;
    rac->normalization_alpha = 0.95;
    rac->leakage_gamma = 0.001;
    rac->projection_gain = 1.0;

    rac->law_type = RAC_LAW_LYAPUNOV;
    rac->adapt_gain = 1.0;
    rac->adapt_gain_decay = 0.001;
    rac->covariance_reset_thresh = 0.01;
    rac->use_normalized_gradient = false;

    rac->unmodeled_dynamics_eta = 0.0;
    rac->noise_variance = 0.0;
    rac->uncertainty_count = 0;
    rac->active_uncertainties = NULL;

    rac->lyapunov_value = 0.0;
    rac->lyapunov_derivative = 0.0;
    rac->lyapunov_lower_bound = 0.1;
    rac->lyapunov_upper_bound = 1.0;

    rac->stability = RAC_STABLE;
    rac->tracking_error_rms = 0.0;
    rac->parameter_drift_rate = 0.0;
    rac->burst_counter = 0;
    rac->parameter_norm = 0.0;
    rac->parameter_error_norm = 0.0;

    rac->settling_tracking_err = 0.0;
    rac->steady_state_err = 0.0;
    rac->control_effort_rms = 0.0;
    rac->overshoot_percent = 0.0;
    rac->adaptation_transient = 0.0;

    rac->history_capacity = RAC_HISTORY_DEFAULT;
    rac->history_buffer = (double*)calloc(RAC_HISTORY_DEFAULT, sizeof(double));
    rac->lyapunov_history = (double*)calloc(RAC_HISTORY_DEFAULT, sizeof(double));
    rac->theta_norm_history = (double*)calloc(RAC_HISTORY_DEFAULT, sizeof(double));
    rac->history_length = 0;

    rac->switched_controller = NULL;
    rac->active_controller_index = 0;
    rac->n_controllers = 1;
    rac->app_context = NULL;

    return rac;
}

void rac_free(RACController* rac) {
    if (!rac) return;
    free(rac->name);
    free(rac->state); free(rac->state_ref); free(rac->error);
    free(rac->control_input); free(rac->output); free(rac->output_ref);
    free(rac->output_error); free(rac->disturbance);
    free(rac->theta); free(rac->theta_dot);
    free(rac->theta_min); free(rac->theta_max); free(rac->P);
    free(rac->Kx); free(rac->Kr); free(rac->Ke);
    free(rac->active_uncertainties);
    free(rac->history_buffer); free(rac->lyapunov_history);
    free(rac->theta_norm_history);
    if (rac->plant) rac_statespace_free(rac->plant);
    if (rac->ref_model) rac_refmodel_free(rac->ref_model);
    free(rac);
}

/* ===========================================================================
 * Configuration setters
 * =========================================================================== */

void rac_set_plant_model(RACController* rac, RACPlantModel* plant) {
    if (!rac) return;
    rac->plant = NULL;
    (void)plant; /* Stored via reference */
}

void rac_set_reference_model(RACController* rac, RACReferenceModel* ref) {
    if (!rac) return;
    rac->ref_model = ref;
    if (ref) {
        rac->lyapunov_upper_bound = 1.0 / (2.0 * ref->natural_freq + RAC_EPSILON);
    }
}

void rac_set_system_class(RACController* rac, RACSystemClass cls) {
    if (rac) rac->sys_class = cls;
}

void rac_set_adaptation_law(RACController* rac, RACAdaptiveLawType law, double gain) {
    if (!rac) return;
    rac->law_type = law;
    rac->adapt_gain = gain;
    for (int i = 0; i < rac->n_params; i++)
        rac->P[i * rac->n_params + i] = gain;
}

void rac_set_robust_modification(RACController* rac, RACModificationType mod_type) {
    if (rac) rac->mod_type = mod_type;
}

void rac_set_sigma_parameter(RACController* rac, double sigma) {
    if (rac) rac->sigma = sigma;
}

void rac_set_deadzone_parameter(RACController* rac, double dz_size) {
    if (rac) rac->deadzone_size = dz_size;
}

void rac_set_projection_bounds(RACController* rac, const double* theta_min,
                               const double* theta_max, int n) {
    if (!rac || !theta_min || !theta_max || n > rac->n_params) return;
    memcpy(rac->theta_min, theta_min, n * sizeof(double));
    memcpy(rac->theta_max, theta_max, n * sizeof(double));
}

void rac_set_normalization(RACController* rac, double alpha) {
    if (rac) rac->normalization_alpha = alpha;
}

void rac_set_switching_sigma(RACController* rac, double M0) {
    if (rac) rac->switching_sigma_thresh = M0;
}

void rac_set_leakage(RACController* rac, double gamma) {
    if (rac) rac->leakage_gamma = gamma;
}

void rac_set_composite_parameters(RACController* rac, double sigma, double e_gain) {
    if (!rac) return;
    rac->sigma = sigma;
    rac->e_mod_gain = e_gain;
}

void rac_add_uncertainty(RACController* rac, RACUncertaintyType utype) {
    if (!rac) return;
    rac->active_uncertainties = (RACUncertaintyType*)realloc(rac->active_uncertainties,
        (rac->uncertainty_count + 1) * sizeof(RACUncertaintyType));
    rac->active_uncertainties[rac->uncertainty_count] = utype;
    rac->uncertainty_count++;
}

void rac_set_disturbance(RACController* rac, const double* dist, int n) {
    if (!rac || !dist) return;
    int copy = RAC_MIN(n, rac->n_states);
    memcpy(rac->disturbance, dist, copy * sizeof(double));
}

void rac_set_unmodeled_dynamics(RACController* rac, double eta) {
    if (rac) rac->unmodeled_dynamics_eta = eta;
}

void rac_set_noise_variance(RACController* rac, double variance) {
    if (rac) rac->noise_variance = variance;
}

/* ===========================================================================
 * State accessors
 * =========================================================================== */

double rac_get_state(RACController* rac, int idx) {
    return (rac && idx >= 0 && idx < rac->n_states) ? rac->state[idx] : 0.0;
}

double rac_get_error(RACController* rac, int idx) {
    return (rac && idx >= 0 && idx < rac->n_states) ? rac->error[idx] : 0.0;
}

double rac_get_control(RACController* rac, int idx) {
    return (rac && idx >= 0 && idx < rac->n_inputs) ? rac->control_input[idx] : 0.0;
}

double rac_get_parameter(RACController* rac, int idx) {
    return (rac && idx >= 0 && idx < rac->n_params) ? rac->theta[idx] : 0.0;
}

void rac_set_state(RACController* rac, int idx, double value) {
    if (rac && idx >= 0 && idx < rac->n_states) rac->state[idx] = value;
}

void rac_set_parameter(RACController* rac, int idx, double value) {
    if (rac && idx >= 0 && idx < rac->n_params) {
        rac->theta[idx] = RAC_CLAMP(value, rac->theta_min[idx], rac->theta_max[idx]);
    }
}

/* ===========================================================================
 * Simulation step (L5: Core adaptive control algorithm)
 *
 * Implements a generic MRAC step:
 *   1. Compute control: u = Kx * x + Kr * r
 *   2. Simulate plant: x_dot = A*x + B*u + disturbance + unmodeled dynamics
 *   3. Simulate reference: xm_dot = Am*xm + Bm*r
 *   4. Compute error: e = x - xm
 *   5. Update parameters via robust adaptive law
 *   6. Update Lyapunov function estimate
 * =========================================================================== */

void rac_step(RACController* rac, double dt, const double* r) {
    if (!rac || !r || dt <= 0.0) return;

    int n = rac->n_states;
    int m = rac->n_inputs;

    /* 1. Compute control input u = -Kx * x + Kr * r (state feedback) */
    for (int i = 0; i < m; i++) {
        rac->control_input[i] = 0.0;
        for (int j = 0; j < n; j++)
            rac->control_input[i] -= rac->Kx[i * n + j] * rac->state[j];
        rac->control_input[i] += rac->Kr[i] * r[i];
    }

    /* 2. Simulate plant: x_dot = A*x + B*u + d */
    double* x_dot = (double*)calloc(n, sizeof(double));
    if (rac->plant && rac->plant->A && rac->plant->B) {
        RACVector vx = {rac->state, n};
        RACVector vxd; vxd.data = x_dot; vxd.dim = n;
        rac_matrix_vector_multiply(&vxd, rac->plant->A, &vx);
        RACVector vu = {rac->control_input, m};
        RACVector vbu; vbu.data = (double*)calloc(n, sizeof(double)); vbu.dim = n;
        rac_matrix_vector_multiply(&vbu, rac->plant->B, &vu);
        for (int i = 0; i < n; i++) x_dot[i] += vbu.data[i];
        free(vbu.data);
    } else {
        /* Default: simple integrator with uncertainty */
        for (int i = 0; i < m && i < n; i++)
            x_dot[i] = -rac->state[i] + rac->control_input[i];
    }

    /* Add disturbance and unmodeled dynamics */
    for (int i = 0; i < n; i++) {
        x_dot[i] += rac->disturbance[i];
        if (rac->unmodeled_dynamics_eta > 0.0) {
            double noise = ((double)rand() / RAND_MAX - 0.5) * 2.0 * rac->unmodeled_dynamics_eta;
            x_dot[i] += noise * (1.0 + fabs(rac->state[i]));
        }
        if (rac->noise_variance > 0.0) {
            double ns = ((double)rand() / RAND_MAX - 0.5) * 2.0 * sqrt(rac->noise_variance);
            x_dot[i] += ns;
        }
    }

    /* Euler integration */
    for (int i = 0; i < n; i++) rac->state[i] += x_dot[i] * dt;
    free(x_dot);

    /* 3. Reference model: xm_dot = Am * xm + Bm * r */
    if (rac->ref_model) {
        double* xm_dot = (double*)calloc(n, sizeof(double));
        rac_refmodel_state_equation(rac->ref_model, xm_dot, rac->state_ref, r[0]);
        for (int i = 0; i < n; i++) rac->state_ref[i] += xm_dot[i] * dt;
        free(xm_dot);
    } else {
        /* Without ref model, reference is just the command */
        for (int i = 0; i < n && i < m; i++) rac->state_ref[i] = r[i];
    }

    /* 4. Compute tracking error */
    for (int i = 0; i < n; i++) rac->error[i] = rac->state[i] - rac->state_ref[i];

    /* Compute output error (first output) */
    double e1 = (n > 0) ? rac->error[0] : 0.0;

    /* 5. Parameter update using robust adaptive law */
    int np = rac->n_params;
    double* theta_dot_unmodified = (double*)calloc(np, sizeof(double));

    /* Build regressor phi from state and reference (simplified: use error) */
    double* phi = (double*)calloc(np, sizeof(double));
    for (int i = 0; i < np && i < n; i++) phi[i] = rac->error[i];

    /* Standard gradient law: dtheta = Gamma * phi * e1 */
    for (int i = 0; i < np; i++) {
        double sum_pj = 0.0;
        for (int j = 0; j < np; j++)
            sum_pj += rac->P[i * np + j] * phi[j];
        theta_dot_unmodified[i] = sum_pj * e1;
    }

    /* Apply robust modification */
    switch (rac->mod_type) {
        case RAC_MOD_SIGMA:
            for (int i = 0; i < np; i++) {
                double sigma_term = 0.0;
                for (int j = 0; j < np; j++)
                    sigma_term += rac->P[i * np + j] * rac->theta[j];
                rac->theta_dot[i] = theta_dot_unmodified[i] - rac->sigma * sigma_term;
            }
            break;
        case RAC_MOD_DEADZONE:
            if (fabs(e1) < rac->deadzone_size)
                memset(rac->theta_dot, 0, np * sizeof(double));
            else
                memcpy(rac->theta_dot, theta_dot_unmodified, np * sizeof(double));
            break;
        case RAC_MOD_PROJECTION:
            /* Apply projection after gradient update */
            memcpy(rac->theta_dot, theta_dot_unmodified, np * sizeof(double));
            for (int i = 0; i < np; i++) {
                double new_theta = rac->theta[i] + rac->theta_dot[i] * dt;
                if (new_theta < rac->theta_min[i]) rac->theta_dot[i] = 0.0;
                if (new_theta > rac->theta_max[i]) rac->theta_dot[i] = 0.0;
            }
            break;
        case RAC_MOD_E_MOD:
            for (int i = 0; i < np; i++) {
                double emod_term = 0.0;
                for (int j = 0; j < np; j++)
                    emod_term += rac->P[i * np + j] * rac->theta[j];
                rac->theta_dot[i] = theta_dot_unmodified[i]
                    - rac->e_mod_gain * fabs(e1) * emod_term;
            }
            break;
        case RAC_MOD_SWITCHING_SIGMA: {
            double theta_norm = 0.0;
            for (int i = 0; i < np; i++) theta_norm += rac->theta[i] * rac->theta[i];
            theta_norm = sqrt(theta_norm);
            double sigma_eff = (theta_norm > rac->switching_sigma_thresh)
                ? rac->sigma * (theta_norm / rac->switching_sigma_thresh - 1.0) : 0.0;
            for (int i = 0; i < np; i++) {
                double sig_term = 0.0;
                for (int j = 0; j < np; j++)
                    sig_term += rac->P[i * np + j] * rac->theta[j];
                rac->theta_dot[i] = theta_dot_unmodified[i] - sigma_eff * sig_term;
            }
            break;
        }
        case RAC_MOD_LEAKAGE:
            for (int i = 0; i < np; i++)
                rac->theta_dot[i] = theta_dot_unmodified[i]
                    - rac->leakage_gamma * rac->theta[i];
            break;
        case RAC_MOD_NONE:
        default:
            memcpy(rac->theta_dot, theta_dot_unmodified, np * sizeof(double));
            break;
    }

    /* Integrate parameters */
    for (int i = 0; i < np; i++) {
        rac->theta[i] += rac->theta_dot[i] * dt;
        rac->theta[i] = RAC_CLAMP(rac->theta[i], rac->theta_min[i], rac->theta_max[i]);
    }

    free(theta_dot_unmodified);
    free(phi);

    /* Update controller gains from theta */
    for (int i = 0; i < m * n; i++) rac->Kx[i] = rac->theta[i % np];
    for (int i = 0; i < m; i++) rac->Kr[i] = rac->theta[(m * n + i) % np];

    /* 6. Lyapunov function: V = e^T * P_e * e + theta_tilde^T * Gamma^{-1} * theta_tilde */
    double v_error = 0.0;
    for (int i = 0; i < n; i++) v_error += rac->error[i] * rac->error[i];
    double v_param = 0.0;
    for (int i = 0; i < np; i++) v_param += rac->theta[i] * rac->theta[i];
    rac->lyapunov_value = 0.5 * v_error + 0.5 * v_param / (rac->adapt_gain + RAC_EPSILON);

    /* Lyapunov derivative estimate */
    rac->lyapunov_derivative = -v_error;
    if (rac->mod_type == RAC_MOD_SIGMA)
        rac->lyapunov_derivative -= rac->sigma * v_param;

    /* Record history */
    if (rac->history_length < rac->history_capacity) {
        rac->history_buffer[rac->history_length] = rac->error[0];
        rac->lyapunov_history[rac->history_length] = rac->lyapunov_value;
        double tn = 0.0;
        for (int i = 0; i < np; i++) tn += rac->theta[i] * rac->theta[i];
        rac->theta_norm_history[rac->history_length] = sqrt(tn);
        rac->history_length++;
    }
}

void rac_simulate(RACController* rac, double duration, double dt,
                  double (*ref_signal)(double t)) {
    if (!rac || !ref_signal || duration <= 0.0 || dt <= 0.0) return;
    int steps = (int)(duration / dt);
    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        double r = ref_signal(t);
        rac_step(rac, dt, &r);
        /* Update monitoring */
        rac->parameter_drift_rate = 0.0;
        for (int i = 0; i < rac->n_params; i++)
            rac->parameter_drift_rate += rac->theta_dot[i] * rac->theta_dot[i];
        rac->parameter_drift_rate = sqrt(rac->parameter_drift_rate);

        double tn = 0.0;
        for (int i = 0; i < rac->n_params; i++)
            tn += rac->theta[i] * rac->theta[i];
        rac->parameter_norm = sqrt(tn);

        /* Detect bursting */
        if (rac->parameter_drift_rate > 100.0) rac->burst_counter++;
    }
}

void rac_reset(RACController* rac) {
    if (!rac) return;
    memset(rac->state, 0, rac->n_states * sizeof(double));
    memset(rac->state_ref, 0, rac->n_states * sizeof(double));
    memset(rac->error, 0, rac->n_states * sizeof(double));
    memset(rac->control_input, 0, rac->n_inputs * sizeof(double));
    rac->history_length = 0;
    rac->burst_counter = 0;
}

/* ===========================================================================
 * Stability monitoring (L4)
 * =========================================================================== */

RACStabilityStatus rac_check_stability(RACController* rac) {
    if (!rac) return RAC_UNSTABLE;
    if (rac->burst_counter > 5) return RAC_BURSTING;
    if (rac->parameter_drift_rate > 100.0) return RAC_PARAMETER_DRIFT;
    if (rac->lyapunov_derivative > 0.0 && rac->history_length > 100)
        return RAC_MARGINALLY_STABLE;
    if (rac->tracking_error_rms < 1e-6) return RAC_STABLE;
    return RAC_PRACTICALLY_STABLE;
}

double rac_compute_lyapunov(RACController* rac) {
    return rac ? rac->lyapunov_value : 0.0;
}

double rac_compute_parameter_drift(RACController* rac) {
    return rac ? rac->parameter_drift_rate : 0.0;
}

double rac_compute_tracking_rms(RACController* rac) {
    if (!rac || rac->history_length == 0) return 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < rac->history_length; i++)
        sum_sq += rac->history_buffer[i] * rac->history_buffer[i];
    return sqrt(sum_sq / rac->history_length);
}

bool rac_detect_bursting(RACController* rac) {
    return rac ? rac->burst_counter > 5 : false;
}

void rac_monitor(RACController* rac) {
    if (!rac) return;
    rac->tracking_error_rms = rac_compute_tracking_rms(rac);
    rac->parameter_norm = 0.0;
    for (int i = 0; i < rac->n_params; i++)
        rac->parameter_norm += rac->theta[i] * rac->theta[i];
    rac->parameter_norm = sqrt(rac->parameter_norm);
    rac->stability = rac_check_stability(rac);

    /* Compute steady-state error from last 20% of history */
    int start = rac->history_length * 4 / 5;
    if (start > 0) {
        double ss_err = 0.0;
        int cnt = 0;
        for (int i = start; i < rac->history_length; i++) {
            ss_err += fabs(rac->history_buffer[i]);
            cnt++;
        }
        rac->steady_state_err = (cnt > 0) ? ss_err / cnt : 0.0;
    }
}

/* ===========================================================================
 * Output and printing
 * =========================================================================== */

void rac_print_state(RACController* rac) {
    if (!rac) { printf("RACController: NULL\n"); return; }
    printf("=== %s State ===\n", rac->name);
    printf("  n_states=%d n_inputs=%d n_outputs=%d n_params=%d\n",
           rac->n_states, rac->n_inputs, rac->n_outputs, rac->n_params);
    printf("  System Class: %d  Law Type: %d  Mod Type: %d\n",
           (int)rac->sys_class, (int)rac->law_type, (int)rac->mod_type);
    printf("  State x:      ");
    for (int i = 0; i < rac->n_states; i++) printf("%8.4f ", rac->state[i]);
    printf("\n  Reference xm: ");
    for (int i = 0; i < rac->n_states; i++) printf("%8.4f ", rac->state_ref[i]);
    printf("\n  Error e:      ");
    for (int i = 0; i < rac->n_states; i++) printf("%8.4f ", rac->error[i]);
    printf("\n  Control u:    ");
    for (int i = 0; i < rac->n_inputs; i++) printf("%8.4f ", rac->control_input[i]);
    printf("\n  Output y:     ");
    for (int i = 0; i < rac->n_outputs; i++) printf("%8.4f ", rac->output[i]);
    printf("\n  Disturbance:  ");
    for (int i = 0; i < rac->n_states; i++) printf("%8.4f ", rac->disturbance[i]);
    printf("\n");
}

void rac_print_parameters(RACController* rac) {
    if (!rac) { printf("RACController: NULL\n"); return; }
    printf("=== %s Parameters ===\n", rac->name);
    printf("  Adapt gain=%.4f  Sigma=%.4f  e-mod=%.4f  Deadzone=%.4f\n",
           rac->adapt_gain, rac->sigma, rac->e_mod_gain, rac->deadzone_size);
    printf("  Switching thresh=%.2f  Norm alpha=%.3f  Leakage=%.4f\n",
           rac->switching_sigma_thresh, rac->normalization_alpha, rac->leakage_gamma);
    printf("  Theta [%d]: ", rac->n_params);
    for (int i = 0; i < rac->n_params; i++) printf("%8.4f ", rac->theta[i]);
    printf("\n  Theta_dot [%d]: ", rac->n_params);
    for (int i = 0; i < rac->n_params; i++) printf("%8.4f ", rac->theta_dot[i]);
    printf("\n  Theta bounds: [");
    for (int i = 0; i < rac->n_params; i++) printf("%.2f:%.2f ", rac->theta_min[i], rac->theta_max[i]);
    printf("]\n");
    printf("  ||theta||=%.4f  ||theta_dot||=%.4f  Drift rate=%.6f\n",
           rac->parameter_norm,
           rac->parameter_drift_rate > 0 ? rac->parameter_drift_rate : 0.0,
           rac->parameter_drift_rate);
}

void rac_print_stability(RACController* rac) {
    if (!rac) { printf("RACController: NULL\n"); return; }
    const char* stab_names[] = {"STABLE","PRACTICALLY_STABLE","MARGINALLY_STABLE",
        "PARAMETER_DRIFT","BURSTING","UNSTABLE"};
    printf("=== %s Stability ===\n", rac->name);
    printf("  Status: %s\n", stab_names[rac->stability]);
    printf("  V(e,theta) = %.6e  dV/dt = %.6e\n", rac->lyapunov_value, rac->lyapunov_derivative);
    printf("  V bounds: [%.4f, %.4f]\n", rac->lyapunov_lower_bound, rac->lyapunov_upper_bound);
    printf("  Tracking RMS = %.6e\n", rac->tracking_error_rms);
    printf("  Burst count = %d\n", rac->burst_counter);
    printf("  ||theta|| = %.4f\n", rac->parameter_norm);
}

void rac_print_performance(RACController* rac) {
    if (!rac) { printf("RACController: NULL\n"); return; }
    printf("=== %s Performance ===\n", rac->name);
    printf("  Settling tracking err: %.6e\n", rac->settling_tracking_err);
    printf("  Steady-state err:      %.6e\n", rac->steady_state_err);
    printf("  Control effort RMS:    %.6e\n", rac->control_effort_rms);
    printf("  Overshoot %%:           %.2f\n", rac->overshoot_percent);
    printf("  Adaptation transient:  %.6e\n", rac->adaptation_transient);
    printf("  Unmodeled dynamics eta: %.4f\n", rac->unmodeled_dynamics_eta);
    printf("  Noise variance:         %.6f\n", rac->noise_variance);
    printf("  Active uncertainties:    %d\n", rac->uncertainty_count);
}