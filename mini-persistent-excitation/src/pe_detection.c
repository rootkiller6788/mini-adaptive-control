/**
 * @file pe_detection.c
 * @brief PE Detection Algorithms
 * Knowledge Level: L5 — Algorithms/Methods
 */

#include "pe_detection.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PE_EPS 1e-14
#define PE_PI  3.14159265358979323846
#define PE_POWER_MAX 300

static double vec_dot(const double *x, const double *y, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += x[i] * y[i];
    return s;
}

static double vec_norm(const double *x, int n) {
    return sqrt(vec_dot(x, x, n));
}

static void mat_vec_mul(const double *A, const double *x, double *y, int d) {
    for (int i = 0; i < d; i++) {
        y[i] = 0.0;
        for (int j = 0; j < d; j++) y[i] += A[i * d + j] * x[j];
    }
}

static int build_R(const pe_regressor_t *regs, int n, double *R, int dim) {
    memset(R, 0, (size_t)dim * dim * sizeof(double));
    for (int k = 0; k < n; k++) {
        if (regs[k].dim != dim) return -1;
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                R[i * dim + j] += regs[k].components[i] * regs[k].components[j];
    }
    return 0;
}

static double power_iter(double *A, int dim, double *eigvec) {
    double *v = (double *)malloc((size_t)dim * sizeof(double));
    double *w = (double *)malloc((size_t)dim * sizeof(double));
    if (!v || !w) { free(v); free(w); return 0.0; }
    for (int i = 0; i < dim; i++) v[i] = 1.0 + 0.1 * i;
    double nv = vec_norm(v, dim);
    if (nv < PE_EPS) { free(v); free(w); return 0.0; }
    for (int i = 0; i < dim; i++) v[i] /= nv;
    double lam = 0.0;
    for (int it = 0; it < PE_POWER_MAX; it++) {
        mat_vec_mul(A, v, w, dim);
        double nw = vec_norm(w, dim);
        if (nw < PE_EPS) break;
        for (int i = 0; i < dim; i++) v[i] = w[i] / nw;
        mat_vec_mul(A, v, w, dim);
        double ln = vec_dot(v, w, dim);
        if (fabs(ln - lam) < 1e-12 * (1.0 + fabs(ln))) { lam = ln; break; }
        lam = ln;
    }
    if (eigvec) memcpy(eigvec, v, (size_t)dim * sizeof(double));
    free(v); free(w);
    return lam;
}

int pe_detect_eigenvalue_method(const pe_regressor_t *regressors,
                                 int num_regressors,
                                 pe_verification_result_t *result)
{
    if (!regressors || num_regressors < 1 || !result) return 0;
    int dim = regressors[0].dim;
    if (dim <= 0) return 0;
    pe_verification_result_init(result);
    double *R = (double *)calloc((size_t)dim * dim, sizeof(double));
    double *A = (double *)calloc((size_t)dim * dim, sizeof(double));
    double *eig = (double *)malloc((size_t)dim * sizeof(double));
    if (!R || !A || !eig) { free(R); free(A); free(eig); return 0; }
    if (build_R(regressors, num_regressors, R, dim) != 0) { free(R); free(A); free(eig); return 0; }
    memcpy(A, R, (size_t)dim * dim * sizeof(double));
    for (int k = 0; k < dim; k++) {
        double *ev = (double *)malloc((size_t)dim * sizeof(double));
        if (!ev) break;
        eig[k] = power_iter(A, dim, ev);
        if (k < dim - 1 && fabs(eig[k]) > PE_EPS)
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++)
                    A[i * dim + j] -= eig[k] * ev[i] * ev[j];
        free(ev);
    }
    for (int i = 0; i < dim - 1; i++)
        for (int j = i + 1; j < dim; j++)
            if (eig[j] > eig[i]) { double t = eig[i]; eig[i] = eig[j]; eig[j] = t; }
    double lmin = eig[dim - 1], lmax = eig[0];
    double tr = 0.0;
    for (int i = 0; i < dim; i++) tr += R[i * dim + i];
    double alpha = 0.01 * tr / dim;
    if (alpha < 1e-6) alpha = 1e-6;
    result->method_used = PE_METHOD_EIGENVALUE;
    result->pe_holds = (lmin >= alpha) ? 1 : 0;
    result->condition.alpha = alpha;
    result->condition.lambda_min = lmin;
    result->condition.lambda_max = lmax;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->condition.T0 = (double)num_regressors;
    result->recommended_alpha = alpha;
    result->convergence_rate = (tr > PE_EPS) ? (lmin / tr) * dim : 0.0;
    result->eigenvalues = (double *)malloc((size_t)dim * sizeof(double));
    if (result->eigenvalues) {
        memcpy(result->eigenvalues, eig, (size_t)dim * sizeof(double));
        result->eigenvalue_count = dim;
    }
    free(R); free(A); free(eig);
    return result->pe_holds;
}

int pe_detect_condition_number(const pe_regressor_t *regressors,
                                int num_regressors,
                                double kappa_threshold,
                                pe_verification_result_t *result)
{
    if (!regressors || num_regressors < 1 || !result) return 0;
    int dim = regressors[0].dim;
    if (dim <= 0) return 0;
    pe_verification_result_init(result);
    double *R = (double *)calloc((size_t)dim * dim, sizeof(double));
    double *A = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!R || !A) { free(R); free(A); return 0; }
    if (build_R(regressors, num_regressors, R, dim) != 0) { free(R); free(A); return 0; }
    memcpy(A, R, (size_t)dim * dim * sizeof(double));
    double *ev = (double *)malloc((size_t)dim * sizeof(double));
    if (!ev) { free(R); free(A); return 0; }
    double lmax = power_iter(A, dim, ev);
    if (fabs(lmax) > PE_EPS && ev)
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                A[i * dim + j] -= lmax * ev[i] * ev[j];
    double tr_def = 0.0;
    for (int i = 0; i < dim; i++) tr_def += A[i * dim + i];
    double lmin = (dim > 1) ? tr_def / (dim - 1) : tr_def;
    if (lmin < PE_EPS) lmin = PE_EPS;
    double kappa = lmax / lmin;
    result->method_used = PE_METHOD_CONDITION;
    result->pe_holds = (kappa <= kappa_threshold) ? 1 : 0;
    result->condition.lambda_min = lmin;
    result->condition.lambda_max = lmax;
    result->condition.alpha = (kappa_threshold > PE_EPS) ? lmax / kappa_threshold : lmax;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->condition.T0 = (double)num_regressors;
    result->recommended_alpha = result->condition.alpha;
    result->convergence_rate = (kappa > PE_EPS) ? 1.0 / kappa : 0.0;
    free(R); free(A); free(ev);
    return result->pe_holds;
}

int pe_detect_recursive(pe_information_matrix_t *info_matrix,
                         const pe_regressor_t *regressor,
                         double lambda, double alpha_threshold,
                         pe_verification_result_t *result)
{
    if (!info_matrix || !info_matrix->data || !regressor || !result) return 0;
    if (lambda <= 0.0 || lambda > 1.0) return 0;
    int dim = info_matrix->dim;
    if (regressor->dim != dim) return 0;
    pe_verification_result_init(result);
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            info_matrix->data[i * dim + j] *= lambda;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            info_matrix->data[i * dim + j] += regressor->components[i] * regressor->components[j];
    info_matrix->trace = 0.0;
    for (int i = 0; i < dim; i++) info_matrix->trace += info_matrix->data[i * dim + i];
    info_matrix->sample_count++;
    double *A = (double *)malloc((size_t)dim * dim * sizeof(double));
    double *ev = (double *)malloc((size_t)dim * sizeof(double));
    if (!A || !ev) { free(A); free(ev); return 0; }
    memcpy(A, info_matrix->data, (size_t)dim * dim * sizeof(double));
    double lmax = power_iter(A, dim, ev);
    if (fabs(lmax) > PE_EPS && ev)
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                A[i * dim + j] -= lmax * ev[i] * ev[j];
    double tr_def = 0.0;
    for (int i = 0; i < dim; i++) tr_def += A[i * dim + i];
    double lmin = (dim > 1) ? tr_def / (dim - 1) : tr_def;
    if (lmin < PE_EPS) lmin = PE_EPS;
    result->method_used = PE_METHOD_RECURSIVE;
    result->pe_holds = (lmin >= alpha_threshold) ? 1 : 0;
    result->condition.lambda_min = lmin;
    result->condition.lambda_max = lmax;
    result->condition.alpha = alpha_threshold;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->recommended_alpha = alpha_threshold;
    result->convergence_rate = lmin;
    info_matrix->condition_num = lmax / lmin;
    free(A); free(ev);
    return result->pe_holds;
}

int pe_detect_determinant_ratio(const pe_regressor_t *regressors,
                                 int num_regressors,
                                 double delta_threshold,
                                 pe_verification_result_t *result)
{
    if (!regressors || num_regressors < 1 || !result) return 0;
    int dim = regressors[0].dim;
    if (dim <= 0) return 0;
    pe_verification_result_init(result);
    double *R = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!R) return 0;
    if (build_R(regressors, num_regressors, R, dim) != 0) { free(R); return 0; }
    double tr = 0.0;
    for (int i = 0; i < dim; i++) tr += R[i * dim + i];
    if (tr < PE_EPS) { free(R); return 0; }
    double *LU = (double *)malloc((size_t)dim * dim * sizeof(double));
    if (!LU) { free(R); return 0; }
    memcpy(LU, R, (size_t)dim * dim * sizeof(double));
    double det = 1.0; int sign = 1;
    for (int k = 0; k < dim; k++) {
        int piv = k; double pv = fabs(LU[k * dim + k]);
        for (int i = k+1; i < dim; i++) {
            double v = fabs(LU[i * dim + k]);
            if (v > pv) { pv = v; piv = i; }
        }
        if (pv < PE_EPS) { det = 0.0; break; }
        if (piv != k) {
            for (int j = 0; j < dim; j++) {
                double t = LU[k * dim + j];
                LU[k * dim + j] = LU[piv * dim + j];
                LU[piv * dim + j] = t;
            }
            sign = -sign;
        }
        det *= LU[k * dim + k];
        for (int i = k+1; i < dim; i++) {
            double f = LU[i * dim + k] / LU[k * dim + k];
            for (int j = k; j < dim; j++) LU[i * dim + j] -= f * LU[k * dim + j];
        }
    }
    det *= sign; if (det < 0.0) det = 0.0;
    double tp = pow(tr, (double)dim);
    double ratio = (tp > PE_EPS) ? det / tp : 0.0;
    result->method_used = PE_METHOD_DETERMINANT;
    result->pe_holds = (ratio >= delta_threshold) ? 1 : 0;
    result->condition.lambda_min = det;
    result->condition.lambda_max = tr;
    result->condition.alpha = delta_threshold * tp;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->condition.T0 = (double)num_regressors;
    result->recommended_alpha = delta_threshold;
    result->convergence_rate = ratio * dim;
    free(R); free(LU);
    return result->pe_holds;
}

int pe_detect_sliding_window(pe_regressor_t *window_regressors,
                              int window_size, int newest_idx,
                              const pe_regressor_t *regressor_new,
                              double alpha_threshold,
                              pe_verification_result_t *result)
{
    if (!window_regressors || window_size < 2 || !regressor_new || !result) return 0;
    int dim = regressor_new->dim;
    if (dim <= 0) return 0;
    pe_verification_result_init(result);
    int idx = (newest_idx + 1) % window_size;
    if (window_regressors[idx].components) {
        memcpy(window_regressors[idx].components, regressor_new->components, (size_t)dim * sizeof(double));
        window_regressors[idx].dim = dim;
    }
    double *R = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!R) return 0;
    for (int k = 0; k < window_size; k++) {
        if (window_regressors[k].components && window_regressors[k].dim == dim)
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++)
                    R[i * dim + j] += window_regressors[k].components[i] * window_regressors[k].components[j];
    }
    double *A = (double *)malloc((size_t)dim * dim * sizeof(double));
    double *ev = (double *)malloc((size_t)dim * sizeof(double));
    double lmin = 0.0, lmax = 0.0;
    if (A && ev) {
        memcpy(A, R, (size_t)dim * dim * sizeof(double));
        lmax = power_iter(A, dim, ev);
        if (fabs(lmax) > PE_EPS && ev)
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++)
                    A[i * dim + j] -= lmax * ev[i] * ev[j];
        double td = 0.0;
        for (int i = 0; i < dim; i++) td += A[i * dim + i];
        lmin = (dim > 1) ? td / (dim - 1) : td;
        if (lmin < PE_EPS) lmin = PE_EPS;
    }
    free(A); free(ev);
    result->method_used = PE_METHOD_EIGENVALUE;
    result->pe_holds = (lmin >= alpha_threshold) ? 1 : 0;
    result->condition.lambda_min = lmin;
    result->condition.lambda_max = lmax;
    result->condition.alpha = alpha_threshold;
    result->condition.is_satisfied = result->pe_holds;
    result->condition.signal_dim = dim;
    result->condition.T0 = (double)window_size;
    result->recommended_alpha = alpha_threshold;
    result->convergence_rate = lmin;
    free(R);
    return result->pe_holds;
}

int pe_detect_spectral_lines(const double *signal_data, int num_samples,
                              double sample_rate,
                              pe_verification_result_t *result)
{
    if (!signal_data || num_samples < 4 || !result || sample_rate <= 0.0) return 0;
    pe_verification_result_init(result);
    int N = num_samples, Nh = N / 2;
    double *mag = (double *)malloc((size_t)(Nh + 1) * sizeof(double));
    if (!mag) return 0;
    for (int k = 0; k <= Nh; k++) {
        double re = 0.0, im = 0.0;
        for (int n = 0; n < N; n++) {
            double a = 2.0 * PE_PI * k * n / N;
            re += signal_data[n] * cos(a);
            im -= signal_data[n] * sin(a);
        }
        mag[k] = sqrt(re * re + im * im) / N;
    }
    double mmax = 0.0;
    for (int k = 0; k <= Nh; k++) if (mag[k] > mmax) mmax = mag[k];
    if (mmax < PE_EPS) { free(mag); return 0; }
    double thr = 0.1 * mmax;
    int nl = 0;
    for (int k = 1; k < Nh; k++)
        if (mag[k] > thr && mag[k] > mag[k-1] && mag[k] > mag[k+1]) nl++;
    if (nl == 0) nl = 1;
    double te = 0.0;
    for (int k = 0; k <= Nh; k++) te += mag[k] * mag[k];
    result->method_used = PE_METHOD_SPECTRAL_LINES;
    result->spectral_richness = (double)nl;
    result->pe_holds = 1;
    result->condition.signal_order = 2 * nl;
    result->condition.signal_dim = 1;
    result->condition.alpha = te;
    result->condition.lambda_min = (double)nl;
    result->condition.lambda_max = mmax;
    result->condition.is_satisfied = 1;
    result->condition.T0 = (double)N / sample_rate;
    result->recommended_alpha = (double)nl;
    result->convergence_rate = te;
    free(mag);
    return result->pe_holds;
}

int pe_detect_information_growth(const pe_information_matrix_t *info_matrices,
                                  int num_points, double gamma_threshold,
                                  pe_verification_result_t *result)
{
    if (!info_matrices || num_points < 2 || !result) return 0;
    pe_verification_result_init(result);
    int dim = info_matrices[0].dim;
    double *lv = (double *)malloc((size_t)num_points * sizeof(double));
    if (!lv) return 0;
    for (int p = 0; p < num_points; p++) {
        if (!info_matrices[p].data || info_matrices[p].dim != dim) { lv[p] = 0.0; continue; }
        double tr = 0.0;
        for (int i = 0; i < dim; i++) tr += info_matrices[p].data[i * dim + i];
        lv[p] = tr / dim;
    }
    int ok = 1; double ag = 0.0;
    for (int p = 1; p < num_points; p++) {
        double d = lv[p] - lv[p-1];
        ag = (p == 1) ? d : (0.7 * ag + 0.3 * d);
        if (d < gamma_threshold) ok = 0;
    }
    result->pe_holds = ok;
    result->condition.lambda_min = lv[num_points - 1];
    result->condition.lambda_max = lv[num_points - 1] * dim;
    result->condition.alpha = gamma_threshold;
    result->condition.is_satisfied = ok;
    result->condition.signal_dim = dim;
    result->condition.T0 = (double)num_points;
    result->recommended_alpha = gamma_threshold;
    result->convergence_rate = ag;
    free(lv);
    return result->pe_holds;
}
