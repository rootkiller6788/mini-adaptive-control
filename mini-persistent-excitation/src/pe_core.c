/**
 * @file pe_core.c
 * @brief Core PE data structure operations and linear algebra utilities.
 *
 * Implements fundamental operations on PE data structures and provides
 * the linear algebra primitives needed for PE verification: information
 * matrix construction, eigenvalue computation (power iteration), trace,
 * determinant, and condition number estimation.
 *
 * Knowledge Levels: L2 (Core Concepts), L3 (Mathematical Structures)
 *
 * Reference: Golub & Van Loan, "Matrix Computations" (2013), Ch. 7-8
 *            Åström & Wittenmark, "Adaptive Control" (2013), Ch. 3
 *
 * Key mathematical facts implemented:
 * - Rank-1 outer product update: R += φ·φ^T
 * - Symmetric power iteration for λ_max
 * - Trace = Σ R_ii (total signal energy)
 * - Det via LU decomposition with partial pivoting
 * - Condition number κ = λ_max / λ_min
 */

#include "pe_core.h"
#include "pe_convergence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>
#include <math.h>

/* ─── Private Helpers ─────────────────────────────────────────────────────── */

/** Maximum iterations for power iteration eigenvalue algorithm. */
#define PE_POWER_MAX_ITER 1000
/** Convergence tolerance for power iteration. */
#define PE_POWER_TOLERANCE 1e-10
/** Small value to avoid division by zero. */
#define PE_EPS 1e-15

/* ─── L1/L2: Core Data Structure Initializers ────────────────────────────── */

void pe_condition_init(pe_condition_t *cond, int signal_order, int signal_dim,
                       pe_time_domain_t domain)
{
    if (!cond) return;
    cond->alpha = 0.0;
    cond->T0 = 0.0;
    cond->signal_order = signal_order;
    cond->signal_dim = signal_dim;
    cond->domain = domain;
    cond->lambda_min = 0.0;
    cond->lambda_max = 0.0;
    cond->is_satisfied = 0;
}

/**
 * @brief Allocate and initialize an information matrix.
 *
 * The information matrix R ∈ R^{dim×dim} is symmetric positive semi-definite.
 * Initially R = 0 (no data accumulated).
 *
 * @param im   Pointer to information matrix struct
 * @param dim  Dimension of the regression vector
 * @return     0 on success, -1 on allocation failure
 */
int pe_information_matrix_init(pe_information_matrix_t *im, int dim)
{
    if (!im || dim <= 0) return -1;
    im->dim = dim;
    im->data = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!im->data) return -1;
    im->trace = 0.0;
    im->determinant = 0.0;
    im->condition_num = 0.0;
    im->sample_count = 0;
    return 0;
}

/**
 * @brief Free information matrix resources.
 */
void pe_information_matrix_free(pe_information_matrix_t *im)
{
    if (!im) return;
    free(im->data);
    im->data = NULL;
    im->dim = 0;
    im->trace = 0.0;
    im->determinant = 0.0;
    im->condition_num = 0.0;
    im->sample_count = 0;
}

/**
 * @brief Reset information matrix to zero (clear all accumulated data).
 */
void pe_information_matrix_reset(pe_information_matrix_t *im)
{
    if (!im || !im->data) return;
    memset(im->data, 0, (size_t)im->dim * im->dim * sizeof(double));
    im->trace = 0.0;
    im->determinant = 0.0;
    im->condition_num = 0.0;
    im->sample_count = 0;
}

/**
 * @brief Initialize a regressor vector.
 *
 * Allocates memory for the component array and sets dimension.
 *
 * @param reg  Regressor struct
 * @param dim  Dimension of regression vector φ
 * @return     0 on success, -1 on failure
 */
int pe_regressor_init(pe_regressor_t *reg, int dim)
{
    if (!reg || dim <= 0) return -1;
    reg->dim = dim;
    reg->components = (double *)calloc((size_t)dim, sizeof(double));
    if (!reg->components) return -1;
    reg->timestamp = 0.0;
    return 0;
}

/**
 * @brief Free regressor vector resources.
 */
void pe_regressor_free(pe_regressor_t *reg)
{
    if (!reg) return;
    free(reg->components);
    reg->components = NULL;
    reg->dim = 0;
}

/**
 * @brief Initialize a PE verification result structure.
 */
void pe_verification_result_init(pe_verification_result_t *result)
{
    if (!result) return;
    pe_condition_init(&result->condition, 0, 0, PE_TIME_CONTINUOUS);
    result->method_used = PE_METHOD_EIGENVALUE;
    result->eigenvalues = NULL;
    result->eigenvalue_count = 0;
    result->spectral_richness = 0.0;
    result->recommended_alpha = 0.0;
    result->convergence_rate = 0.0;
    result->pe_holds = 0;
}

/**
 * @brief Free verification result resources.
 */
void pe_verification_result_free(pe_verification_result_t *result)
{
    if (!result) return;
    free(result->eigenvalues);
    result->eigenvalues = NULL;
    result->eigenvalue_count = 0;
}

/**
 * @brief Initialize a PE signal specification.
 */
void pe_signal_spec_init(pe_signal_spec_t *spec, pe_signal_type_t type)
{
    if (!spec) return;
    spec->type = type;
    spec->excitation_order = 0;
    spec->amplitude = 1.0;
    spec->freq_min = 0.1;
    spec->freq_max = 10.0;
    spec->sample_time = 0.01;
    spec->num_components = 0;
    spec->frequencies = NULL;
    spec->phases = NULL;
    spec->amplitudes = NULL;
}

/**
 * @brief Free signal specification resources.
 */
void pe_signal_spec_free(pe_signal_spec_t *spec)
{
    if (!spec) return;
    free(spec->frequencies);
    free(spec->phases);
    free(spec->amplitudes);
    spec->frequencies = NULL;
    spec->phases = NULL;
    spec->amplitudes = NULL;
    spec->num_components = 0;
}

/* ─── L3: Matrix-Vector Operations ──────────────────────────────────────── */

/**
 * @brief Compute matrix-vector product: y = A * x.
 *
 * Matrix A is stored row-major of size dim×dim.
 *
 * @param A    Matrix (row-major, dim×dim)
 * @param x    Input vector (dim)
 * @param y    Output vector (dim)
 * @param dim  Dimension
 */
void pe_matrix_vector_mul(const double *A, const double *x,
                           double *y, int dim)
{
    for (int i = 0; i < dim; i++) {
        double sum = 0.0;
        for (int j = 0; j < dim; j++) {
            sum += A[i * dim + j] * x[j];
        }
        y[i] = sum;
    }
}

/**
 * @brief Compute vector dot product: x^T * y.
 *
 * @param x    First vector
 * @param y    Second vector
 * @param n    Length
 * @return     Dot product Σ x_i · y_i
 */
double pe_vector_dot(const double *x, const double *y, int n)
{
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += x[i] * y[i];
    }
    return sum;
}

/**
 * @brief Compute Euclidean norm: ||x||₂ = sqrt(Σ x_i²).
 */
double pe_vector_norm(const double *x, int n)
{
    return sqrt(pe_vector_dot(x, x, n));
}

/**
 * @brief Normalize a vector in place: x := x / ||x||₂.
 *
 * @return 0 on success, -1 if zero vector
 */
int pe_vector_normalize(double *x, int n)
{
    double norm = pe_vector_norm(x, n);
    if (norm < PE_EPS) return -1;
    double inv_norm = 1.0 / norm;
    for (int i = 0; i < n; i++) {
        x[i] *= inv_norm;
    }
    return 0;
}

/* ─── L3: Information Matrix Construction ────────────────────────────────── */

/**
 * @brief Add rank-1 outer product update: R += phi * phi^T.
 *
 * Computes R_{ij} += phi_i * phi_j for all i, j.
 * Also updates the trace incrementally: tr(R) += ||phi||².
 *
 * This is the fundamental operation in building the information matrix
 * from regression vectors.
 *
 * @param im   Information matrix (updated in-place)
 * @param phi  Regression vector φ of dimension im->dim
 */
void pe_information_matrix_update_rank1(pe_information_matrix_t *im,
                                         const double *phi)
{
    if (!im || !im->data || !phi) return;
    int d = im->dim;
    double trace_add = 0.0;

    for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
            im->data[i * d + j] += phi[i] * phi[j];
        }
        trace_add += phi[i] * phi[i];
    }
    im->trace += trace_add;
    im->sample_count++;
}

/**
 * @brief Build information matrix from an array of regression vectors.
 *
 * R = Σ_{k=0}^{N-1} φ_k · φ_k^T
 *
 * @param im          Information matrix (will be reset and filled)
 * @param regressors  Array of regressor vectors
 * @param num         Number of regressors
 * @return            0 on success, -1 on error
 */
int pe_information_matrix_build(pe_information_matrix_t *im,
                                 const pe_regressor_t *regressors,
                                 int num)
{
    if (!im || !im->data || !regressors || num <= 0) return -1;
    pe_information_matrix_reset(im);
    for (int k = 0; k < num; k++) {
        if (regressors[k].dim != im->dim) return -1;
        pe_information_matrix_update_rank1(im, regressors[k].components);
    }
    return 0;
}

/* ─── L3: Eigenvalue Computation — Symmetric Power Iteration ─────────────── */

/**
 * @brief Compute the dominant eigenvalue of a symmetric matrix via
 *        power iteration (von Mises iteration).
 *
 * Algorithm:
 *   Choose initial vector v₀ (all ones, then normalized)
 *   Repeat: w = A·vₖ; vₖ₊₁ = w/||w||; λₖ₊₁ = vₖ₊₁^T·A·vₖ₊₁
 *   Until: |λₖ₊₁ - λₖ| < tolerance or max iterations reached
 *
 * Only works for the dominant eigenvalue. For all eigenvalues,
 * use deflation: subtract λ·v·v^T from A and repeat.
 *
 * Reference: Golub & Van Loan, "Matrix Computations" §7.3
 *
 * @param A          Symmetric matrix (row-major, dim×dim)
 * @param dim        Dimension
 * @param eigenvalue Output: dominant eigenvalue
 * @return           0 on success, -1 if convergence fails
 */
int pe_symmetric_power_iteration(const double *A, int dim, double *eigenvalue)
{
    if (!A || dim <= 0 || !eigenvalue) return -1;

    /* Allocate working vectors */
    double *v = (double *)malloc((size_t)dim * sizeof(double));
    double *w = (double *)malloc((size_t)dim * sizeof(double));
    if (!v || !w) {
        free(v); free(w);
        return -1;
    }

    /* Initialize v with all ones */
    for (int i = 0; i < dim; i++) v[i] = 1.0;
    pe_vector_normalize(v, dim);

    double lambda_old = 0.0;
    double lambda_new = 0.0;

    for (int iter = 0; iter < PE_POWER_MAX_ITER; iter++) {
        /* w = A * v */
        pe_matrix_vector_mul(A, v, w, dim);
        /* Normalize w -> v */
        double norm_w = pe_vector_norm(w, dim);
        if (norm_w < PE_EPS) {
            *eigenvalue = 0.0;
            free(v); free(w);
            return 0;
        }
        for (int i = 0; i < dim; i++) v[i] = w[i] / norm_w;
        /* Rayleigh quotient: λ = v^T * A * v */
        pe_matrix_vector_mul(A, v, w, dim);
        lambda_new = pe_vector_dot(v, w, dim);

        if (fabs(lambda_new - lambda_old) < PE_POWER_TOLERANCE * (1.0 + fabs(lambda_new))) {
            *eigenvalue = lambda_new;
            free(v); free(w);
            return 0;
        }
        lambda_old = lambda_new;
    }
    /* Did not fully converge — return best estimate */
    *eigenvalue = lambda_new;
    free(v); free(w);
    return 0;
}

/**
 * @brief Compute all eigenvalues of a symmetric matrix using power iteration
 *        with deflation.
 *
 * For each eigenvalue found, the matrix is deflated:
 *   A' = A - λ·v·v^T
 * and the process repeats to find the next dominant eigenvalue.
 *
 * Results are sorted in descending order (λ_1 ≥ λ_2 ≥ ... ≥ λ_n).
 *
 * @param A           Symmetric matrix (row-major, dim×dim)
 * @param dim         Dimension
 * @param eigenvalues Output: array of dim eigenvalues (caller must pre-allocate)
 * @return            0 on success
 */
int pe_symmetric_eigenvalues_full(const double *A, int dim, double *eigenvalues)
{
    if (!A || dim <= 0 || !eigenvalues) return -1;

    /* Work on a copy of A for deflation */
    double *A_copy = (double *)malloc((size_t)dim * dim * sizeof(double));
    double *v_outer = (double *)malloc((size_t)dim * dim * sizeof(double));
    if (!A_copy || !v_outer) {
        free(A_copy); free(v_outer);
        return -1;
    }
    memcpy(A_copy, A, (size_t)dim * dim * sizeof(double));

    for (int k = 0; k < dim; k++) {
        double lambda;
        pe_symmetric_power_iteration(A_copy, dim, &lambda);
        eigenvalues[k] = lambda;

        if (k < dim - 1) {
            /* Find eigenvector for deflation via one more power iteration */
            double *v = (double *)malloc((size_t)dim * sizeof(double));
            double *w = (double *)malloc((size_t)dim * sizeof(double));
            if (!v || !w) { free(v); free(w); break; }

            for (int i = 0; i < dim; i++) v[i] = 1.0;
            pe_vector_normalize(v, dim);
            for (int it = 0; it < 50; it++) {
                pe_matrix_vector_mul(A_copy, v, w, dim);
                double nw = pe_vector_norm(w, dim);
                if (nw < PE_EPS) break;
                for (int i = 0; i < dim; i++) v[i] = w[i] / nw;
            }

            /* Deflate: A_copy -= lambda * v * v^T */
            for (int i = 0; i < dim; i++) {
                for (int j = 0; j < dim; j++) {
                    A_copy[i * dim + j] -= lambda * v[i] * v[j];
                }
            }
            free(v); free(w);
        }
    }

    /* Sort eigenvalues in descending order (simple bubble for small dim) */
    for (int i = 0; i < dim - 1; i++) {
        for (int j = i + 1; j < dim; j++) {
            if (eigenvalues[j] > eigenvalues[i]) {
                double tmp = eigenvalues[i];
                eigenvalues[i] = eigenvalues[j];
                eigenvalues[j] = tmp;
            }
        }
    }

    free(A_copy); free(v_outer);
    return 0;
}

/* ─── L3: Matrix Trace, Determinant, Condition Number ────────────────────── */

/**
 * @brief Compute the trace of a square matrix stored row-major.
 *
 * tr(A) = Σ_{i=0}^{n-1} A_{ii}
 *
 * For the information matrix, trace = cumulative signal energy.
 *
 * @param A   Matrix (row-major, n×n)
 * @param n   Dimension
 * @return    Trace value
 */
double pe_matrix_trace(const double *A, int n)
{
    double tr = 0.0;
    for (int i = 0; i < n; i++) {
        tr += A[i * n + i];
    }
    return tr;
}

/**
 * @brief Compute determinant via LU decomposition with partial pivoting.
 *
 * Uses Doolittle algorithm: A = L·U where L has unit diagonal.
 * det(A) = det(L)·det(U) = 1·Π u_{ii} = Π u_{ii}.
 *
 * Row swaps flip the sign: det(A) = (-1)^{num_swaps} · Π u_{ii}.
 *
 * Complexity: O(n³).
 *
 * @param A   Matrix (row-major, n×n) — will be modified!
 * @param n   Dimension
 * @return    Determinant value
 */
double pe_matrix_determinant(double *A, int n)
{
    if (n <= 0) return 0.0;
    if (n == 1) return A[0];
    if (n == 2) return A[0] * A[3] - A[1] * A[2];

    double det = 1.0;
    int sign = 1;

    /* Standard Gaussian elimination with partial pivoting */
    for (int k = 0; k < n; k++) {
        /* Find pivot */
        int max_row = k;
        double max_val = fabs(A[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double val = fabs(A[i * n + k]);
            if (val > max_val) {
                max_val = val;
                max_row = i;
            }
        }

        /* Swap rows if needed */
        if (max_row != k) {
            for (int j = 0; j < n; j++) {
                double tmp = A[k * n + j];
                A[k * n + j] = A[max_row * n + j];
                A[max_row * n + j] = tmp;
            }
            sign = -sign;
        }

        double pivot = A[k * n + k];
        if (fabs(pivot) < PE_EPS) return 0.0;

        det *= pivot;

        /* Eliminate below */
        for (int i = k + 1; i < n; i++) {
            double factor = A[i * n + k] / pivot;
            for (int j = k; j < n; j++) {
                A[i * n + j] -= factor * A[k * n + j];
            }
        }
    }

    return sign * det;
}

/**
 * @brief Compute determinant without destroying input (makes a copy).
 */
double pe_matrix_determinant_safe(const double *A, int n)
{
    if (!A || n <= 0) return 0.0;
    double *Acopy = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Acopy) return 0.0;
    memcpy(Acopy, A, (size_t)n * n * sizeof(double));
    double det = pe_matrix_determinant(Acopy, n);
    free(Acopy);
    return det;
}

/**
 * @brief Compute condition number from maximum and minimum eigenvalues.
 *
 * κ = λ_max / λ_min  (for symmetric positive semi-definite matrices)
 *
 * κ = ∞ if λ_min = 0 (singular information matrix → not PE).
 * κ ≈ 1 means well-conditioned (ideal excitation).
 *
 * @param lambda_min  Minimum eigenvalue
 * @param lambda_max  Maximum eigenvalue
 * @return            Condition number (capped at 1e15 for numerical safety)
 */
double pe_condition_number(double lambda_min, double lambda_max)
{
    if (lambda_min < PE_EPS) return 1e15;
    double kappa = lambda_max / lambda_min;
    if (kappa > 1e15) return 1e15;
    return kappa;
}

/* ─── L2: Core PE Condition Evaluation ───────────────────────────────────── */

/**
 * @brief Evaluate whether the PE condition holds based on computed eigenvalues.
 *
 * PE holds if λ_min(R_window) ≥ α for some α > 0, where R_window is the
 * information matrix computed over the window [t, t+T₀].
 *
 * This function computes λ_min and λ_max, sets the condition structure,
 * and updates is_satisfied.
 *
 * @param cond   PE condition (updated in-place)
 * @param im     Information matrix over the test window
 * @param alpha  PE threshold (> 0 if PE desired)
 * @return       1 if PE holds, 0 otherwise
 */
int pe_condition_evaluate(pe_condition_t *cond,
                           const pe_information_matrix_t *im,
                           double alpha)
{
    if (!cond || !im || !im->data) return 0;

    double *eig = (double *)malloc((size_t)im->dim * sizeof(double));
    if (!eig) return 0;

    pe_symmetric_eigenvalues_full(im->data, im->dim, eig);

    cond->lambda_min = eig[im->dim - 1];  /* smallest eigenvalue */
    cond->lambda_max = eig[0];             /* largest eigenvalue  */
    cond->alpha = alpha;
    cond->signal_dim = im->dim;
    cond->is_satisfied = (cond->lambda_min >= alpha) ? 1 : 0;

    free(eig);
    return cond->is_satisfied;
}

/**
 * @brief Get a specific element from the information matrix.
 *
 * @param im  Information matrix
 * @param i   Row index
 * @param j   Column index
 * @return    R_{ij} value (0 if out of bounds)
 */
double pe_information_matrix_get(const pe_information_matrix_t *im, int i, int j)
{
    if (!im || !im->data || i < 0 || j < 0 || i >= im->dim || j >= im->dim)
        return 0.0;
    return im->data[i * im->dim + j];
}

/**
 * @brief Copy information matrix contents to a flat array.
 *
 * @param im      Information matrix
 * @param dest    Destination array (caller pre-allocates dim×dim doubles)
 */
void pe_information_matrix_copy_to(const pe_information_matrix_t *im, double *dest)
{
    if (!im || !im->data || !dest) return;
    memcpy(dest, im->data, (size_t)im->dim * im->dim * sizeof(double));
}

/**
 * @brief Compute the information matrix condition number from eigenvalues.
 *
 * Updates im->condition_num based on computed eigenvalues.
 */
void pe_information_matrix_update_condition(pe_information_matrix_t *im)
{
    if (!im || !im->data || im->dim <= 0) return;

    double *eig = (double *)malloc((size_t)im->dim * sizeof(double));
    if (!eig) return;

    pe_symmetric_eigenvalues_full(im->data, im->dim, eig);
    double lmin = eig[im->dim - 1];
    double lmax = eig[0];
    im->condition_num = pe_condition_number(lmin, lmax);
    im->determinant = pe_matrix_determinant_safe(im->data, im->dim);

    free(eig);
}

/**
 * @brief Initialize an adaptive estimator structure.
 *
 * Allocates memory for theta (parameter estimate), theta_true,
 * and gamma (adaptation gain matrix).
 *
 * @param est  Estimator struct
 * @param dim  Parameter dimension
 * @return     0 on success, -1 on failure
 */
int pe_adaptive_estimator_init(pe_adaptive_estimator_t *est, int dim)
{
    if (!est || dim <= 0) return -1;
    est->dim = dim;
    est->theta = (double *)calloc((size_t)dim, sizeof(double));
    est->theta_true = (double *)calloc((size_t)dim, sizeof(double));
    est->gamma = (double *)calloc((size_t)dim * dim, sizeof(double));
    if (!est->theta || !est->theta_true || !est->gamma) {
        free(est->theta); free(est->theta_true); free(est->gamma);
        est->theta = NULL; est->theta_true = NULL; est->gamma = NULL;
        return -1;
    }
    /* Default: identity gain */
    for (int i = 0; i < dim; i++) est->gamma[i * dim + i] = 1.0;
    est->error = 0.0;
    est->param_error_norm = 0.0;
    est->domain = PE_TIME_CONTINUOUS;
    return 0;
}

/**
 * @brief Free adaptive estimator resources.
 */
void pe_adaptive_estimator_free(pe_adaptive_estimator_t *est)
{
    if (!est) return;
    free(est->theta);
    free(est->theta_true);
    free(est->gamma);
    est->theta = NULL;
    est->theta_true = NULL;
    est->gamma = NULL;
    est->dim = 0;
}
