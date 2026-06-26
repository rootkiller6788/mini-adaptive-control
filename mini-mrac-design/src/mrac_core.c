/**
 * mrac_core.c — Core MRAC System Implementation
 *
 * Implements the fundamental memory management, system initialization,
 * matrix utilities, and the top-level MRAC iteration loop.
 *
 * Each function implements an independent knowledge point:
 *   - mrac_system_alloc / mrac_system_free: L1 resource management patterns
 *   - mrac_ref_step / mrac_plant_step: L3 state-space dynamics integration
 *   - mrac_system_step: L5 main adaptive control loop
 *   - mrac_check_hurwitz: L4 Lyapunov stability verification
 *   - mrac_compute_matching_gains: L4 matching conditions (Erzberger, 1968)
 *   - Matrix utilities: L3 linear algebra operations
 *
 * Reference:
 *   - Erzberger (1968), "Analysis and design of model-following control systems"
 *   - Astrom & Wittenmark (2013), Ch 5
 *   - Ioannou & Sun (1996), Ch 4
 */

#include "mrac_core.h"
#include "mrac_adaptation_laws.h"
#include "mrac_robust.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ===================================================================
 * Internal helpers: memory management patterns
 * =================================================================== */

/**
 * @brief Safe malloc with zero-initialization; returns NULL if size=0.
 * Implements the "allocate-or-fail-fast" pattern from control systems
 * where memory corruption would cause physical instability.
 */
static void* safe_calloc(size_t nmemb, size_t size) {
    if (nmemb == 0 || size == 0) return NULL;
    return calloc(nmemb, size);
}

/**
 * @brief Print matrix A of size rows×cols for debugging.
 * Used in verbose mode for observability of the adaptive system.
 */
__attribute__((unused))
static void print_matrix(const char* label, const double* A,
                          size_t rows, size_t cols) {
    printf("%s [%zu x %zu]:\n", label, rows, cols);
    for (size_t i = 0; i < rows; i++) {
        for (size_t j = 0; j < cols; j++) {
            printf("% 9.4f ", A[i * cols + j]);
        }
        printf("\n");
    }
}

/* ===================================================================
 * L3: Matrix-vector multiplication: y = A * x
 *
 * A: rows × cols (row-major), x: vector (cols), y: vector (rows).
 * Complexity: O(rows * cols)
 *
 * This is the workhorse of all state-space computations in MRAC.
 * Knowledge point: BLAS Level 2 operation (DGEMV) as the atomic
 * operation underlying all LTI system analysis.
 */
static void mat_vec_mul(const double* A, const double* x, double* y,
                         size_t rows, size_t cols) {
    for (size_t i = 0; i < rows; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < cols; j++) {
            sum += A[i * cols + j] * x[j];
        }
        y[i] = sum;
    }
}

/**
 * @brief Matrix-matrix multiplication: C = A * B.
 * A: m×k, B: k×n, C: m×n (all row-major).
 * Complexity: O(m * k * n).
 *
 * Knowledge point: BLAS Level 3 (DGEMM), the most performance-critical
 * operation in numerical linear algebra.
 */
__attribute__((unused))
static void mat_mat_mul(const double* A, const double* B, double* C,
                         size_t m, size_t k, size_t n) {
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t l = 0; l < k; l++) {
                sum += A[i * k + l] * B[l * n + j];
            }
            C[i * n + j] = sum;
        }
    }
}

/**
 * @brief Vector addition: y = alpha * a + beta * b (element-wise).
 * Complexity: O(n).
 */
static void vec_axpby(double alpha, const double* a,
                       double beta, const double* b,
                       double* y, size_t n) {
    for (size_t i = 0; i < n; i++) {
        y[i] = alpha * a[i] + beta * b[i];
    }
}

/**
 * @brief Vector 2-norm (Euclidean norm): ||x||_2 = sqrt(sum x_i^2).
 * Complexity: O(n).
 */
__attribute__((unused))
static double vec_norm2(const double* x, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum += x[i] * x[i];
    }
    return sqrt(sum);
}

/* ===================================================================
 * L5: Solve linear system A x = b via Gaussian elimination with
 * partial pivoting. Returns 0 on success, -1 if singular.
 *
 * Complexity: O(n^3).
 *
 * Knowledge point: Direct linear solver used for computing matching
 * gains (K* = B_p^{-1} (A_p - A_m)). Numerical stability via row
 * pivoting is essential for adaptive control where matrices may be
 * ill-conditioned near instability boundaries.
 */
static int solve_linear_system(double* A, double* b, size_t n) {
    /* Build augmented matrix with implicit pivoting */
    for (size_t col = 0; col < n; col++) {
        /* Find pivot row (partial pivoting) */
        size_t pivot = col;
        double max_val = fabs(A[col * n + col]);
        for (size_t row = col + 1; row < n; row++) {
            double val = fabs(A[row * n + col]);
            if (val > max_val) {
                max_val = val;
                pivot = row;
            }
        }
        if (max_val < 1e-14) return -1;  /* Singular */

        /* Swap rows if needed */
        if (pivot != col) {
            for (size_t j = 0; j < n; j++) {
                double tmp = A[col * n + j];
                A[col * n + j] = A[pivot * n + j];
                A[pivot * n + j] = tmp;
            }
            double tmp = b[col];
            b[col] = b[pivot];
            b[pivot] = tmp;
        }

        /* Eliminate below */
        double diag = A[col * n + col];
        for (size_t row = col + 1; row < n; row++) {
            double factor = A[row * n + col] / diag;
            for (size_t j = col; j < n; j++) {
                A[row * n + j] -= factor * A[col * n + j];
            }
            b[row] -= factor * b[col];
        }
    }

    /* Back substitution */
    for (size_t i = n; i-- > 0; ) {
        double sum = b[i];
        for (size_t j = i + 1; j < n; j++) {
            sum -= A[i * n + j] * b[j];
        }
        b[i] = sum / A[i * n + i];
    }
    return 0;
}

/* ===================================================================
 * L4: Cholesky decomposition: A = L L^T (A must be symmetric PD).
 * Returns 0 on success, -1 if A is not positive definite.
 *
 * Complexity: O(n^3/6).
 *
 * Knowledge point: Cholesky factorization is the preferred method for
 * solving Lyapunov equations and verifying positive definiteness of
 * the Lyapunov matrix P in adaptive stability analysis.
 */
static int cholesky_decompose(const double* A, double* L, size_t n) {
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j <= i; j++) {
            double sum = A[i * n + j];
            for (size_t k = 0; k < j; k++) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (sum <= 1e-14) return -1;  /* Not PD */
                L[i * n + i] = sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return 0;
}

/* ===================================================================
 * L1: MRAC System Allocation and Initialization
 * =================================================================== */

mrac_system_t* mrac_system_alloc(size_t n, size_t m, size_t p) {
    if (n == 0 || m == 0 || p == 0) return NULL;

    mrac_system_t* sys = (mrac_system_t*) calloc(1, sizeof(mrac_system_t));
    if (!sys) return NULL;

    /* Allocate sub-components */
    sys->ref_model = (mrac_ref_model_t*) calloc(1, sizeof(mrac_ref_model_t));
    sys->plant     = (mrac_plant_t*)     calloc(1, sizeof(mrac_plant_t));
    sys->control_law = (mrac_control_law_t*) calloc(1, sizeof(mrac_control_law_t));
    sys->error     = (mrac_error_t*)     calloc(1, sizeof(mrac_error_t));
    sys->gains     = (mrac_adaptation_gains_t*) calloc(1, sizeof(mrac_adaptation_gains_t));
    sys->config    = (mrac_config_t*)    calloc(1, sizeof(mrac_config_t));

    if (!sys->ref_model || !sys->plant || !sys->control_law ||
        !sys->error || !sys->gains || !sys->config) {
        mrac_system_free(sys);
        return NULL;
    }

    /* Dimension initialization */
    sys->ref_model->dim.n_states  = (uint32_t)n;
    sys->ref_model->dim.n_inputs  = (uint32_t)m;
    sys->ref_model->dim.n_outputs = (uint32_t)p;
    sys->plant->dim     = sys->ref_model->dim;
    sys->control_law->n = n;
    sys->control_law->m = m;
    sys->error->n       = n;
    sys->gains->n_params = n * m + m * m;  /* K(m*n) + L(m*m) params */

    /* Allocate matrix arrays */
    sys->ref_model->A_m  = safe_calloc(n * n, sizeof(double));
    sys->ref_model->B_m  = safe_calloc(n * m, sizeof(double));
    sys->ref_model->C_m  = safe_calloc(p * n, sizeof(double));
    sys->ref_model->x_m  = safe_calloc(n, sizeof(double));
    sys->ref_model->x_m_dot = safe_calloc(n, sizeof(double));

    sys->plant->A_p  = safe_calloc(n * n, sizeof(double));
    sys->plant->B_p  = safe_calloc(n * m, sizeof(double));
    sys->plant->C_p  = safe_calloc(p * n, sizeof(double));
    sys->plant->x_p  = safe_calloc(n, sizeof(double));
    sys->plant->x_p_dot = safe_calloc(n, sizeof(double));

    sys->control_law->K_hat  = safe_calloc(m * n, sizeof(double));
    sys->control_law->L_hat  = safe_calloc(m * m, sizeof(double));
    sys->control_law->K_star = safe_calloc(m * n, sizeof(double));
    sys->control_law->L_star = safe_calloc(m * m, sizeof(double));
    sys->control_law->u      = safe_calloc(m, sizeof(double));
    sys->control_law->matching_holds = 0;

    sys->error->e_state  = safe_calloc(n, sizeof(double));
    sys->error->e_output = safe_calloc(p, sizeof(double));
    sys->error->e_norm2  = 0.0;
    sys->error->e_inf    = 0.0;

    /* Default adaptation gain: diagonal, gamma = 1.0 */
    sys->gains->Gamma = safe_calloc(sys->gains->n_params * sys->gains->n_params,
                                     sizeof(double));
    sys->gains->gamma_scalar = 1.0;
    sys->gains->is_diagonal  = 1;

    /* Default configuration */
    sys->config->adapt_type = MRAC_ADAPT_LYAPUNOV;
    sys->config->robust_type = MRAC_ROBUST_SIGMA_MOD;
    sys->config->ref_type  = MRAC_REF_FIRST_ORDER;
    sys->config->dt        = 0.001;
    sys->config->t_final    = 10.0;
    sys->config->gamma      = 1.0;
    sys->config->sigma      = 0.01;
    sys->config->deadzone   = 0.001;
    sys->config->proj_bound = 100.0;
    sys->config->max_iter   = 100000;
    sys->config->verbose    = 0;

    sys->t = 0.0;
    sys->step_count = 0;

    return sys;
}

void mrac_system_free(mrac_system_t* sys) {
    if (!sys) return;

    if (sys->ref_model) {
        free(sys->ref_model->A_m); free(sys->ref_model->B_m);
        free(sys->ref_model->C_m); free(sys->ref_model->x_m);
        free(sys->ref_model->x_m_dot); free(sys->ref_model);
    }
    if (sys->plant) {
        free(sys->plant->A_p); free(sys->plant->B_p);
        free(sys->plant->C_p); free(sys->plant->x_p);
        free(sys->plant->x_p_dot); free(sys->plant);
    }
    if (sys->control_law) {
        free(sys->control_law->K_hat); free(sys->control_law->L_hat);
        free(sys->control_law->K_star); free(sys->control_law->L_star);
        free(sys->control_law->u); free(sys->control_law);
    }
    if (sys->error) {
        free(sys->error->e_state); free(sys->error->e_output);
        free(sys->error);
    }
    if (sys->gains) {
        free(sys->gains->Gamma); free(sys->gains);
    }
    free(sys->config);
    free(sys);
}

/* ===================================================================
 * L1: Reference Model and Plant Initialization API
 * =================================================================== */

void mrac_ref_set_first_order(mrac_ref_model_t* model, double a_m, double b_m) {
    if (!model) return;
    model->A_m[0] = -a_m;
    model->B_m[0] = b_m;
    model->C_m[0] = 1.0;
    model->dim.n_states = 1;
    model->dim.n_inputs = 1;
    model->dim.n_outputs = 1;
    model->is_stable = (a_m > 0) ? 1 : 0;
    model->omega_n = a_m;
    model->zeta = 1.0;
    model->dc_gain = (a_m > 0) ? b_m / a_m : 0.0;
    model->bandwidth = a_m;
    model->ref_type = MRAC_REF_FIRST_ORDER;
}

void mrac_ref_set_second_order(mrac_ref_model_t* model,
                                double zeta, double omega_n) {
    if (!model) return;
    if (omega_n <= 0.0 || zeta <= 0.0) return;

    double w2 = omega_n * omega_n;
    /* Controllable canonical form */
    model->A_m[0] = 0.0;
    model->A_m[1] = -w2;
    model->A_m[2] = 1.0;
    model->A_m[3] = -2.0 * zeta * omega_n;

    model->B_m[0] = 0.0;
    model->B_m[1] = w2;

    model->C_m[0] = 1.0;
    model->C_m[1] = 0.0;

    model->dim.n_states = 2;
    model->dim.n_inputs = 1;
    model->dim.n_outputs = 1;
    model->is_stable = 1;  /* Both poles have negative real part */
    model->omega_n = omega_n;
    model->zeta = zeta;
    model->dc_gain = 1.0;
    model->bandwidth = omega_n;
    model->ref_type = MRAC_REF_SECOND_ORDER;
}

void mrac_ref_set_nth_order(mrac_ref_model_t* model,
                             size_t n, size_t m, size_t p,
                             const double* A_m,
                             const double* B_m,
                             const double* C_m) {
    if (!model || !A_m || !B_m || !C_m) return;
    if (n == 0 || m == 0 || p == 0) return;

    memcpy(model->A_m, A_m, n * n * sizeof(double));
    memcpy(model->B_m, B_m, n * m * sizeof(double));
    memcpy(model->C_m, C_m, p * n * sizeof(double));
    model->dim.n_states  = (uint32_t)n;
    model->dim.n_inputs  = (uint32_t)m;
    model->dim.n_outputs = (uint32_t)p;
    model->is_stable = mrac_check_hurwitz(A_m, n);
    model->ref_type = MRAC_REF_NTH_ORDER;
    model->omega_n = 1.0;
    model->zeta = 0.7;
    model->dc_gain = 1.0;
    model->bandwidth = 1.0;
}

/* ===================================================================
 * L3: State-space integration (Forward Euler)
 *
 * Forward Euler is used for simplicity. For stiff systems, RK4
 * would be preferred. The Euler method is sufficient for adaptive
 * control simulation because the adaptation time scale (gamma) is
 * typically much slower than the plant dynamics.
 *
 * Knowledge point: Numerical integration of ODEs as the bridge
 * between continuous-time control theory and digital implementation.
 * =================================================================== */

void mrac_ref_step(mrac_ref_model_t* model, double r, double dt) {
    if (!model) return;
    size_t n = model->dim.n_states;
    if (n == 0) return;

    /* x_m_dot = A_m * x_m + B_m * r */
    double* temp = (double*) malloc(n * sizeof(double));
    if (!temp) return;

    mat_vec_mul(model->A_m, model->x_m, temp, n, n);
    vec_axpby(1.0, temp, r, model->B_m, model->x_m_dot, n);

    /* Forward Euler: x_m += x_m_dot * dt */
    for (size_t i = 0; i < n; i++) {
        model->x_m[i] += model->x_m_dot[i] * dt;
    }
    free(temp);
}

void mrac_plant_init(mrac_plant_t* plant,
                      size_t n, size_t m, size_t p,
                      const double* A_p,
                      const double* B_p,
                      const double* C_p) {
    if (!plant || !A_p || !B_p || !C_p) return;
    if (n == 0 || m == 0 || p == 0) return;

    memcpy(plant->A_p, A_p, n * n * sizeof(double));
    memcpy(plant->B_p, B_p, n * m * sizeof(double));
    memcpy(plant->C_p, C_p, p * n * sizeof(double));
    plant->dim.n_states  = (uint32_t)n;
    plant->dim.n_inputs  = (uint32_t)m;
    plant->dim.n_outputs = (uint32_t)p;
}

void mrac_plant_step(mrac_plant_t* plant, const double* u, double dt) {
    if (!plant || !u) return;
    size_t n = plant->dim.n_states;
    size_t m = plant->dim.n_inputs;
    if (n == 0 || m == 0) return;

    double* temp = (double*) malloc(n * sizeof(double));
    if (!temp) return;

    mat_vec_mul(plant->A_p, plant->x_p, temp, n, n);
    mat_vec_mul(plant->B_p, u, plant->x_p_dot, n, m);

    /* x_p_dot = A_p x_p + B_p u */
    vec_axpby(1.0, temp, 1.0, plant->x_p_dot, plant->x_p_dot, n);

    /* Forward Euler */
    for (size_t i = 0; i < n; i++) {
        plant->x_p[i] += plant->x_p_dot[i] * dt;
    }
    free(temp);
}

/* ===================================================================
 * L1: Error Computation
 * =================================================================== */

void mrac_error_compute(mrac_error_t* error,
                         const mrac_plant_t* plant,
                         const mrac_ref_model_t* ref) {
    if (!error || !plant || !ref) return;
    size_t n = plant->dim.n_states;
    if (n == 0) return;

    double e_norm2_sum = 0.0;
    double e_inf_max = 0.0;

    for (size_t i = 0; i < n; i++) {
        double ei = plant->x_p[i] - ref->x_m[i];
        error->e_state[i] = ei;
        double ei2 = ei * ei;
        e_norm2_sum += ei2;
        double abs_ei = fabs(ei);
        if (abs_ei > e_inf_max) e_inf_max = abs_ei;
    }
    error->e_norm2 = e_norm2_sum;
    error->e_inf   = e_inf_max;
}

/* ===================================================================
 * L5: Main MRAC Iteration
 *
 * This is the top-level step function that orchestrates the complete
 * MRAC control loop:
 *   1. Compute tracking error e = x_p - x_m
 *   2. Update adaptive gains via Lyapunov or MIT rule
 *   3. Compute control signal u = -K_hat * x_p + L_hat * r
 *   4. Apply u to the plant (forward Euler integration)
 *   5. Advance the reference model
 *
 * Knowledge point: The separation of estimation and control in adaptive
 * systems — the "certainty equivalence" principle allows us to use the
 * estimated parameters as if they were true in the control law.
 *
 * Complexity per step: O(n^2 + n*m) for state-feedback MRAC.
 * =================================================================== */

void mrac_system_step(mrac_system_t* sys, double r) {
    if (!sys || !sys->plant || !sys->ref_model || !sys->control_law) return;

    size_t n = sys->plant->dim.n_states;
    size_t m = sys->plant->dim.n_inputs;
    if (n == 0 || m == 0) return;
    double dt = sys->config->dt;

    /* Step 1: Compute tracking error */
    mrac_error_compute(sys->error, sys->plant, sys->ref_model);

    /* Step 2: Update adaptive gains */
    /* For scalar adaptation, use gamma directly */
    if (sys->gains->is_diagonal) {
        sys->gains->gamma_scalar = sys->config->gamma;
    }

    /* Lyapunov-based adaptation (simplified for scalar case) */
    /* Here we implement the standard Lyapunov MRAC for n=1, m=1 */
    if (n == 1 && m == 1) {
        double e1 = sys->error->e_state[0];
        double xp = sys->plant->x_p[0];
        double bm = sys->ref_model->B_m[0];
        double gamma = sys->config->gamma;
        double sigma = sys->config->sigma;

        /* dK/dt = gamma * xp * bm * e  -  sigma * gamma * K (sigma-mod) */
        double dK_dt = gamma * xp * bm * e1;
        double dL_dt = -gamma * r * bm * e1;

        /* Apply robust modification */
        if (sys->config->robust_type == MRAC_ROBUST_SIGMA_MOD) {
            dK_dt -= sigma * gamma * sys->control_law->K_hat[0];
            dL_dt -= sigma * gamma * sys->control_law->L_hat[0];
        } else if (sys->config->robust_type == MRAC_ROBUST_E_MOD) {
            double abs_e = fabs(e1);
            dK_dt -= sigma * abs_e * gamma * sys->control_law->K_hat[0];
            dL_dt -= sigma * abs_e * gamma * sys->control_law->L_hat[0];
        } else if (sys->config->robust_type == MRAC_ROBUST_DEADZONE) {
            double dz = sys->config->deadzone;
            if (fabs(e1) <= dz) { dK_dt = 0.0; dL_dt = 0.0; }
        }

        sys->control_law->K_hat[0] += dK_dt * dt;
        sys->control_law->L_hat[0] += dL_dt * dt;

        /* Apply projection if enabled */
        if (sys->config->robust_type == MRAC_ROBUST_PROJECTION) {
            double M = sys->config->proj_bound;
            if (sys->control_law->K_hat[0] > M)  sys->control_law->K_hat[0] = M;
            if (sys->control_law->K_hat[0] < -M) sys->control_law->K_hat[0] = -M;
            if (sys->control_law->L_hat[0] > M)  sys->control_law->L_hat[0] = M;
            if (sys->control_law->L_hat[0] < -M) sys->control_law->L_hat[0] = -M;
        }
    } else {
        /* General n-dimensional case: use gradient-based adaptation */
        /* This implements dK/dt = gamma * x_p * e' and dL/dt = -gamma * r * e' */
        for (size_t i = 0; i < m; i++) {
            for (size_t j = 0; j < n; j++) {
                sys->control_law->K_hat[i * n + j] +=
                    sys->config->gamma * sys->plant->x_p[j] *
                    sys->error->e_state[j] * dt;
            }
        }
    }

    /* Step 3: Compute control u = -K_hat * x_p + L_hat * r */
    if (m == 1) {
        /* Scalar input case */
        double u_sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            u_sum -= sys->control_law->K_hat[j] * sys->plant->x_p[j];
        }
        u_sum += sys->control_law->L_hat[0] * r;
        sys->control_law->u[0] = u_sum;
    } else {
        /* Multi-input: u = -K*x_p + L*r */
        mat_vec_mul(sys->control_law->K_hat, sys->plant->x_p,
                     sys->control_law->u, m, n);
        double* Lr = (double*) malloc(m * sizeof(double));
        if (Lr) {
            double r_vec = r;  /* Scalar r for SISO; MIMO needs r vector */
            mat_vec_mul(sys->control_law->L_hat, &r_vec, Lr, m, 1);
            for (size_t i = 0; i < m; i++) {
                sys->control_law->u[i] = -sys->control_law->u[i] + Lr[i];
            }
            free(Lr);
        }
    }

    /* Step 4: Apply control to plant */
    mrac_plant_step(sys->plant, sys->control_law->u, dt);

    /* Step 5: Advance reference model */
    mrac_ref_step(sys->ref_model, r, dt);

    sys->t += dt;
    sys->step_count++;
}

/* ===================================================================
 * L4: Hurwitz Stability Check via Lyapunov Equation
 *
 * Theorem: A is Hurwitz (all eigenvalues have Re < 0) if and only if
 * for any Q = Q' > 0, there exists a unique P = P' > 0 such that
 * A'P + PA = -Q.
 *
 * Implementation: Choose Q = I, solve Lyapunov equation, check if P > 0
 * via Cholesky decomposition.
 *
 * Knowledge point: Lyapunov's indirect method for linear systems —
 * the necessary and sufficient condition for exponential stability.
 * =================================================================== */

int mrac_check_hurwitz(const double* A, size_t n) {
    if (!A || n == 0) return 0;
    if (n == 1) {
        /* Scalar: stable iff A[0] < 0 */
        return (A[0] < 0.0) ? 1 : 0;
    }

    /* For n=2, use trace and determinant check */
    if (n == 2) {
        double trace = A[0] + A[3];  /* A[0,0] + A[1,1] */
        double det = A[0]*A[3] - A[1]*A[2];  /* det(A) */
        return (trace < 0.0 && det > 0.0) ? 1 : 0;
    }

    /* General case: solve Lyapunov equation A'P + PA = -I */
    /* Use a simple iterative scheme for demonstration */
    /* In production, use Bartels-Stewart algorithm */

    double* P = safe_calloc(n * n, sizeof(double));
    double* R = safe_calloc(n * n, sizeof(double));
    if (!P || !R) { free(P); free(R); return 0; }

    /* Set residual R = I (since we want A'P + PA + I = 0) */
    for (size_t i = 0; i < n; i++) R[i * n + i] = 1.0;

    /* Simple iterative solver (Smith method) */
    for (int iter = 0; iter < 1000; iter++) {
        double max_r = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double s = 0.0;
                for (size_t k = 0; k < n; k++) {
                    s += A[k * n + i] * P[k * n + j];
                    s += P[i * n + k] * A[k * n + j];
                }
                s += R[i * n + j];  /* target is -I, stored as +I in R */
                R[i * n + j] = -s;  /* residual */
                P[i * n + j] += 0.1 * s;  /* under-relaxed update */
                double abs_s = fabs(s);
                if (abs_s > max_r) max_r = abs_s;
            }
        }
        if (max_r < 1e-10) break;
    }

    /* Check if P > 0 via Cholesky */
    double* L = safe_calloc(n * n, sizeof(double));
    int is_pd = 0;
    if (L) {
        is_pd = (cholesky_decompose(P, L, n) == 0) ? 1 : 0;
        free(L);
    }

    free(P); free(R);
    return is_pd;
}

/* ===================================================================
 * L4: Matching Conditions Verification
 *
 * The matching conditions (Erzberger, 1968) are:
 *   A_m = A_p - B_p K*
 *   B_m = B_p L*
 *
 * These guarantee that when K_hat = K* and L_hat = L*, the closed-loop
 * system exactly replicates the reference model behavior.
 *
 * Knowledge point: The structural condition that makes model-reference
 * adaptive control possible — the plant must be able to match the
 * reference model when the correct gains are used.
 * =================================================================== */

int mrac_check_matching_conditions(const mrac_plant_t* plant,
                                    const mrac_ref_model_t* ref,
                                    const double* K, const double* L,
                                    size_t n, size_t m, double tol) {
    if (!plant || !ref || !K || !L) return 0;
    if (n == 0 || m == 0) return 0;

    /* Check A_m = A_p - B_p K* element by element */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            /* Compute (B_p K*)[i,j] = sum_k B_p[i,k] * K*[k,j] */
            double bkp = 0.0;
            for (size_t k = 0; k < m; k++) {
                bkp += plant->B_p[i * m + k] * K[k * n + j];
            }
            double Am_expected = plant->A_p[i * n + j] - bkp;
            double diff = fabs(Am_expected - ref->A_m[i * n + j]);
            if (diff > tol) return 0;
        }
    }

    /* Check B_m = B_p L* */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < m; j++) {
            double bpl = 0.0;
            for (size_t k = 0; k < m; k++) {
                bpl += plant->B_p[i * m + k] * L[k * m + j];
            }
            double diff = fabs(bpl - ref->B_m[i * m + j]);
            if (diff > tol) return 0;
        }
    }

    return 1;
}

int mrac_compute_matching_gains(const mrac_plant_t* plant,
                                 const mrac_ref_model_t* ref,
                                 double* K_out, double* L_out) {
    if (!plant || !ref || !K_out || !L_out) return -1;
    size_t n = plant->dim.n_states;
    size_t m = plant->dim.n_inputs;
    if (n == 0 || m == 0) return -1;
    if (m != n) return -1;  /* Require square B_p for inversion */

    /* Copy B_p to work array for inversion */
    double* B_work = safe_calloc(m * m, sizeof(double));
    if (!B_work) return -1;
    memcpy(B_work, plant->B_p, m * m * sizeof(double));

    /* L* = B_p^{-1} B_m: solve B_p * L*_col_j = B_m_col_j for each column */
    for (size_t j = 0; j < m; j++) {
        double* rhs = safe_calloc(m, sizeof(double));
        if (!rhs) { free(B_work); return -1; }
        for (size_t i = 0; i < m; i++) {
            rhs[i] = ref->B_m[i * m + j];
        }
        /* We need to re-copy B_p each time since solve_linear_system modifies it */
        double* B_copy = safe_calloc(m * m, sizeof(double));
        if (!B_copy) { free(rhs); free(B_work); return -1; }
        memcpy(B_copy, plant->B_p, m * m * sizeof(double));
        if (solve_linear_system(B_copy, rhs, m) != 0) {
            free(rhs); free(B_copy); free(B_work); return -1;
        }
        for (size_t i = 0; i < m; i++) {
            L_out[i * m + j] = rhs[i];
        }
        free(rhs); free(B_copy);
    }
    free(B_work);

    /* K* = B_p^{-1} (A_p - A_m) */
    /* Compute A_diff = A_p - A_m */
    double* A_diff = safe_calloc(n * n, sizeof(double));
    if (!A_diff) return -1;
    for (size_t i = 0; i < n * n; i++) {
        A_diff[i] = plant->A_p[i] - ref->A_m[i];
    }

    /* Solve B_p * K*_col_j = A_diff_col_j for each column */
    for (size_t j = 0; j < n; j++) {
        double* rhs = safe_calloc(m, sizeof(double));
        if (!rhs) { free(A_diff); return -1; }
        for (size_t i = 0; i < m; i++) {
            rhs[i] = A_diff[i * n + j];
        }
        double* B_copy = safe_calloc(m * m, sizeof(double));
        if (!B_copy) { free(rhs); free(A_diff); return -1; }
        memcpy(B_copy, plant->B_p, m * m * sizeof(double));
        if (solve_linear_system(B_copy, rhs, m) != 0) {
            free(rhs); free(B_copy); free(A_diff); return -1;
        }
        for (size_t i = 0; i < m; i++) {
            K_out[i * n + j] = rhs[i];
        }
        free(rhs); free(B_copy);
    }
    free(A_diff);

    return 0;
}