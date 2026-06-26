/**
 * @file pe_core.h
 * @brief Persistent Excitation — Core Definitions and Data Structures
 *
 * Persistent Excitation (PE) is a fundamental condition in adaptive control
 * and system identification that ensures parameter estimates converge to
 * their true values. A signal is "persistently exciting" if it contains
 * sufficient frequency content to excite all modes of the system being identified.
 *
 * Reference: Åström & Wittenmark, "Adaptive Control" (2013), Ch. 3
 *            Narendra & Annaswamy, "Stable Adaptive Systems" (1987), Ch. 2
 *
 * Knowledge Level: L1 — Definitions
 */

#ifndef PE_CORE_H
#define PE_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* ─── L1: Core Type Definitions ─────────────────────────────────────────── */

/**
 * @brief PE condition type — continuous or discrete time.
 * Knowledge: The PE condition depends on whether the system evolves in
 * continuous time (integration) or discrete time (summation).
 */
typedef enum {
    PE_TIME_CONTINUOUS = 0,  /**< ∫_t^{t+T} φ(τ)φ(τ)^T dτ ≥ αI      */
    PE_TIME_DISCRETE   = 1,  /**< Σ_{k}^{k+N-1} φ(k)φ(k)^T ≥ αI       */
} pe_time_domain_t;

/**
 * @brief PE verification method enumeration.
 * Knowledge: Multiple approaches exist to verify PE — eigenvalue method,
 * condition number, spectral line counting, determinant ratio.
 */
typedef enum {
    PE_METHOD_EIGENVALUE      = 0,  /**< Minimum eigenvalue test              */
    PE_METHOD_CONDITION       = 1,  /**< Condition number threshold           */
    PE_METHOD_DETERMINANT     = 2,  /**< Determinant-to-trace ratio           */
    PE_METHOD_SPECTRAL_LINES  = 3,  /**< Frequency-domain spectral counting   */
    PE_METHOD_RECURSIVE       = 4,  /**< Recursive information matrix update   */
} pe_method_t;

/**
 * @brief PE signal type for excitation design.
 * Knowledge: Different signal classes provide different excitation orders.
 */
typedef enum {
    PE_SIGNAL_SINUSOIDAL_SUM  = 0,  /**< Sum of sinusoids u(t)=ΣA_i sin(ω_it+φ_i) */
    PE_SIGNAL_PRBS            = 1,  /**< Pseudo-Random Binary Sequence            */
    PE_SIGNAL_CHIRP           = 2,  /**< Linear/logarithmic frequency sweep        */
    PE_SIGNAL_MULTISINE       = 3,  /**< Multisine with phase optimization         */
    PE_SIGNAL_WHITE_NOISE     = 4,  /**< Band-limited white noise                  */
} pe_signal_type_t;

/**
 * @brief Persistent Excitation condition parameters.
 *
 * A bounded signal φ(t) ∈ R^n is Persistently Exciting (PE) of order m
 * if there exist constants α > 0, T₀ > 0 such that:
 *   ∫_t^{t+T₀} φ(τ)φ(τ)^T dτ ≥ α I_p    (continuous-time)
 *   Σ_{k=k₀}^{k₀+N₀-1} φ(k)φ(k)^T ≥ α I_p  (discrete-time)
 * for all t ≥ 0 (or all k₀ ≥ 0), where p = dim(φ).
 *
 * Reference: Anderson (1977), "Exponential stability of linear equations
 * arising in adaptive identification"
 */
typedef struct {
    double alpha;           /**< PE level constant (> 0 if PE holds)            */
    double T0;              /**< Window length (time or samples)                */
    int    signal_order;    /**< Order of excitation n                          */
    int    signal_dim;      /**< Dimension of regression vector p               */
    pe_time_domain_t domain;/**< Continuous or discrete time                    */
    double lambda_min;      /**< Computed minimum eigenvalue of information matrix */
    double lambda_max;      /**< Computed maximum eigenvalue                    */
    int    is_satisfied;    /**< 1 if PE condition holds, 0 otherwise           */
} pe_condition_t;

/**
 * @brief Persistent Excitation information matrix.
 *
 * The information matrix is the core mathematical object in PE analysis:
 *   R(t) = ∫_0^t φ(τ)φ(τ)^T dτ    (continuous)
 *   R(k) = Σ_{i=0}^{k-1} φ(i)φ(i)^T  (discrete)
 *
 * Key properties:
 * - R(t) is symmetric positive semi-definite
 * - PE holds iff R(t+T₀) - R(t) ≥ αI for all t
 * - λ_min(R(t)) → ∞ as t → ∞ is necessary for PE
 *
 * Reference: Ljung, "System Identification: Theory for the User" (1999), Ch. 7
 */
typedef struct {
    double *data;           /**< Matrix storage (row-major, size dim×dim)       */
    int     dim;            /**< Dimension of regression vector                 */
    double  trace;          /**< Trace of the matrix (= cumulative signal energy) */
    double  determinant;    /**< Determinant (measure of data spread)            */
    double  condition_num;  /**< Condition number κ = λ_max / λ_min              */
    int64_t sample_count;   /**< Number of samples accumulated                  */
} pe_information_matrix_t;

/**
 * @brief Regression vector — the signal whose PE property is tested.
 *
 * In adaptive control, φ(t) typically contains:
 * - Past outputs:  y(t-1), y(t-2), ..., y(t-n_a)
 * - Past inputs:   u(t-1), u(t-2), ..., u(t-n_b)
 * - Reference:     r(t)
 * - Filtered signals: various filtered versions
 *
 * The dimension of φ is typically n = n_a + n_b (for ARX models).
 */
typedef struct {
    double *components;     /**< Vector components of dimension dim             */
    int     dim;            /**< Dimension of the regression vector             */
    double  timestamp;      /**< Time stamp of this sample                      */
} pe_regressor_t;

/**
 * @brief PE verification result with detailed diagnostics.
 *
 * Beyond the binary PE/non-PE verdict, we report:
 * - The effective excitation order
 * - The information matrix eigenvalues
 * - The recommended window size
 * - Spectral richness metrics
 */
typedef struct {
    pe_condition_t condition;       /**< Core PE condition parameters           */
    pe_method_t    method_used;     /**< Which verification method              */
    double        *eigenvalues;     /**< All eigenvalues of information matrix   */
    int            eigenvalue_count;/**< Number of eigenvalues                   */
    double         spectral_richness;/**< Number of effective spectral lines     */
    double         recommended_alpha;/**< Recommended α for given window         */
    double         convergence_rate;/**< Estimated exponential convergence rate  */
    int            pe_holds;        /**< Final verdict: 1 = PE satisfied        */
} pe_verification_result_t;

/**
 * @brief PE signal specification for designing excitation inputs.
 *
 * The design of PE signals involves selecting:
 * - Signal type (sum of sinusoids, PRBS, etc.)
 * - Desired excitation order
 * - Amplitude constraints
 * - Frequency range
 *
 * Theorem: A sum of m sinusoids with distinct frequencies provides
 * PE of order 2m (continuous-time) or 2m+1 (discrete-time).
 *
 * Reference: Boyd & Sastry (1986), "Necessary and sufficient conditions
 * for parameter convergence in adaptive control"
 */
typedef struct {
    pe_signal_type_t type;          /**< Signal type                           */
    int    excitation_order;        /**< Desired PE order n                    */
    double amplitude;               /**< Peak amplitude                        */
    double freq_min;                /**< Minimum frequency [rad/s]             */
    double freq_max;                /**< Maximum frequency [rad/s]             */
    double sample_time;             /**< Sampling interval (0 = continuous)    */
    int    num_components;          /**< Number of sinusoids or shift reg bits */
    double *frequencies;            /**< Array of component frequencies         */
    double *phases;                 /**< Array of component phases              */
    double *amplitudes;             /**< Array of component amplitudes          */
} pe_signal_spec_t;

/* ─── Core API Function Declarations ─────────────────────────────────────── */

/* L1/L2: Data structure init/free */
void pe_condition_init(pe_condition_t *cond, int signal_order, int signal_dim,
                       pe_time_domain_t domain);
int  pe_condition_evaluate(pe_condition_t *cond, const pe_information_matrix_t *im,
                           double alpha);
int  pe_information_matrix_init(pe_information_matrix_t *im, int dim);
void pe_information_matrix_free(pe_information_matrix_t *im);
void pe_information_matrix_reset(pe_information_matrix_t *im);
void pe_information_matrix_update_rank1(pe_information_matrix_t *im,
                                         const double *phi);
int  pe_information_matrix_build(pe_information_matrix_t *im,
                                  const pe_regressor_t *regressors, int num);
double pe_information_matrix_get(const pe_information_matrix_t *im, int i, int j);
void pe_information_matrix_copy_to(const pe_information_matrix_t *im, double *dest);
void pe_information_matrix_update_condition(pe_information_matrix_t *im);
int  pe_regressor_init(pe_regressor_t *reg, int dim);
void pe_regressor_free(pe_regressor_t *reg);
void pe_verification_result_init(pe_verification_result_t *result);
void pe_verification_result_free(pe_verification_result_t *result);
void pe_signal_spec_init(pe_signal_spec_t *spec, pe_signal_type_t type);
void pe_signal_spec_free(pe_signal_spec_t *spec);

/* L3: Linear algebra utilities */
void   pe_matrix_vector_mul(const double *A, const double *x, double *y, int dim);
double pe_vector_dot(const double *x, const double *y, int n);
double pe_vector_norm(const double *x, int n);
int    pe_vector_normalize(double *x, int n);
double pe_matrix_trace(const double *A, int n);
double pe_matrix_determinant(double *A, int n);
double pe_matrix_determinant_safe(const double *A, int n);
double pe_condition_number(double lambda_min, double lambda_max);
int    pe_symmetric_power_iteration(const double *A, int dim, double *eigenvalue);
int    pe_symmetric_eigenvalues_full(const double *A, int dim, double *eigenvalues);

#endif /* PE_CORE_H */
