/**
 * mrac_core.h — Core Definitions for Model Reference Adaptive Control (MRAC)
 *
 * This header defines the fundamental data structures and type definitions
 * for Model Reference Adaptive Control systems, covering L1 (Definitions)
 * and L3 (Mathematical Structures) of the knowledge hierarchy.
 *
 * Reference textbooks:
 *   - Astrom & Wittenmark, "Adaptive Control" (2nd ed., 2013), Ch 5
 *   - Ioannou & Sun, "Robust Adaptive Control" (1996), Ch 4
 *   - Narendra & Annaswamy, "Stable Adaptive Systems" (1989), Ch 3
 *   - Slotine & Li, "Applied Nonlinear Control" (1991), Ch 8
 */

#ifndef MRAC_CORE_H
#define MRAC_CORE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Core Definitions — Typedefs and Structs
 * --------------------------------------------------------------------------- */

/** @brief Scalar representation of a continuous-time signal x(t). */
typedef double mrac_signal_t;

/** @brief Time value in seconds (continuous-time domain). */
typedef double mrac_time_t;

/* L2: Core Concept Enumerations (must precede struct definitions) */

typedef enum {
    MRAC_ADAPT_MIT_RULE,
    MRAC_ADAPT_LYAPUNOV,
    MRAC_ADAPT_GRADIENT_DESCENT,
    MRAC_ADAPT_RECURSIVE_LS,
    MRAC_ADAPT_COMPOSITE,
    MRAC_ADAPT_LQG_BASED
} mrac_adaptation_type_t;

typedef enum {
    MRAC_ROBUST_NONE,
    MRAC_ROBUST_SIGMA_MOD,
    MRAC_ROBUST_E_MOD,
    MRAC_ROBUST_DEADZONE,
    MRAC_ROBUST_PROJECTION,
    MRAC_ROBUST_NORMALIZATION,
    MRAC_ROBUST_HYBRID_SIGMA_E
} mrac_robust_type_t;

typedef enum {
    MRAC_REF_FIRST_ORDER,
    MRAC_REF_SECOND_ORDER,
    MRAC_REF_NTH_ORDER,
    MRAC_REF_INTEGRATOR_CHAIN
} mrac_ref_model_type_t;

/**
 * @brief Dynamic system order descriptor.
 */
typedef struct {
    uint32_t n_states;
    uint32_t n_inputs;
    uint32_t n_outputs;
} mrac_system_order_t;

/**
 * @brief Reference Model — defines the desired closed-loop behavior.
 *
 *   dx_m/dt = A_m x_m(t) + B_m r(t)
 *   y_m(t) = C_m x_m(t)
 *
 * Stability condition: A_m is Hurwitz (all eigenvalues have Re < 0).
 */
typedef struct {
    mrac_system_order_t  dim;
    double*              A_m;
    double*              B_m;
    double*              C_m;
    double*              x_m;
    double*              x_m_dot;
    int                  is_stable;
    mrac_ref_model_type_t ref_type;
    double               omega_n;    /**< Natural frequency for analysis */
    double               zeta;       /**< Damping ratio for 2nd order models */
    double               dc_gain;    /**< DC gain of the reference model */
    double               rise_time;  /**< 10-90% rise time estimate */
    double               bandwidth;  /**< -3dB bandwidth (rad/s) */
    double               phase_margin; /**< Phase margin at crossover */
} mrac_ref_model_t;

/**
 * @brief Plant Model — the unknown physical system.
 *
 *   dx_p/dt = A_p x_p(t) + B_p u(t)
 *   y_p(t) = C_p x_p(t)
 */
typedef struct {
    mrac_system_order_t dim;
    double*            A_p;
    double*            B_p;
    double*            C_p;
    double*            x_p;
    double*            x_p_dot;
    double             relative_degree;
} mrac_plant_t;

/**
 * @brief Control Law — adaptive feedback structure.
 *   u(t) = -K_hat(t) x_p(t) + L_hat(t) r(t)
 */
typedef struct {
    size_t             n;
    size_t             m;
    double*            K_hat;
    double*            L_hat;
    double*            K_star;
    double*            L_star;
    double*            u;
    int                matching_holds;
} mrac_control_law_t;

/**
 * @brief Tracking Error.
 *   e(t) = x_p(t) - x_m(t)
 */
typedef struct {
    size_t             n;
    double*            e_state;
    double*            e_output;
    double             e_norm2;
    double             e_inf;
} mrac_error_t;

/**
 * @brief Adaptation Gains.
 */
typedef struct {
    size_t             n_params;
    double*            Gamma;
    double             gamma_scalar;
    int                is_diagonal;
} mrac_adaptation_gains_t;

/* L2: Solver Configuration */

typedef struct {
    mrac_adaptation_type_t adapt_type;
    mrac_robust_type_t     robust_type;
    mrac_ref_model_type_t  ref_type;
    double                 dt;
    double                 t_final;
    double                 gamma;
    double                 sigma;
    double                 deadzone;
    double                 proj_bound;
    int                    max_iter;
    int                    verbose;
} mrac_config_t;

typedef struct {
    mrac_ref_model_t*      ref_model;
    mrac_plant_t*          plant;
    mrac_control_law_t*    control_law;
    mrac_error_t*          error;
    mrac_adaptation_gains_t* gains;
    mrac_config_t*         config;
    mrac_time_t            t;
    uint64_t               step_count;
} mrac_system_t;

/* L4: Convergence categories for Barbalat analysis */

typedef enum {
    MRAC_CONVERGENCE_ASYMPTOTIC,
    MRAC_CONVERGENCE_EXPONENTIAL,
    MRAC_CONVERGENCE_BOUNDED,
    MRAC_CONVERGENCE_UNKNOWN
} mrac_convergence_t;

/* Core API Prototypes */

mrac_system_t* mrac_system_alloc(size_t n, size_t m, size_t p);
void mrac_system_free(mrac_system_t* sys);
void mrac_ref_set_first_order(mrac_ref_model_t* model, double a_m, double b_m);
void mrac_ref_set_second_order(mrac_ref_model_t* model, double zeta, double omega_n);
void mrac_ref_set_nth_order(mrac_ref_model_t* model,
                             size_t n, size_t m, size_t p,
                             const double* A_m, const double* B_m, const double* C_m);
void mrac_ref_step(mrac_ref_model_t* model, double r, double dt);
void mrac_plant_init(mrac_plant_t* plant,
                      size_t n, size_t m, size_t p,
                      const double* A_p, const double* B_p, const double* C_p);
void mrac_plant_step(mrac_plant_t* plant, const double* u, double dt);
void mrac_error_compute(mrac_error_t* error,
                         const mrac_plant_t* plant,
                         const mrac_ref_model_t* ref);
void mrac_system_step(mrac_system_t* sys, double r);
int mrac_check_hurwitz(const double* A, size_t n);
int mrac_check_matching_conditions(const mrac_plant_t* plant,
                                    const mrac_ref_model_t* ref,
                                    const double* K, const double* L,
                                    size_t n, size_t m, double tol);
int mrac_compute_matching_gains(const mrac_plant_t* plant,
                                 const mrac_ref_model_t* ref,
                                 double* K_out, double* L_out);

#ifdef __cplusplus
}
#endif

#endif /* MRAC_CORE_H */