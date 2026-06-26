#ifndef MIMO_CORE_H
#define MIMO_CORE_H

#include <stdbool.h>
#include <stddef.h>

/*
 * Multivariable Adaptive Control — Core Types and Definitions
 *
 * References:
 *   Ioannou & Sun (1996). Robust Adaptive Control. Prentice Hall.
 *   Astrom & Wittenmark (1995). Adaptive Control, 2nd ed. Addison-Wesley.
 *   Narendra & Annaswamy (1989). Stable Adaptive Systems. Prentice Hall.
 *   Tao (2003). Adaptive Control Design and Analysis. Wiley.
 *   Sastry & Bodson (1989). Adaptive Control: Stability, Convergence, Robustness.
 */

#define MIMO_MAX_INPUTS  16
#define MIMO_MAX_OUTPUTS 16
#define MIMO_MAX_STATES  64
#define MIMO_MAX_ORDER   12
#define MIMO_MAX_HISTORY 5000

/* ---- Enumerations ---- */

typedef enum {
    MIMO_STRATEGY_DIRECT_MRAC    = 0,
    MIMO_STRATEGY_INDIRECT_MRAC  = 1,
    MIMO_STRATEGY_STR_EXPLICIT   = 2,
    MIMO_STRATEGY_STR_IMPLICIT   = 3,
    MIMO_STRATEGY_APPC           = 4,
    MIMO_STRATEGY_L1_ADAPTIVE    = 5
} MimoStrategy;

typedef enum {
    MIMO_EST_RLS             = 0,
    MIMO_EST_GRADIENT        = 1,
    MIMO_EST_RLS_FORG        = 2,
    MIMO_EST_RLS_RESET       = 3,
    MIMO_EST_NORMALIZED_GRAD = 4,
    MIMO_EST_PROJECTION      = 5
} MimoEstimator;

typedef enum {
    MIMO_ROBUST_NONE       = 0,
    MIMO_ROBUST_SIGMA      = 1,
    MIMO_ROBUST_E_MOD      = 2,
    MIMO_ROBUST_DEADZONE   = 3,
    MIMO_ROBUST_PROJECTION = 4,
    MIMO_ROBUST_EPSILON    = 5
} MimoRobustMod;

typedef enum {
    MIMO_COUPLING_NONE     = 0,
    MIMO_COUPLING_WEAK     = 1,
    MIMO_COUPLING_MODERATE = 2,
    MIMO_COUPLING_STRONG   = 3,
    MIMO_COUPLING_SINGULAR = 4
} MimoCouplingClass;

typedef enum {
    MIMO_SYSTYPE_SQUARE      = 0,
    MIMO_SYSTYPE_FAT         = 1,
    MIMO_SYSTYPE_TALL        = 2,
    MIMO_SYSTYPE_NONINTERACT = 3
} MimoSystemType;

/* ---- Complex Number ---- */
typedef struct { double re; double im; } MimoComplex;

/* ---- Transfer Function Element G_ij(s) ---- */
typedef struct {
    double num_coeff[MIMO_MAX_ORDER + 1];
    double den_coeff[MIMO_MAX_ORDER + 1];
    int num_order;
    int den_order;
    double delay;
} MimoTransferFn;

/* ---- Transfer Function Matrix G(s) = [G_ij(s)] ---- */
typedef struct {
    MimoTransferFn** elements;
    int m; int p;
} MimoTransferMatrix;

/* ---- State-Space: dx/dt = Ax + Bu, y = Cx + Du ---- */
typedef struct {
    double* A; double* B; double* C; double* D;
    double* x; double* u; double* y;
    int n; int m; int p;
    bool dt; double Ts;
} MimoStateSpace;

/* ---- Relative Gain Array (Bristol, 1966) ---- */
typedef struct {
    double** matrix; int m;
} MimoRGA;

/* ---- Dynamic Interaction Analysis ---- */
typedef struct {
    double** steady_state; double** dynamic;
    double*** freq_response; int n_freqs;
    double* omega; int m;
} MimoInteraction;

/* ---- Adaptive Parameter Vector ---- */
typedef struct {
    double* theta; double* theta_dot;
    double* theta_min; double* theta_max;
    double* theta_true;
    int n_params; double epsilon; double dt;
} MimoAdaptiveParams;

/* ---- MIMO Adaptive Controller (Unified) ---- */
typedef struct {
    MimoStateSpace* plant;
    MimoStateSpace* reference;
    MimoStateSpace* observer;
    MimoStrategy strategy;
    MimoEstimator estimator_type;
    MimoRobustMod robust_mod;
    MimoSystemType sys_type;
    int n; int m; int p; int n_params;
    MimoAdaptiveParams* params;
    double* Kx; double* Kr;
    double* decoupling_matrix;
    MimoRGA* rga; MimoInteraction* interaction;
    MimoCouplingClass coupling_class;
    double ni_index;
    double* r; double* control; double* error; double* filtered_error;
    double adapt_gain; double sigma; double deadzone;
    double forgetting_factor; double e_mod_gain; double projection_radius;
    double tracking_error_norm; double parameter_error_norm;
    double convergence_rate;
    bool is_stable; bool parameters_converged;
    double* output_history; double* input_history; double* param_history;
    int history_len; int max_history;
} MimoAdaptiveControl;

/* ---- Core MIMO Functions ---- */
MimoStateSpace* mimo_ss_create(int n, int m, int p, bool discrete, double Ts);
void mimo_ss_free(MimoStateSpace* sys);
void mimo_ss_set_A(MimoStateSpace* sys, const double* A_data);
void mimo_ss_set_B(MimoStateSpace* sys, const double* B_data);
void mimo_ss_set_C(MimoStateSpace* sys, const double* C_data);
void mimo_ss_set_D(MimoStateSpace* sys, const double* D_data);
void mimo_ss_step(MimoStateSpace* sys);
void mimo_ss_output(MimoStateSpace* sys);
bool mimo_ss_is_controllable(const MimoStateSpace* sys);
bool mimo_ss_is_observable(const MimoStateSpace* sys);
int mimo_ss_controllability_gramian(const MimoStateSpace* sys, double* Wc);
int mimo_ss_observability_gramian(const MimoStateSpace* sys, double* Wo);
int mimo_eigenvalues(const double* A, int n, double* evals_re, double* evals_im);
bool mimo_is_spr(const double* A, int n, const double* B, const double* C, int m);
MimoRGA* mimo_rga_compute(const MimoStateSpace* sys);
double mimo_niederlinski_index(const MimoStateSpace* sys);
MimoCouplingClass mimo_classify_coupling(const MimoRGA* rga);
void mimo_rga_print(const MimoRGA* rga);
void mimo_rga_free(MimoRGA* rga);
MimoInteraction* mimo_interaction_analyze(const MimoStateSpace* sys, const double* omega, int n_freqs);
void mimo_interaction_free(MimoInteraction* ia);
MimoAdaptiveControl* mimo_ac_create(int n, int m, int p);
void mimo_ac_init(MimoAdaptiveControl* ac, MimoStrategy strategy, MimoEstimator est, MimoRobustMod robust);
void mimo_ac_free(MimoAdaptiveControl* ac);
void mimo_ac_set_reference_model(MimoAdaptiveControl* ac, double bandwidth);
int mimo_ac_update(MimoAdaptiveControl* ac, const double* ref, double dt);
void mimo_ac_compute_control(MimoAdaptiveControl* ac);
void mimo_ac_simulate(MimoAdaptiveControl* ac, const double* ref_seq, int steps, double dt);
void mimo_ac_print(const MimoAdaptiveControl* ac);

/* ---- Linear Algebra Utilities ---- */
void mimo_mat_vec_mul(const double* A, int m, int n, const double* x, double* y);
void mimo_mat_mul(const double* A, int m, int k, const double* B, int k2, int n, double* C);
void mimo_mat_add(const double* A, const double* B, int m, int n, double* C);
void mimo_mat_sub(const double* A, const double* B, int m, int n, double* C);
void mimo_mat_transpose(const double* A, int m, int n, double* B);
int mimo_mat_inverse(const double* A, int n, double* A_inv);
double mimo_mat_determinant(const double* A, int n);
double mimo_mat_cond(const double* A, int n);
int mimo_linear_solve(const double* A, int n, const double* b, double* x);
double mimo_vec_norm(const double* v, int n);
double mimo_vec_dot(const double* a, const double* b, int n);
double mimo_mat_frobenius(const double* A, int m, int n);
void mimo_mat_identity(double* A, int n);
void mimo_mat_print(const char* label, const double* A, int m, int n);
int mimo_lyapunov_solve(const double* A, int n, const double* Q, double* P);
bool mimo_is_hurwitz(const double* A, int n);
int mimo_minimal_order(const MimoStateSpace* sys);
int mimo_balanced_truncation(const MimoStateSpace* sys, int target_order, MimoStateSpace* reduced);

#endif /* MIMO_CORE_H */
