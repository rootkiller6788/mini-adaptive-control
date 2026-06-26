import os

base = r"F:\nano-everything\mini-complex-control-theory\14. mini-adaptive-control\mini-robust-adaptive-control"

def w(relpath, content):
    full = os.path.join(base, relpath)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as f:
        f.write(content)
    return content.count("\n")

total = 0

# ===== include/rac_core.h =====
total += w("include/rac_core.h", """#ifndef RAC_CORE_H
#define RAC_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <math.h>

/*
 * Robust Adaptive Control (RAC) - Core Types and API
 *
 * Foundational references:
 *   Ioannou & Kokotovic (1983, 1992) - Robust redesign of adaptive control
 *   Narendra & Annaswamy (1989)      - Stable Adaptive Systems
 *   Astrom & Wittenmark (2013)       - Adaptive Control, 2nd Ed.
 *   Krstic, Kanellakopoulos, Kokotovic (1995) - Nonlinear & Adaptive Control
 *   Tao (2003)                       - Adaptive Control Design and Analysis
 *   Sastry & Bodson (1989)           - Adaptive Control: Stability, Convergence
 *   Hovakimyan & Cao (2010)          - L1 Adaptive Control Theory
 *   Slotine & Li (1991)              - Applied Nonlinear Control
 */

/* ===========================================================================
 * L1: Core Definitions - System/Parameter/Controller type taxonomy
 * =========================================================================== */

/** System classification based on structure and relative degree */
typedef enum {
    RAC_SISO_FIRST_ORDER = 1,
    RAC_SISO_SECOND_ORDER = 2,
    RAC_SISO_NTH_ORDER = 3,
    RAC_MIMO_SQUARE = 4,
    RAC_MIMO_RECTANGULAR = 5,
    RAC_STRICT_FEEDBACK = 6,
    RAC_PURE_FEEDBACK = 7
} RACSystemClass;

/** Uncertainty taxonomy covering all robustness challenges */
typedef enum {
    RAC_PARAMETRIC_UNCERTAINTY = 0,
    RAC_UNMODELED_DYNAMICS = 1,
    RAC_DISTURBANCE_BOUNDED = 2,
    RAC_DISTURBANCE_L2 = 3,
    RAC_MEASUREMENT_NOISE = 4,
    RAC_TIME_VARYING_PARAM = 5,
    RAC_HYSTERESIS_NONLINEARITY = 6,
    RAC_DEADZONE_NONLINEARITY = 7,
    RAC_SATURATION = 8,
    RAC_BACKLASH = 9
} RACUncertaintyType;

/** Robust modification strategies (L5 algorithm taxonomy) */
typedef enum {
    RAC_MOD_NONE = 0,
    RAC_MOD_SIGMA = 1,
    RAC_MOD_E_MOD = 2,
    RAC_MOD_SWITCHING_SIGMA = 3,
    RAC_MOD_PROJECTION = 4,
    RAC_MOD_DEADZONE = 5,
    RAC_MOD_NORMALIZATION = 6,
    RAC_MOD_LEAKAGE = 7,
    RAC_MOD_BOUNDED_GAIN_FORGETTING = 8,
    RAC_MOD_COMPOSITE_SIGMA_E = 9
} RACModificationType;

/** Adaptive control law design methodology */
typedef enum {
    RAC_LAW_GRADIENT = 0,
    RAC_LAW_LYAPUNOV = 1,
    RAC_LAW_SPR_LYAPUNOV = 2,
    RAC_LAW_BACKSTEPPING = 3,
    RAC_LAW_IMMERSION_INVARIANCE = 4,
    RAC_LAW_COMPOSITE = 5,
    RAC_LAW_L1_ADAPTIVE = 6,
    RAC_LAW_ITERATIVE_LEARNING = 7
} RACAdaptiveLawType;

/** Stability status as determined by Lyapunov analysis */
typedef enum {
    RAC_STABLE = 0,
    RAC_PRACTICALLY_STABLE = 1,
    RAC_MARGINALLY_STABLE = 2,
    RAC_PARAMETER_DRIFT = 3,
    RAC_BURSTING = 4,
    RAC_UNSTABLE = 5
} RACStabilityStatus;

/* ===========================================================================
 * L3: Mathematical Structures - Linear algebra types for state-space
 * =========================================================================== */

/** Dense vector with dimension */
typedef struct {
    double* data;
    int dim;
} RACVector;

/** Dense matrix stored in row-major layout */
typedef struct {
    double* data;
    int rows;
    int cols;
} RACMatrix;

/** State-space quadruple (A, B, C, (Am, Bm) for reference model) */
typedef struct {
    RACMatrix* A;
    RACMatrix* B;
    RACMatrix* C;
    RACMatrix* Bm;
    RACMatrix* Am;
    int n;
    int m;
    int p;
} RACStateSpace;

/** Transfer function representation: G(s) = N(s)/D(s) */
typedef struct {
    double* num_coeffs;
    double* den_coeffs;
    int num_order;
    int den_order;
    double dc_gain;
    double* poles;
    int n_poles;
    double* zeros;
    int n_zeros;
    bool is_minimum_phase;
    int relative_degree;
} RACPlantModel;

/** Reference model specifying desired closed-loop behavior */
typedef struct {
    RACPlantModel* model;
    double* ref_poles;
    int n_poles;
    double natural_freq;
    double damping_ratio;
    double rise_time;
    double settling_time;
    double overshoot;
    double bandwidth;
} RACReferenceModel;

/* ===========================================================================
 * Core Adaptive Controller Structure
 *
 * Encapsulates plant, reference model, adaptive parameters, robust
 * modifications, and all runtime signals in a single structure for
 * model reference adaptive control (MRAC) with robust redesign.
 * =========================================================================== */

typedef struct RACController {
    char* name;
    RACSystemClass sys_class;
    int n_states;
    int n_inputs;
    int n_outputs;
    int n_params;

    /* Plant and reference model */
    RACStateSpace* plant;
    RACReferenceModel* ref_model;

    /* Adaptive parameter estimates */
    double* theta;           /* Current estimate theta(t) */
    double* theta_dot;       /* Update rate d(theta)/dt */
    double* theta_min;       /* Lower projection bound */
    double* theta_max;       /* Upper projection bound */
    double* P;               /* Adaptation gain/covariance matrix */

    /* Controller gain matrices */
    double* Kx;              /* State feedback gain */
    double* Kr;              /* Feedforward gain */
    double* Ke;              /* Error feedback gain */

    /* Robust modification configuration */
    RACModificationType mod_type;
    double sigma;                   /* sigma-modification gain */
    double e_mod_gain;              /* e-modification gain (nu) */
    double switching_sigma_thresh;  /* M0 threshold */
    double deadzone_size;           /* Dead-zone width d0 */
    double normalization_alpha;     /* Forgetting factor */
    double leakage_gamma;           /* Leakage rate */
    double projection_gain;         /* Projection step gain */

    /* Adaptation law configuration */
    RACAdaptiveLawType law_type;
    double adapt_gain;              /* Gamma: main adaptation gain */
    double adapt_gain_decay;        /* Decay rate for bounded-gain forgetting */
    double covariance_reset_thresh; /* Threshold for covariance reset */
    bool use_normalized_gradient;   /* Enable normalized gradient */

    /* Runtime signals (n-dimensional arrays) */
    double* state;           /* x(t): plant state */
    double* state_ref;       /* x_m(t): reference model state */
    double* error;           /* e(t) = x(t) - x_m(t) */
    double* control_input;   /* u(t): control signal */
    double* output;          /* y(t) = C x(t) */
    double* output_ref;      /* y_m(t) = C x_m(t) */
    double* output_error;    /* e1(t) = y(t) - y_m(t) */

    /* Uncertainty and disturbance characterization */
    double* disturbance;
    double unmodeled_dynamics_eta;
    double noise_variance;
    int uncertainty_count;
    RACUncertaintyType* active_uncertainties;

    /* Lyapunov analysis */
    double lyapunov_value;
    double lyapunov_derivative;
    double lyapunov_lower_bound;
    double lyapunov_upper_bound;

    /* Stability monitoring */
    RACStabilityStatus stability;
    double tracking_error_rms;
    double parameter_drift_rate;
    int burst_counter;
    double parameter_norm;
    double parameter_error_norm;

    /* Performance metrics */
    double settling_tracking_err;
    double steady_state_err;
    double control_effort_rms;
    double overshoot_percent;
    double adaptation_transient;

    /* History for post-analysis */
    double* history_buffer;
    double* lyapunov_history;
    double* theta_norm_history;
    int history_length;
    int history_capacity;

    /* Switched/multiple-model control */
    void* switched_controller;
    int active_controller_index;
    int n_controllers;

    /* Application-specific context (e.g., quadrotor, DC motor) */
    void* app_context;
} RACController;

/* ===========================================================================
 * Core API: Lifecycle, Configuration, Simulation, Monitoring
 * =========================================================================== */

/* Lifecycle */
RACController* rac_create(const char* name, int n_states, int n_inputs,
                          int n_outputs, int n_params);
void rac_free(RACController* rac);

/* Plant and reference model configuration */
void rac_set_plant_model(RACController* rac, RACPlantModel* plant);
void rac_set_reference_model(RACController* rac, RACReferenceModel* ref);
void rac_set_system_class(RACController* rac, RACSystemClass cls);
void rac_set_adaptation_law(RACController* rac, RACAdaptiveLawType law, double gain);

/* Robust modification configuration */
void rac_set_robust_modification(RACController* rac, RACModificationType mod_type);
void rac_set_sigma_parameter(RACController* rac, double sigma);
void rac_set_deadzone_parameter(RACController* rac, double dz_size);
void rac_set_projection_bounds(RACController* rac, const double* theta_min,
                               const double* theta_max, int n);
void rac_set_normalization(RACController* rac, double alpha);
void rac_set_switching_sigma(RACController* rac, double M0);
void rac_set_leakage(RACController* rac, double gamma);
void rac_set_composite_parameters(RACController* rac, double sigma, double e_gain);

/* Uncertainty specification */
void rac_add_uncertainty(RACController* rac, RACUncertaintyType utype);
void rac_set_disturbance(RACController* rac, const double* dist, int n);
void rac_set_unmodeled_dynamics(RACController* rac, double eta);
void rac_set_noise_variance(RACController* rac, double variance);

/* Simulation */
void rac_step(RACController* rac, double dt, const double* r);
void rac_simulate(RACController* rac, double duration, double dt,
                  double (*ref_signal)(double t));
void rac_reset(RACController* rac);

/* State accessors */
double rac_get_state(RACController* rac, int idx);
double rac_get_error(RACController* rac, int idx);
double rac_get_control(RACController* rac, int idx);
double rac_get_parameter(RACController* rac, int idx);
void rac_set_state(RACController* rac, int idx, double value);
void rac_set_parameter(RACController* rac, int idx, double value);

/* Stability monitoring */
RACStabilityStatus rac_check_stability(RACController* rac);
double rac_compute_lyapunov(RACController* rac);
double rac_compute_parameter_drift(RACController* rac);
double rac_compute_tracking_rms(RACController* rac);
bool rac_detect_bursting(RACController* rac);
void rac_monitor(RACController* rac);

/* Output */
void rac_print_state(RACController* rac);
void rac_print_parameters(RACController* rac);
void rac_print_stability(RACController* rac);
void rac_print_performance(RACController* rac);

/* ===========================================================================
 * L3: Vector and Matrix Operations
 * =========================================================================== */

/* Vector operations */
RACVector* rac_vector_create(int dim);
void rac_vector_free(RACVector* v);
void rac_vector_set(RACVector* v, int idx, double val);
double rac_vector_get(const RACVector* v, int idx);
void rac_vector_copy(RACVector* dst, const RACVector* src);
void rac_vector_scale(RACVector* v, double s);
void rac_vector_add(RACVector* r, const RACVector* a, const RACVector* b);
void rac_vector_sub(RACVector* r, const RACVector* a, const RACVector* b);
double rac_vector_dot(const RACVector* a, const RACVector* b);
double rac_vector_norm(const RACVector* v);
double rac_vector_norm_sq(const RACVector* v);
void rac_vector_zero(RACVector* v);
void rac_vector_print(const RACVector* v, const char* label);

/* Matrix operations */
RACMatrix* rac_matrix_create(int rows, int cols);
void rac_matrix_free(RACMatrix* m);
void rac_matrix_set(RACMatrix* m, int r, int c, double val);
double rac_matrix_get(const RACMatrix* m, int r, int c);
void rac_matrix_multiply(RACMatrix* C, const RACMatrix* A, const RACMatrix* B);
void rac_matrix_vector_multiply(RACVector* y, const RACMatrix* A, const RACVector* x);
void rac_matrix_transpose_multiply(RACVector* y, const RACMatrix* A, const RACVector* x);
void rac_matrix_add_identity(RACMatrix* m, double scale);
void rac_matrix_outer_product(RACMatrix* R, const RACVector* a, const RACVector* b);
void rac_matrix_scale(RACMatrix* m, double s);
void rac_matrix_copy(RACMatrix* dst, const RACMatrix* src);
void rac_matrix_add(RACMatrix* R, const RACMatrix* A, const RACMatrix* B);
void rac_matrix_sub(RACMatrix* R, const RACMatrix* A, const RACMatrix* B);
double rac_matrix_norm_frobenius(const RACMatrix* m);
double rac_matrix_condition_number(const RACMatrix* m);
void rac_matrix_inverse_2x2(RACMatrix* inv, const RACMatrix* m);
void rac_matrix_eigenvalues_2x2(double* re1, double* im1, double* re2, double* im2,
                                const RACMatrix* m);
void rac_matrix_print(const RACMatrix* m, const char* label);

/* ===========================================================================
 * L2: Plant and Reference Model Management
 * =========================================================================== */

RACPlantModel* rac_plant_create(const double* num, int num_ord,
                                 const double* den, int den_ord);
void rac_plant_free(RACPlantModel* plant);
void rac_plant_compute_properties(RACPlantModel* plant);
RACPlantModel* rac_plant_first_order(double a, double b);
RACPlantModel* rac_plant_second_order(double wn, double zeta, double gain);
RACPlantModel* rac_plant_unstable_pole(double pole);
RACPlantModel* rac_plant_nonminimum_phase(double zero, double a, double b);
void rac_plant_print(const RACPlantModel* plant);

RACReferenceModel* rac_refmodel_create(double wn, double zeta);
RACReferenceModel* rac_refmodel_create_poles(const double* poles, int n);
void rac_refmodel_free(RACReferenceModel* ref);
void rac_refmodel_impulse_response(const RACReferenceModel* ref, double* y,
                                    int n, double dt);
void rac_refmodel_step_response(const RACReferenceModel* ref, double* y,
                                 int n, double dt);
double rac_refmodel_get_output(const RACReferenceModel* ref, double t,
                                const double* xm);
void rac_refmodel_state_equation(const RACReferenceModel* ref, double* dxm,
                                  const double* xm, double r);
void rac_refmodel_print(const RACReferenceModel* ref);

/* ===========================================================================
 * L3: State-Space Operations
 * =========================================================================== */

RACStateSpace* rac_statespace_create(int n, int m, int p);
void rac_statespace_free(RACStateSpace* ss);
void rac_statespace_set_A(RACStateSpace* ss, const double* A_data, int n);
void rac_statespace_set_B(RACStateSpace* ss, const double* B_data, int n, int m);
void rac_statespace_set_C(RACStateSpace* ss, const double* C_data, int p, int n);
bool rac_statespace_is_controllable(RACStateSpace* ss);
bool rac_statespace_is_observable(RACStateSpace* ss);
void rac_statespace_state_transition(const RACStateSpace* ss, double* x_next,
                                      const double* x, const double* u, double dt);
void rac_statespace_print(const RACStateSpace* ss);

/* ===========================================================================
 * L6: Signal Generation Utilities
 * =========================================================================== */

typedef double (*rac_signal_fn)(double t);

double rac_signal_step(double t, double amplitude, double t_step);
double rac_signal_sinusoid(double t, double amplitude, double omega, double phi);
double rac_signal_square(double t, double amplitude, double period, double duty);
double rac_signal_sawtooth(double t, double amplitude, double period);
double rac_signal_chirp(double t, double amplitude, double f0, double f1, double T);
double rac_signal_prbs(double t, int seed, double amplitude);
double rac_signal_sum_of_sinusoids(double t, const double* amps, const double* freqs,
                                    const double* phases, int n);

/* ===========================================================================
 * L2+L4: Persistence of Excitation Detection
 * =========================================================================== */

typedef struct {
    double* phi_buffer;
    int buffer_length;
    int window_size;
    double* regressor_covariance;
    double min_eigenvalue;
    double pe_threshold;
    bool is_persistently_exciting;
    double excitation_level;
    int covar_dim;
} RACPersistenceExcitation;

RACPersistenceExcitation* rac_pe_create(int window_size, int covar_dim,
                                         double threshold);
void rac_pe_free(RACPersistenceExcitation* pe);
void rac_pe_update(RACPersistenceExcitation* pe, const RACVector* phi, double dt);
bool rac_pe_is_exciting(RACPersistenceExcitation* pe);
double rac_pe_get_level(RACPersistenceExcitation* pe);
void rac_pe_reset(RACPersistenceExcitation* pe);
void rac_pe_print(const RACPersistenceExcitation* pe);

#endif /* RAC_CORE_H */
""")

print(f"rac_core.h: {total} lines cumulative")
