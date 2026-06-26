/**
 * @file extremum_seeking.h
 * @brief Core definitions and data structures for Extremum Seeking Control
 *
 * Extremum Seeking (ES) is a model-free real-time optimization method that
 * drives a dynamic system to the extremum of a measurable cost function
 * without explicit knowledge of the system model or analytical cost gradient.
 *
 * @reference Krstic, M., & Wang, H. H. (2000). Stability of extremum seeking
 *            feedback for general nonlinear dynamic systems. Automatica, 36(4).
 * @reference Ariyur, K. B., & Krstic, M. (2003). Real-time Optimization by
 *            Extremum-seeking Control. Wiley.
 * @reference Tan, Y., et al. (2010). Extremum seeking from 1922 to 2010. CCDC.
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L3 Math Structures
 */

#ifndef EXTREMUM_SEEKING_H
#define EXTREMUM_SEEKING_H

#include <stddef.h>
#include <math.h>

/* Portable M_PI definition for C99 compliance */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* L1: Core Definitions */

/** ES operating mode */
typedef enum { ES_MODE_MINIMIZE = 0, ES_MODE_MAXIMIZE = 1 } es_mode_t;

/** Perturbation waveform types */
typedef enum { ES_PERTURB_SINE = 0, ES_PERTURB_SQUARE = 1, ES_PERTURB_TRIANGLE = 2, ES_PERTURB_STOCHASTIC = 3 } es_perturb_type_t;

/** Demodulation strategy */
typedef enum { ES_DEMOD_SYNCHRONOUS = 0, ES_DEMOD_HIGH_PASS = 1, ES_DEMOD_SLIDING_MODE = 2 } es_demod_type_t;

/** Convergence status */
typedef enum { ES_CONVERGED = 0, ES_CONVERGING = 1, ES_DIVERGED = 2, ES_OSCILLATING = 3, ES_NOT_STARTED = 4 } es_convergence_t;

/** Algorithm variant identifiers */
typedef enum { ES_ALGO_CLASSICAL = 0, ES_ALGO_NEWTON = 1, ES_ALGO_SLIDING_MODE = 2, ES_ALGO_DISCRETE = 3, ES_ALGO_STOCHASTIC = 4 } es_algorithm_t;

/* L3: Mathematical Structures */

#define ES_MAX_DIM 32
#define ES_MAX_FILTER_ORDER 8
#define ES_HISTORY_MAX 2000

/** Scalar cost function: J(theta) -> R */
typedef double (*es_cost_function_t)(double theta, void *user_data);

/** Vector cost function: J(theta_vec) -> R */
typedef double (*es_cost_vector_t)(const double *theta, int n, void *user_data);

/** Cost function with analytical gradient */
typedef double (*es_cost_gradient_t)(double theta, double *grad, void *user_data);

/**
 * Dynamic system plant model: dx/dt = f(x,u), y = h(x)
 * Integral to the feedback loop analysis in Krstic (2000).
 */
typedef struct {
    double state[ES_MAX_DIM];
    int    state_dim;
    double input;
    double output;
    void (*dynamics)(const double *x, double u, double *dxdt, int n, void *params);
    double (*output_func)(const double *x, int n, void *params);
    void *plant_params;
} es_plant_t;

/**
 * First-order low-pass filter: dy/dt = -omega_l*y + omega_l*u
 * Discrete: y[k] = alpha*y[k-1] + (1-alpha)*u[k], alpha = exp(-omega_c*dt)
 */
typedef struct {
    double state;
    double cutoff;
    double alpha;
    double y;
} es_lowpass_filter_t;

/**
 * First-order high-pass filter: dy/dt = -omega_h*y + du/dt
 * Removes DC component while preserving gradient signature.
 */
typedef struct {
    double state;
    double output;
    double cutoff;
    double prev_input;
} es_highpass_filter_t;

/** Perturbation (dither) signal generator */
typedef struct {
    es_perturb_type_t type;
    double amplitude;
    double frequency;
    double phase;
    double value;
    double quadrature;
    double dt;
} es_perturbation_t;

/**
 * Scalar ES controller (Krstic & Wang, 2000):
 *   theta     = theta_hat + a*sin(omega*t)
 *   d/dt theta_hat = k * xi
 *   xi        = (J - eta) * sin(omega*t)
 *   d/dt eta  = -omega_h*eta + omega_h*J
 * Time-scale separation: omega_h < omega < omega_l, k << omega
 */
typedef struct {
    es_algorithm_t     algorithm;
    es_mode_t          mode;
    es_convergence_t   status;
    double theta_hat;
    double cost;
    es_perturbation_t  dither;
    es_highpass_filter_t hp_filter;
    es_lowpass_filter_t  lp_filter;
    double k_gain;
    double demod_signal;
    double prev_theta_hat;
    double convergence_threshold;
    int    converged_iterations;
    double t;
    double dt;
    es_cost_function_t cost_func;
    void *cost_data;
    double theta_history[ES_HISTORY_MAX];
    double cost_history[ES_HISTORY_MAX];
    int    history_index;
    int    history_len;
} es_controller_t;

/**
 * Multi-variable ES controller with distinct dither frequencies.
 */
typedef struct {
    es_algorithm_t     algorithm;
    es_mode_t          mode;
    es_convergence_t   status;
    int                dim;
    double theta_hat[ES_MAX_DIM];
    double dither_amp[ES_MAX_DIM];
    double dither_freq[ES_MAX_DIM];
    double dither_phase[ES_MAX_DIM];
    double demod_signal[ES_MAX_DIM];
    double k_gain[ES_MAX_DIM];
    double cost;
    es_highpass_filter_t hp_filter;
    es_lowpass_filter_t  lp_filter;
    es_cost_vector_t cost_func;
    void *cost_data;
    double t;
    double dt;
    double convergence_threshold;
    int    converged_iterations;
    int    convergence_samples;
} es_multivariable_controller_t;

/**
 * Hessian estimator via sinusoidal demodulation for Newton ES.
 */
typedef struct {
    double H;
    double H_inv;
    double omega_h;
    double omega_l;
    es_highpass_filter_t hp1;
    es_highpass_filter_t hp2;
    es_lowpass_filter_t  lp;
    double excitation_amp;
    double excitation_freq;
    double excitation_phase;
    double prev_demod;
    double dt;
} es_hessian_estimator_t;

/**
 * Newton ES controller: theta_hat_dot = -k * H^{-1} * grad_estimate
 */
typedef struct {
    es_controller_t         base;
    es_hessian_estimator_t  hessian;
    int    dim;
    double full_H[ES_MAX_DIM * ES_MAX_DIM];
    double full_H_inv[ES_MAX_DIM * ES_MAX_DIM];
    double demod_matrix[ES_MAX_DIM * ES_MAX_DIM];
} es_newton_controller_t;

/**
 * Sliding mode ES controller: switching surface enforces extremum tracking.
 */
typedef struct {
    es_algorithm_t     algorithm;
    es_mode_t          mode;
    es_convergence_t   status;
    double theta;
    double theta_ref;
    double sliding_surface;
    double cost;
    double cost_derivative;
    double k_switch;
    double rho;
    double pert_amp;
    double pert_freq;
    double pert_phase;
    double cost_prev[3];
    double theta_prev[3];
    double t;
    double dt;
    double convergence_tol;
    int    converged_iterations;
    es_cost_function_t cost_func;
    void *cost_data;
} es_sliding_mode_controller_t;

/**
 * Discrete-time ES: theta_hat[k+1] = theta_hat[k] + Ts*k*demod[k]
 */
typedef struct {
    es_algorithm_t     algorithm;
    es_mode_t          mode;
    es_convergence_t   status;
    double theta_hat_k;
    double theta_k;
    double cost_k;
    double hp_filter_state;
    double lp_filter_state;
    double hp_cutoff;
    double lp_cutoff;
    double amp;
    double omega;
    double phase;
    double k_gain;
    double demod_k;
    int    k;
    double Ts;
    es_cost_function_t cost_func;
    void *cost_data;
} es_discrete_controller_t;

/* L2: Core Operations */

void es_lowpass_init(es_lowpass_filter_t *filter, double cutoff, double dt);
double es_lowpass_update(es_lowpass_filter_t *filter, double input);
void es_highpass_init(es_highpass_filter_t *filter, double cutoff, double dt);
double es_highpass_update(es_highpass_filter_t *filter, double input);
void es_perturbation_init(es_perturbation_t *pert, es_perturb_type_t type, double amp, double freq, double dt);
double es_perturbation_update(es_perturbation_t *pert);

void es_controller_init(es_controller_t *ctrl, es_algorithm_t algorithm, es_mode_t mode, double theta0, double dt);
double es_step(es_controller_t *ctrl);
es_convergence_t es_check_convergence(es_controller_t *ctrl);
void es_set_cost_function(es_controller_t *ctrl, es_cost_function_t cost_func, void *user_data);
void es_reset(es_controller_t *ctrl);
double es_mode_sign(es_mode_t mode);
int es_verify_timescale_separation(double omega_l, double omega, double omega_h, double k_gain);

#ifdef __cplusplus
}
#endif

#endif /* EXTREMUM_SEEKING_H */
