#ifndef DAC_CORE_H
#define DAC_CORE_H

#include <stdbool.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Discrete Adaptive Control (DAC) — Core Types and Utilities
 *
 * Based on foundational works:
 *   Åström, K.J. & Wittenmark, B. (1995). Adaptive Control (2nd ed.). Addison-Wesley.
 *   Goodwin, G.C. & Sin, K.S. (1984). Adaptive Filtering, Prediction and Control. Prentice-Hall.
 *   Landau, I.D., Lozano, R. & MSaad, M. (1998). Adaptive Control. Springer.
 *   Narendra, K.S. & Annaswamy, A.M. (1989). Stable Adaptive Systems. Prentice-Hall.
 *   Ioannou, P.A. & Sun, J. (1996). Robust Adaptive Control. Prentice-Hall.
 *   Sastry, S. & Bodson, M. (1989). Adaptive Control: Stability, Convergence, and Robustness. Prentice-Hall.
 *
 * Key equation — discrete-time linear system:
 *   x(k+1) = A x(k) + B u(k), y(k) = C x(k)
 *
 * ARMAX model (Åström-Wittenmark):
 *   A(q^{-1}) y(k) = q^{-d} B(q^{-1}) u(k) + C(q^{-1}) e(k)
 *
 * Certainty Equivalence Principle (Simon, 1956; Åström, 1970):
 *   Design controller assuming estimated parameters are true parameters.
 * ============================================================================ */

/* --- Fundamental Enumerations --- */

/** Adaptive control strategy type */
typedef enum {
    DAC_STR_DIRECT = 0,
    DAC_STR_INDIRECT = 1,
    DAC_MRAC_GRADIENT = 2,
    DAC_MRAC_SPR_LYAPUNOV = 3,
    DAC_GPC = 4,
    DAC_LQG_ADAPTIVE = 5,
    DAC_DUAL_CONTROL = 6
} DACStrategy;

/** Parameter estimation algorithm type */
typedef enum {
    DAC_EST_RLS = 0,
    DAC_EST_RLS_FORGET = 1,
    DAC_EST_ELS = 2,
    DAC_EST_RIV = 3,
    DAC_EST_GRADIENT = 4,
    DAC_EST_KALMAN = 5,
    DAC_EST_PROJECTION = 6,
    DAC_EST_NORMALIZED_GRAD = 7
} DACEstimatorType;

/** Robustness modification for adaptation law */
typedef enum {
    DAC_MOD_NONE = 0,
    DAC_MOD_SIGMA = 1,
    DAC_MOD_EPSILON = 2,
    DAC_MOD_DEADZONE = 3,
    DAC_MOD_PROJECTION = 4,
    DAC_MOD_LEAKAGE = 5,
    DAC_MOD_SWITCHING_SIGMA = 6
} DACRobustMod;

/** Persistence of excitation level */
typedef enum {
    DAC_PE_NONE = 0,
    DAC_PE_WEAK = 1,
    DAC_PE_MODERATE = 2,
    DAC_PE_STRONG = 3
} DACPersistExcitation;

/** Discrete-time stability classification */
typedef enum {
    DAC_STABLE = 0,
    DAC_MARGINAL = 1,
    DAC_UNSTABLE = 2,
    DAC_NONMINIMUM_PHASE = 3,
    DAC_STOCHASTIC = 4
} DACStability;

/** Adaptive control state */
typedef enum {
    DAC_STATE_INIT = 0,
    DAC_STATE_TUNING = 1,
    DAC_STATE_CONVERGED = 2,
    DAC_STATE_BURSTING = 3,
    DAC_STATE_DETUNED = 4
} DACAdaptiveState;

/* --- Numeric Types --- */

typedef struct {
    double real;
    double imag;
} DACComplex;

typedef struct {
    double* coeffs;
    int order;
} DACPolynomial;

typedef struct {
    DACPolynomial num;
    DACPolynomial den;
    int delay;
} DACTransferFunction;

typedef struct {
    double* A;
    double* B;
    double* C;
    double* x;
    double* y;
    int n_states;
    int n_inputs;
    int n_outputs;
} DACStateSpace;

typedef struct {
    double* theta;
    double* P;
    int n_params;
    double lambda;
    double cond_number;
    DACPersistExcitation pe_level;
} DACParameterEstimate;

typedef struct {
    DACTransferFunction tf;
    double* xm;
    double* ym;
    int n_states;
    double settling_time;
    double damping_ratio;
} DACReferenceModel;

typedef struct {
    DACEstimatorType estimator_type;
    DACRobustMod robust_mod;
    double* theta;
    double* P;
    int n_params;
    double forgetting_factor;
    double sigma;
    double deadzone;
    DACStrategy strategy;
    double* controller_num;
    double* controller_den;
    double* feedforward_num;
    int controller_order;
    double* u_history;
    double* y_history;
    int history_len;
    int history_idx;
    DACReferenceModel* ref_model;
    DACAdaptiveState state;
    double tracking_error;
    double parameter_error;
    bool converged;
    int k;
    double Ts;
    double ise;
    double iae;
    double parameter_drift;
} DACAdaptiveController;

typedef struct {
    double* data;
    int capacity;
    int head;
    int count;
} DACRingBuffer;

typedef struct {
    double* phi;
    int na;
    int nb;
    int delay;
} DACRegressionVector;

typedef struct {
    DACPolynomial R;
    DACPolynomial S;
    DACPolynomial T;
    DACPolynomial A_o;
    bool solvable;
    double residual;
} DACDiophantineResult;

typedef struct {
    int N1;
    int N2;
    int Nu;
    double lambda;
    double* G;
    double* f_vec;
    double* w;
    int na; int nb;
} DACGPConfig;

/* ============================================================================
 * System Constants
 * ============================================================================ */

#define DAC_DEFAULT_FORGETTING  0.98
#define DAC_DEFAULT_SIGMA       0.001
#define DAC_DEFAULT_DEADZONE    0.01
#define DAC_EIGEN_TOL           1e-8
#define DAC_PE_THRESHOLD        0.1
#define DAC_MAX_ORDER           20
#define DAC_MAX_HISTORY         200
#define DAC_DEFAULT_TS          0.01
#define DAC_NYQUIST_FACTOR      10
#define DAC_EPS                 1e-12

/* ============================================================================
 * Core API
 * ============================================================================ */

DACStateSpace* dac_ss_create(int n, int m, int p);
void dac_ss_free(DACStateSpace* ss);
void dac_ss_set_A(DACStateSpace* ss, const double* A_data);
void dac_ss_set_B(DACStateSpace* ss, const double* B_data);
void dac_ss_set_C(DACStateSpace* ss, const double* C_data);
void dac_ss_set_x0(DACStateSpace* ss, const double* x0);
void dac_ss_step(DACStateSpace* ss, const double* u, double* y_out);
void dac_ss_simulate(DACStateSpace* ss, const double* u_matrix, int N, double* y_matrix);
DACStability dac_ss_stability(DACStateSpace* ss);
int dac_ss_controllability(DACStateSpace* ss);
int dac_ss_observability(DACStateSpace* ss);
void dac_ss_print(const DACStateSpace* ss);

DACPolynomial dac_poly_create(int order);
void dac_poly_free(DACPolynomial* p);
double dac_poly_eval(const DACPolynomial* p, double z);
DACPolynomial dac_poly_mul(const DACPolynomial* a, const DACPolynomial* b);
DACPolynomial dac_poly_add(const DACPolynomial* a, const DACPolynomial* b);
DACTransferFunction dac_tf_create(const double* num, int num_order, const double* den, int den_order, int delay);
void dac_tf_free(DACTransferFunction* tf);
double dac_tf_freq_response(const DACTransferFunction* tf, double omega, double Ts);
bool dac_tf_is_minimum_phase(const DACTransferFunction* tf);

DACAdaptiveController* dac_controller_create(int n_params, DACStrategy strategy);
void dac_controller_free(DACAdaptiveController* ctrl);
void dac_controller_set_estimator(DACAdaptiveController* ctrl, DACEstimatorType est_type);
void dac_controller_set_robust_mod(DACAdaptiveController* ctrl, DACRobustMod mod, double param);
void dac_controller_set_forgetting(DACAdaptiveController* ctrl, double lambda);
void dac_controller_set_ref_model(DACAdaptiveController* ctrl, const DACReferenceModel* ref);
void dac_controller_set_Ts(DACAdaptiveController* ctrl, double Ts);
double dac_controller_compute(DACAdaptiveController* ctrl, double y, double r);
void dac_controller_update(DACAdaptiveController* ctrl, double y, double u);
double dac_controller_step(DACAdaptiveController* ctrl, double y, double r);
DACPersistExcitation dac_check_pe(const DACAdaptiveController* ctrl);
DACAdaptiveState dac_get_state(const DACAdaptiveController* ctrl);
void dac_controller_reset(DACAdaptiveController* ctrl);
void dac_controller_print(const DACAdaptiveController* ctrl);

DACRingBuffer* dac_buffer_create(int capacity);
void dac_buffer_free(DACRingBuffer* buf);
void dac_buffer_push(DACRingBuffer* buf, double value);
double dac_buffer_get(const DACRingBuffer* buf, int idx);
double* dac_buffer_to_array(const DACRingBuffer* buf, int* out_count);
void dac_buffer_clear(DACRingBuffer* buf);

DACRegressionVector* dac_reg_create(int na, int nb, int delay);
void dac_reg_free(DACRegressionVector* reg);
void dac_reg_build(DACRegressionVector* reg, const DACRingBuffer* y_buf, const DACRingBuffer* u_buf);

#endif /* DAC_CORE_H */
