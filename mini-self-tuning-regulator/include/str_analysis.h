#ifndef STR_ANALYSIS_H
#define STR_ANALYSIS_H
#include "str_core.h"
/* ==================================================================
 * STR Stability & Robustness Analysis
 * Astrom & Wittenmark (2013) Ch.11, Zhou & Doyle (1998)
 * ================================================================== */

/* Lyapunov analysis for adaptive systems */
double str_lyapunov_quadratic(const double* P, const double* x, int n);
bool   str_lyapunov_discrete(const double* A, int n, const double* Q, double* P, int max_iter, double tol);

/* Frequency response for discrete-time transfer functions */
void   str_frequency_response(const double* a, int na, const double* b, int nb, double w, double* mag, double* phase);
double str_gain_crossover(const double* a, int na, const double* b, int nb, double w_start, double w_end, int N);
double str_phase_margin(const double* a, int na, const double* b, int nb);
double str_gain_margin_db(const double* a, int na, const double* b, int nb);

/* Model validation */
double str_aic(double residual_variance, int n_params, int N);
double str_fpe(double residual_variance, int n_params, int N);
double str_residual_whiteness(const double* residuals, int N, int lag);

/* Controller performance assessment */
double str_harris_index(const double* y, int N, int delay);
int    str_settling_time(const double* y, int N, double y_ss, double band_pct);

/* Safety monitoring */
bool   str_detect_burst(const double* theta, int dim, double theta_max);
bool   str_is_persistently_exciting(const double* phi_matrix, int rows, int cols, double threshold);

/* Eigenvalue and SVD */
double str_power_iteration(const double* A, int n, double* eigenvector, int max_iter, double tol);
double str_condition_number_estimate(const double* A, int rows, int cols);

/* Bode plot */
void   str_bode_plot(const double* a, int na, const double* b, int nb, double* freqs, double* mags_db, double* phases_deg, int N);

/* Gain scheduling */
void   str_gain_schedule_lpv(const double* theta1, const double* theta2, int dim, double alpha, double* theta_out);
void   str_bumpless_transfer(const double* u_old_controller, double u_new, double tau, double Ts, double* u_smooth);

/* Stochastic parameter drift */
void   str_parameter_drift_ou(double* theta, int dim, double* theta_true, double drift_rate, double noise_std, double dt);

/* Kalman filter for parameter estimation */
void   str_kalman_predict(double* x_pred, double* P_pred, const double* A, const double* Q, int n);

/* Small-gain and passivity */
double str_small_gain_bound(const double* H1_mag, const double* H2_mag, int N_freq);
bool   str_check_passivity(const double* b_poly, int nb);

#endif /* STR_ANALYSIS_H */
