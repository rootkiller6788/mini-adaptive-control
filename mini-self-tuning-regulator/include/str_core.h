#ifndef STR_CORE_H
#define STR_CORE_H
#include <stdbool.h>
#include <stddef.h>
/*
 * Self-Tuning Regulator -- Core Data Structures
 * Based on: Astrom & Wittenmark (1973, 2013)
 *           Adaptive Control, 2nd Ed., Dover
 * Two paradigms:
 *   Indirect STR: identify plant model -> design controller
 *   Direct STR:   identify controller parameters directly
 */
#define STR_EPSILON         1.0e-12
#define STR_MAX_ORDER       32
#define STR_MAX_PARAMS      64
#define STR_DEFAULT_LAMBDA  0.98
#define STR_DEFAULT_DELTA   1.0e6
#define STR_MAX_ITER        10000
#define STR_PI              3.14159265358979323846
#define STR_SQRT2           1.41421356237309504880
typedef struct {
    double coeff[STR_MAX_ORDER + 1];
    int    degree;
    bool   is_monic;
} STRPolynomial;
typedef struct {
    STRPolynomial R, S, T, A_o;
} STRDiophantine;
typedef struct {
    int      na, nb, nc, delay;
    double   a[STR_MAX_ORDER + 1];
    double   b[STR_MAX_ORDER + 1];
    double   c[STR_MAX_ORDER + 1];
} STRARMAXModel;
typedef struct {
    double phi[STR_MAX_PARAMS];
    int    dim, t;
} STRRegressionVector;
typedef struct {
    double theta[STR_MAX_PARAMS];
    double P[STR_MAX_PARAMS * STR_MAX_PARAMS];
    double K[STR_MAX_PARAMS];
    int    dim;
    double lambda, sigma, prediction_error;
    int    t;
} STRParameterEstimator;
typedef struct {
    STRPolynomial R, S, T;
    int    nr, ns, nt;
    double u_prev[STR_MAX_ORDER + 1];
    double y_prev[STR_MAX_ORDER + 1];
    double yref_prev[STR_MAX_ORDER + 1];
    int    u_idx, y_idx, yref_idx;
} STRController;
typedef struct {
    STRARMAXModel        model;
    STRParameterEstimator estimator;
    STRController         controller;
    int    design_method;
    double sample_time;
    bool   is_explicit;
    double u_min, u_max;
    bool   anti_windup;
    double lambda_forgetting, sigma_eps;
    int    t;
    double y, u, y_ref, cost;
} STRSelfTuningRegulator;
typedef struct {
    double ise, iae, itae, isu;
    double convergence_time, overshoot, steady_state_error;
    int    total_steps;
} STRPerformance;
STRPolynomial str_poly_create(int degree, const double* coeff, bool monic);
void          str_poly_set_coeff(STRPolynomial* p, int index, double value);
double        str_poly_get_coeff(const STRPolynomial* p, int index);
double        str_poly_eval(const STRPolynomial* p, double z);
STRPolynomial str_poly_add(const STRPolynomial* a, const STRPolynomial* b);
STRPolynomial str_poly_sub(const STRPolynomial* a, const STRPolynomial* b);
STRPolynomial str_poly_mul(const STRPolynomial* a, const STRPolynomial* b);
STRPolynomial str_poly_scale(const STRPolynomial* a, double s);
STRPolynomial str_poly_reciprocal(const STRPolynomial* a);
void          str_poly_roots(const STRPolynomial* p, double* real, double* imag, int max_roots);
bool          str_poly_is_stable(const STRPolynomial* p);
bool          str_poly_is_schur(const STRPolynomial* p);
void          str_poly_print(const STRPolynomial* p, const char* name);
STRPolynomial str_poly_from_roots(const double* real, const double* imag, int n);
int           str_poly_degree_effective(const STRPolynomial* p);
void          str_poly_normalize(STRPolynomial* p);
STRARMAXModel str_armax_create(int na, int nb, int nc, int delay, const double* a, const double* b, const double* c);
void          str_armax_to_regression(const STRARMAXModel* m, STRRegressionVector* phi, const double* yh, const double* uh, int t);
double        str_armax_simulate(const STRARMAXModel* m, const double* u, double noise, int t, double* yh);
bool          str_armax_is_minimum_phase(const STRARMAXModel* m);
bool          str_armax_is_stable(const STRARMAXModel* m);
void          str_armax_print(const STRARMAXModel* m);
void          str_armax_impulse_response(const STRARMAXModel* m, double* g, int N);
void          str_armax_step_response(const STRARMAXModel* m, double* s, int N);
STRRegressionVector str_reg_create(int dim);
void               str_reg_update(STRRegressionVector* rv, double y_old, double u_old);
void               str_reg_from_history(STRRegressionVector* rv, const double* yh, const double* uh, int na, int nb, int delay, int t);
void               str_reg_print(const STRRegressionVector* rv);
STRParameterEstimator str_estimator_create(int dim, double lambda);
void                  str_estimator_reset(STRParameterEstimator* est, double init_cov);
void                  str_estimator_set_lambda(STRParameterEstimator* est, double lambda);
void                  str_estimator_update(STRParameterEstimator* est, const STRRegressionVector* phi, double y);
void                  str_estimator_get_parameters(const STRParameterEstimator* est, double* out);
void                  str_estimator_print(const STRParameterEstimator* est);
double                str_estimator_trace_P(const STRParameterEstimator* est);
STRSelfTuningRegulator str_create(int na, int nb, int nc, int delay, int method, bool explicit_, double Ts, double lambda);
void                   str_reset(STRSelfTuningRegulator* s, double init_cov);
void                   str_set_reference(STRSelfTuningRegulator* s, double y_ref);
void                   str_set_control_limits(STRSelfTuningRegulator* s, double umin, double umax);
double                 str_apply_anti_windup(STRSelfTuningRegulator* s, double u_raw);
void                   str_print_state(const STRSelfTuningRegulator* s);
void                   str_update_controller_from_model(STRSelfTuningRegulator* s);
void                   str_extract_model_from_estimator(STRSelfTuningRegulator* s);
STRPerformance str_perf_create(void);
void           str_perf_update(STRPerformance* p, double y, double y_ref, double u, int t);
void           str_perf_print(const STRPerformance* p);
double         str_perf_compute_ise(const double* e, int n);
double         str_perf_compute_iae(const double* e, int n);
double         str_perf_compute_itae(const double* e, int n);
void           str_perf_reset(STRPerformance* p);
double str_saturate(double val, double min_val, double max_val);
double str_sgn(double x);
void   str_delay_shift(double* buf, int len, double new_val);
bool   str_is_finite(double x);
void   str_vector_scale(double* v, int n, double scale);
double str_vector_dot(const double* a, const double* b, int n);
void   str_matrix_vector_mul(const double* M, const double* v, double* out, int rows, int cols);
void   str_vector_sub(const double* a, const double* b, double* out, int n);
double str_vector_norm(const double* v, int n);
STRDiophantine str_diophantine_solve(const STRPolynomial* A, const STRPolynomial* B, const STRPolynomial* Am, const STRPolynomial* Ao);
#endif /* STR_CORE_H */
