#ifndef STR_POLE_PLACE_H
#define STR_POLE_PLACE_H
#include "str_core.h"
/*
 * Pole-Placement Self-Tuning Regulator
 * Based on: Astrom & Wittenmark (1980, 2013), Ch.5-6
 *           Wellstead et al. (1979)
 *
 * The pole-placement STR designs a controller such that the
 * closed-loop poles match a desired polynomial A_m(z).
 *
 * Plant:  A(z)*y(t) = B(z)*u(t-d)
 * Controller: R(z)*u(t) = T(z)*y_ref(t) - S(z)*y(t)
 * Closed-loop: y(t) = (B*T / (A*R + B*S)) * y_ref(t-d)
 *
 * Design equation: A*R + B*S = A_m * A_o
 *   A_m = desired closed-loop poles (monic)
 *   A_o = observer polynomial (monic)
 *   deg(R) = deg(B) + d - 1, deg(S) = deg(A) - 1
 *
 * Causality conditions:
 *   deg(A_m) + deg(A_o) <= deg(A) + deg(B) + d - 1
 *   deg(S) <= deg(R)  (proper controller)
 */

/* Pole-placement design specification */
typedef struct {
    double desired_poles_real[STR_MAX_ORDER];     /* desired closed-loop pole locations */
    double desired_poles_imag[STR_MAX_ORDER];
    int    n_poles;
    double observer_poles_real[STR_MAX_ORDER];    /* observer pole locations */
    double observer_poles_imag[STR_MAX_ORDER];
    int    n_observer_poles;
    bool   use_deadbeat;                          /* all poles at origin */
    bool   use_dahlin;                            /* Dahlin's tuning */
    double dahlin_lambda;                         /* Dahlin tuning parameter */
} STRPolePlaceSpec;

/* Polynomial equation solver via Sylvester matrix */
typedef struct {
    double M[STR_MAX_PARAMS * STR_MAX_PARAMS];   /* Sylvester matrix */
    double rhs[STR_MAX_PARAMS];                   /* right-hand side vector */
    double solution[STR_MAX_PARAMS];              /* [r1,...,r_nr, s0,...,s_ns] */
    int    n_unknowns;                            /* nr + ns + 1 */
    int    n_equations;                           /* equal to n_unknowns for proper design */
} STRSylvesterSolver;

/* Pole-placement design functions */
STRDiophantine str_pole_place_design(const STRARMAXModel* model, const STRPolePlaceSpec* spec);
STRDiophantine str_pole_place_indirect(const STRARMAXModel* model, const STRPolynomial* Am);
bool           str_pole_place_check_causality(const STRARMAXModel* model, const STRDiophantine* dio);

/* Desired pole polynomial construction */
STRPolynomial str_pole_place_build_Am(const STRPolePlaceSpec* spec);
STRPolynomial str_pole_place_build_Ao(const STRPolePlaceSpec* spec);
STRPolynomial str_pole_place_deadbeat_Am(int order);

/* Dahlin's algorithm: approximate deadbeat with exponential */
STRPolynomial str_pole_place_dahlin_Am(int order, double lambda, double Ts);
STRPolynomial str_pole_place_dahlin_Ao(int order, double lambda, double Ts);

/* Pole-placement controller evaluation */
void   str_pole_place_compute_u(const STRDiophantine* dio, const STRController* ctrl,
                                 double y_ref, double* u_out);
void   str_pole_place_simulate_closed_loop(const STRARMAXModel* model,
                                            const STRDiophantine* dio,
                                            const double* y_ref, int N,
                                            double* y_out, double* u_out);
bool   str_pole_place_stability_margin(const STRDiophantine* dio, double margin);

/* Iterative pole-placement (re-design each step) */
void str_pole_place_iterative(STRSelfTuningRegulator* str, double y, double y_ref, double* u_out);

/* Anti-windup for pole-placement controller */
typedef struct {
    double u_sat;
    double u_ideal;
    double tracking_gain;   /* back-calculation gain */
    double i_error;         /* integrated error for PI-type */
    bool   is_active;
} STRAntiWindup;
void str_pole_place_anti_windup(STRAntiWindup* aw, const STRDiophantine* dio,
                                 double u_ideal, double u_max, double* u_out);

/* Pole assignment with integrator */
STRDiophantine str_pole_place_with_integrator(const STRARMAXModel* model, const STRPolePlaceSpec* spec);
bool           str_pole_place_has_integrator(const STRDiophantine* dio);
int            str_pole_place_controller_order(const STRDiophantine* dio);

/* Sensitivity functions */
void   str_pole_place_sensitivity(const STRARMAXModel* model, const STRDiophantine* dio,
                                   double* S_w, double* T_w, int N_freq, double w_min, double w_max);
double str_pole_place_modulus_margin(const STRARMAXModel* model, const STRDiophantine* dio);
double str_pole_place_delay_margin(const STRARMAXModel* model, const STRDiophantine* dio);

#endif /* STR_POLE_PLACE_H */
