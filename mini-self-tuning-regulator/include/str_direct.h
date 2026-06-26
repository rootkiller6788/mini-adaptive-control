#ifndef STR_DIRECT_H
#define STR_DIRECT_H
#include "str_core.h"
#include "str_gmv.h"
/*
 * Direct Self-Tuning Regulator
 * Based on: Astrom & Wittenmark (2013), Ch.8-9
 *
 * Direct STR: reparameterize the controller so that RLS
 * directly estimates controller coefficients, bypassing
 * explicit plant model identification.
 *
 * Key insight (Astrom & Wittenmark, 1973):
 * For MV control: u(t) = -(G/(B*F)) * y(t)
 * This can be rewritten as: u(t) = -theta^T * phi_controller(t)
 * where theta = controller parameters, phi = regressor of y and u.
 *
 * Advantage: fewer parameters to estimate.
 * Disadvantage: harder to enforce stability constraints.
 */

/* Direct STR variants */
typedef enum {
    DIRECT_MV,          /* Direct minimum variance (Astrom-Wittenmark) */
    DIRECT_GMV,         /* Direct generalized minimum variance */
    DIRECT_POLE_PLACE,  /* Direct pole-placement (Elliott, 1982) */
    DIRECT_MUSMAR,      /* Multi-step MUSMAR (Mosca et al., 1984) */
    DIRECT_PREDICTIVE   /* Direct predictive control */
} STRDirectType;

/* Direct controller parameterization */
typedef struct {
    double controller_params[STR_MAX_PARAMS];  /* theta_c */
    double regressor[STR_MAX_PARAMS];          /* phi_c (controller regressor) */
    int    n_params;                           /* number of controller parameters */
    STRDirectType type;
    double u_cached;                           /* last computed control */
    bool   needs_reparameterization;
} STRDirectController;

/* Direct STR system */
typedef struct {
    STRSelfTuningRegulator str;
    STRDirectController    direct_ctrl;
    STRParameterEstimator  ctrl_estimator;  /* estimates controller params directly */
    STRDirectType          type;
    double   deadzone;
    bool     converged;
    double   last_performance;
    int      iteration;
} STRDirect;

/* Main direct STR API */
STRDirect str_direct_create(int na, int nb, int nc, int delay,
                             STRDirectType type, double Ts, double lambda);
void      str_direct_reset(STRDirect* d, double init_cov);
int       str_direct_step(STRDirect* d, double y_measured, double y_ref,
                           double* u_computed);

/* Direct reparameterization */
void str_direct_reparameterize_mv(STRDirect* d, const double* a_est, const double* b_est,
                                   const double* c_est, int na, int nb, int nc, int delay);
void str_direct_reparameterize_gmv(STRDirect* d, const STRGMVWeights* w);
void str_direct_build_regressor(STRDirect* d, const double* y_hist, const double* u_hist,
                                 int t, int na, int nb, int delay);

/* Direct MV (Astrom-Wittenmark, 1973) */
void str_direct_mv_update(STRDirect* d, double y, double u_old, double* u_new);
void str_direct_mv_implicit(STRSelfTuningRegulator* str, double y, double u_old, double* u_new);

/* Direct GMV (Clarke-Gawthrop, 1979) */
void str_direct_gmv_update(STRDirect* d, double y, double u_old, double y_ref, double* u_new);

/* Direct pole-placement (Elliott, 1982) */
void str_direct_pp_update(STRDirect* d, double y, double u_old, double y_ref,
                           double* u_new);

/* MUSMAR: Multi-Step Multivariable Adaptive Regulator */
typedef struct {
    double theta[STR_MAX_PARAMS];      /* controller parameters per horizon */
    double cost_estimates[16];         /* cost for each horizon */
    int    n_horizons;
    int    current_best;
    double exploration_prob;
} STRMUSMAR;
void str_musmar_init(STRMUSMAR* mm, int n_horizons, int n_params);
void str_musmar_update(STRMUSMAR* mm, const STRRegressionVector* phi,
                        double y, double u, double y_ref, double* u_next);
void str_musmar_select_best(STRMUSMAR* mm);

/* Direct vs Indirect comparison */
typedef struct {
    double indirect_cost;
    double direct_cost;
    double indirect_convergence;
    double direct_convergence;
    int    indirect_params;
    int    direct_params;
} STRComparison;
STRComparison str_compare_direct_vs_indirect(const STRARMAXModel* true_model,
                                               int N, double noise_std);

/* Convergence analysis for direct STR */
bool   str_direct_convergence_condition(const STRDirect* d);
double str_direct_positive_real_condition(const double* b_poly, int nb);

#endif /* STR_DIRECT_H */
