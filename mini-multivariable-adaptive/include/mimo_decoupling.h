#ifndef MIMO_DECOUPLING_H
#define MIMO_DECOUPLING_H

#include "mimo_core.h"

/*
 * MIMO Decoupling Control and Robust Modifications
 *
 * References:
 *   Bristol, E.H. (1966). On a new measure of interaction for multivariable
 *     process control. IEEE Trans. Automatic Control, 11(1), 133-134.
 *   Skogestad, S. & Postlethwaite, I. (2005). Multivariable Feedback Control,
 *     2nd ed. Wiley. Ch. 3, 10.
 *   Grosdidier, P. & Morari, M. (1986). Interaction measures for systems under
 *     decentralized control. Automatica, 22(3), 309-319.
 *   Ioannou, P. & Sun, J. (1996). Robust Adaptive Control. Ch. 8.
 *   Maciejowski, J.M. (1989). Multivariable Feedback Design. Addison-Wesley.
 */

/* ---- Decoupling Methods ---- */

/** Decoupling method type */
typedef enum {
    MIMO_DECOUPLE_NONE        = 0,  /* No decoupling */
    MIMO_DECOUPLE_STEADYSTATE = 1,  /* Steady-state decoupling */
    MIMO_DECOUPLE_DYNAMIC     = 2,  /* Dynamic (full) decoupling */
    MIMO_DECOUPLE_SIMPLIFIED  = 3,  /* Simplified decoupling */
    MIMO_DECOUPLE_INVERTED    = 4,  /* Inverted decoupling */
    MIMO_DECOUPLE_PARTIAL     = 5   /* Partial (one-way) decoupling */
} MimoDecoupleMethod;

/** Decoupling compensator configuration */
typedef struct {
    MimoDecoupleMethod method;
    double* D_matrix;      /* Decoupling matrix [m x p] */
    double* D_inv;         /* Inverse decoupling matrix */
    int m; int p;

    /* Frequency-domain decoupling */
    double* D_freq;        /* Frequency-dependent decoupling */
    double* omega_points;   /* Frequency grid */
    int n_freqs;

    /* Performance metrics */
    double decoupling_index;     /* How well decoupled (0=perfect, 1=original) */
    double diagonal_dominance;   /* Gershgorin-based diagonal dominance measure */
    double* effective_gains;     /* Decoupled loop effective gains */

    /* Singular value analysis */
    double sigma_min;      /* Minimum singular value of D*G(0) */
    double sigma_max;      /* Maximum singular value */
    double condition_number;
    double mu_lower;       /* Structured singular value lower bound */
    double mu_upper;       /* Structured singular value upper bound */
} MimoDecoupler;

/** Create a decoupling compensator */
MimoDecoupler* mimo_decoupler_create(int m, int p);

/** Free decoupling compensator */
void mimo_decoupler_free(MimoDecoupler* dec);

/** Steady-state decoupling design:
 *  D = G(0)^{-1} for square systems, or pseudoinverse for non-square.
 *  The compensated system H(s) = G(s)*D has H(0) = I. */
int mimo_decouple_steady_state(MimoDecoupler* dec, const MimoStateSpace* sys);

/** Simplified decoupling:
 *  D_ij(s) = -G_ij(s)/G_ii(s) for i != j, D_ii(s) = 1.
 *  Simplest decoupling — only requires SISO controller designs per loop. */
int mimo_decouple_simplified(MimoDecoupler* dec, const MimoStateSpace* sys);

/** Inverted decoupling:
 *  Uses feedback structure: u_i = u_ci - sum_{j!=i} D_ij*y_j.
 *  Less sensitive to modeling errors than feedforward decoupling. */
int mimo_decouple_inverted(MimoDecoupler* dec, const MimoStateSpace* sys);

/** Dynamic decoupling via interactor matrix:
 *  Find polynomial matrix D(s) such that lim_{s->inf} D(s)*G(s) = K (nonsingular).
 *  The interactor captures the infinite-zero structure. */
int mimo_decouple_dynamic(MimoDecoupler* dec, const MimoStateSpace* sys);

/** Ideal decoupling via Dyadic transformation:
 *  G(s) = W_L(s) * Lambda(s) * W_R(s)^T (SVD factorization)
 *  Decoupler D(s) = W_R(s) * Lambda^{-1}(s) cancels the cross-coupling. */
int mimo_decouple_svd(MimoDecoupler* dec, const MimoStateSpace* sys,
                       const double* omega_vec, int n_freqs);

/** Compute decoupling effectiveness index:
 *  DI = ||offdiag(G(0)*D)||_F / ||diag(G(0)*D)||_F
 *  DI = 0 for perfect decoupling, larger values indicate stronger residual coupling. */
double mimo_decoupling_index(const MimoDecoupler* dec, const MimoStateSpace* sys);

/** Compute Gershgorin diagonal dominance measure:
 *  For row i: r_i = sum_{j!=i} |g_ij(jw)| / |g_ii(jw)|
 *  Column dominance: c_j = sum_{i!=j} |g_ij(jw)| / |g_jj(jw)|
 *  Returns the maximum of all row/column measures. */
double mimo_gershgorin_dominance(const MimoStateSpace* sys, double omega);

/** Loop pairing using RGA:
 *  Pairs inputs to outputs to minimize interaction.
 *  Rule: pair (i,j) if lambda_ij is closest to 1 and > 0.
 *  Avoid pairing on negative RGA elements (Niederlinski instability). */
int mimo_rga_pairing(const MimoRGA* rga, int* input_to_output, int* output_to_input);

/** Print decoupling configuration */
void mimo_decoupler_print(const MimoDecoupler* dec);

/* ---- Robust Adaptive Modifications ---- */

/** Apply sigma-modification to parameter update:
 *  dtheta/dt = adaptive_law - sigma * theta
 *  Guarantees boundedness but introduces bias (theta does not converge
 *  to true value when disturbance is present). Ioannou & Kokotovic (1984). */
int mimo_robust_sigma_mod(double* theta_dot, const double* theta, int n,
                           double sigma, double dt);

/** Apply e-modification to parameter update:
 *  dtheta/dt = adaptive_law - nu * |e| * theta
 *  Modification proportional to tracking error. Vanishes at zero error.
 *  Narendra & Annaswamy (1987). */
int mimo_robust_e_mod(double* theta_dot, const double* theta, int n,
                       double nu, double abs_error, double dt);

/** Apply epsilon-modification:
 *  dtheta/dt = adaptive_law - nu * |theta| * theta
 *  Similar to e-mod but based on parameter magnitude. */
int mimo_robust_epsilon_mod(double* theta_dot, const double* theta, int n,
                             double nu, double dt);

/** Apply dead-zone modification:
 *  If |e| <= d0: dtheta/dt = 0 (stop adaptation)
 *  Else: dtheta/dt = adaptive_law
 *  Prevents adaptation to noise. d0 must be >= disturbance bound.
 *  Peterson & Narendra (1982). */
int mimo_robust_deadzone_mod(double* theta_dot, const double* adaptive_law,
                              int n, double abs_error, double d0);

/** Apply parameter projection:
 *  If theta_i > theta_max_i and dtheta_i > 0: dtheta_i = 0
 *  If theta_i < theta_min_i and dtheta_i < 0: dtheta_i = 0
 *  Projects onto hyperrectangle. Kreisselmeier (1985). */
int mimo_robust_projection_mod(double* theta_dot, const double* theta,
                                const double* theta_min, const double* theta_max,
                                int n);

/** Switching sigma-modification:
 *  sigma(t) = sigma0 * (1 - exp(-alpha*||e||^2))
 *  Reduces sigma when error is small (preserves asymptotic tracking). */
int mimo_robust_switching_sigma(double* theta_dot, const double* theta, int n,
                                 double sigma0, double alpha, double error_norm, double dt);

/** Compute the normalizing signal for robust adaptation:
 *  m^2 = 1 + n_s  where n_s satisfies dn_s/dt = -delta0*n_s + delta1*(|u| + |y|)
 *  Guarantees phi/m is bounded. Ioannou & Sun (1996, Sec. 3.3). */
double mimo_normalizing_signal(double* n_s, double u_mag, double y_mag,
                                double delta0, double delta1, double dt);

/** Check if adaptive system satisfies the Morse-Pait condition:
 *  The high-frequency gain matrix Kp = lim_{s->inf} s*xi(s)*G(s)
 *  must be nonsingular and have principal minors of known sign. */
bool mimo_morse_pait_check(const MimoStateSpace* sys, const double* interactor, int xi_order);

#endif /* MIMO_DECOUPLING_H */
