/**
 * @file es_application.c
 * @brief Application-layer extremum seeking: canonical problems and real-world models
 *
 * Implements benchmark cost functions (L6) and domain-specific ES applications
 * (L7) including solar MPPT, bioreactor optimization, combustion instability
 * control, formation flight optimization, and ABS slip control.
 *
 * Each application implements a cost function that models the underlying
 * physical system, enabling ES to find the optimal operating point without
 * an analytical system model ? demonstrating the model-free nature of ES.
 *
 * Knowledge coverage:
 *   L6: Canonical extremum seeking problems (quadratic, quartic, bimodal, Rosenbrock)
 *   L7: Applications (solar MPPT, bioreactor, combustion, formation flight, ABS)
 */

#include "discrete_es.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L6: Canonical Benchmark Problems
 * ============================================================================
 */

/**
 * Quadratic cost: J(theta) = (theta - theta_opt)^2
 * The simplest convex optimization benchmark. The global minimum is at
 * theta_opt with J_min = 0. The gradient is 2*(theta - theta_opt).
 * This is the "hello world" of extremum seeking.
 */
double es_cost_quadratic(double theta, void *user_data)
{
    double theta_opt = user_data ? *(double *)user_data : 0.0;
    double diff = theta - theta_opt;
    return diff * diff;
}

/**
 * Quartic cost: J(theta) = (theta - theta_opt)^4
 * A flat-bottomed cost function. Near the minimum, the gradient vanishes
 * more quickly than quadratic, making gradient-based methods slow.
 * Tests robustness to shallow extrema ? Newton ES should outperform
 * classical ES significantly on this function (L5 knowledge point).
 */
double es_cost_quartic(double theta, void *user_data)
{
    double theta_opt = user_data ? *(double *)user_data : 0.0;
    double diff = theta - theta_opt;
    return diff * diff * diff * diff;
}

/**
 * Bi-modal Gaussian cost:
 * J(theta) = 1 - exp(-(theta-mu1)^2/sigma1) - exp(-(theta-mu2)^2/sigma2)
 *
 * Two local minima: theta=mu1 and theta=mu2. One is global depending
 * on sigma values. This tests whether ES can escape local extrema.
 *
 * ES naturally converges to the local extremum nearest the starting point,
 * demonstrating the local (not global) nature of gradient-based ES.
 * For global optimization, stochastic ES or multi-start strategies are needed (L8).
 */
double es_cost_bimodal(double theta, void *user_data)
{
    double mu1, mu2, sigma;
    if (user_data) {
        double *params = (double *)user_data;
        mu1   = params[0];
        mu2   = params[1];
        sigma = params[2];
    } else {
        mu1 = -2.0; mu2 = 3.0; sigma = 1.0;
    }

    double diff1 = theta - mu1;
    double diff2 = theta - mu2;
    double var   = sigma * sigma;

    return 1.0 - exp(-diff1 * diff1 / (2.0 * var))
              - exp(-diff2 * diff2 / (2.0 * var));
}

/**
 * Rosenbrock function (2D): f(x,y) = (1-x)^2 + 100*(y-x^2)^2
 *
 * Classic non-convex optimization benchmark with a narrow, curved valley.
 * The global minimum is at (x,y) = (1,1) with f=0.
 * The 100*(y-x^2)^2 term creates a very steep valley wall, while
 * the (1-x)^2 term provides the gradient along the valley floor.
 *
 * This tests multi-variable ES on a badly-scaled problem where the
 * Hessian is ill-conditioned, making Newton ES particularly valuable.
 */
double es_cost_rosenbrock(const double *theta, int n, void *user_data)
{
    (void)user_data;
    if (n < 2) return 0.0;

    double x = theta[0];
    double y = theta[1];
    double term1 = (1.0 - x);
    double term2 = (y - x * x);

    return term1 * term1 + 100.0 * term2 * term2;
}

/* ============================================================================
 * L7: Application 1 ? Solar Maximum Power Point Tracking (MPPT)
 *
 * Photovoltaic (PV) panel P-V characteristic:
 *
 *   I = I_ph - I_0 * (exp((V + I*R_s)/(n*V_t)) - 1) - (V + I*R_s)/R_sh
 *
 * Simplified model used here:
 *   P(V) = V * (I_max - alpha * exp(beta * V))
 *
 * where I_max is the short-circuit current proxy, alpha and beta
 * model the diode forward bias current. The power curve has a unique
 * maximum at the MPP voltage. ES perturbs the panel voltage and tracks
 * the MPP as irradiance and temperature vary.
 *
 * Cost = -P(V), minimized => MPP maximized.
 *
 * @knowledge L7: Solar MPPT is the most commercially successful ES application.
 * @reference Brunton, S. L., Rowley, C. W., Kulkarni, S. R., & Clarkson, C. (2010).
 *            Maximum power point tracking for photovoltaic optimization
 *            using ripple-based extremum seeking control. IEEE Trans PE.
 */
double es_cost_solar_mppt(double voltage, void *user_data)
{
    double I_max, alpha, beta;
    if (user_data) {
        double *params = (double *)user_data;
        I_max = params[0];
        alpha = params[1];
        beta  = params[2];
    } else {
        /* Default: typical 250W panel at STC
         * I_max ? 8A, alpha ? 1e-9, beta ? 0.03 V^{-1} */
        I_max = 8.0;
        alpha = 1e-9;
        beta  = 0.03;
    }

    /* Current model */
    double current = I_max - alpha * exp(beta * voltage);
    if (current < 0.0) current = 0.0;

    /* Power = V * I */
    double power = voltage * current;

    /* Return negative power for minimization */
    return -power;
}

/**
 * Bioreactor optimization: Monod kinetics model.
 *
 * Cell concentration dynamics:
 *   dX/dt = (mu(D) - D) * X
 *   mu(D) = mu_max * S / (K_s + S)   (Monod equation)
 *
 * where D is the dilution rate, mu is the specific growth rate,
 * mu_max is the maximum growth rate, K_s is the half-saturation constant.
 *
 * The steady-state cell productivity is: P = D * X = D * Y * (S_in - S(D))
 *
 * Simplified optimization cost:
 *   J(D) = -((a * D) / (b + D) - c * D)
 *
 * where a = mu_max*Y*S_in, b = K_s, c = Y.
 * Maximizing productivity by tuning dilution rate D.
 *
 * @knowledge L7: Bioreactor ES is a classic application in biochemical engineering.
 * @reference Wang, H. H., Krstic, M., & Bastin, G. (1999).
 *            Optimizing bioreactors by extremum seeking. Int. J. Adapt Control.
 */
double es_cost_bioreactor(double D, void *user_data)
{
    double mu_max, K_s, Y;
    if (user_data) {
        double *params = (double *)user_data;
        mu_max = params[0];
        K_s    = params[1];
        Y      = params[2];
    } else {
        /* E. coli typical values: mu_max=0.8 h^{-1}, K_s=0.1 g/L, Y=0.5 */
        mu_max = 0.8;
        K_s    = 0.1;
        Y      = 0.5;
    }

    /* Growth rate via Monod */
    double mu = mu_max * D / (K_s + D);

    /* Productivity proxy: P = Y * (mu - D) (yield-scaled net growth) */
    double productivity = Y * (mu - D);

    /* Negative for minimization */
    return -productivity;
}

/**
 * Combustion instability model.
 *
 * In lean-premixed combustion, pressure oscillations occur near the lean
 * blowout limit due to thermo-acoustic coupling. The pressure amplitude
 * varies with the equivalence ratio phi:
 *
 *   p_amp(phi) = p_base + A * tanh(B * |phi - phi_crit|)
 *
 * Simplified: J(phi) = A * |phi - phi_crit|
 *
 * The goal is to maintain stable combustion with minimal pressure
 * oscillations by adjusting phi. ES adjusts fuel flow to find the
 * optimal phi that minimizes pressure oscillations while maintaining
 * stable combustion.
 *
 * @knowledge L7: Combustion instability control with ES has been demonstrated
 *                on lab-scale combustors and gas turbine rigs.
 * @reference Banaszuk, A., Ariyur, K. B., Krstic, M., & Jacobson, C. A. (2004).
 *            An adaptive algorithm for control of combustion instability. Automatica.
 */
double es_cost_combustion(double phi, void *user_data)
{
    double A, phi_crit, base_level;
    if (user_data) {
        double *params = (double *)user_data;
        A          = params[0];
        phi_crit   = params[1];
        base_level = params[2];
    } else {
        A          = 10.0;      /* Pressure amplitude scale (kPa) */
        phi_crit   = 0.65;      /* Critical equivalence ratio */
        base_level = 0.5;       /* Base pressure level (kPa) */
    }

    /* Pressure amplitude model */
    double diff = phi - phi_crit;
    double pressure = base_level + A * fabs(diff);

    return pressure;
}

/**
 * Formation flight fuel efficiency.
 *
 * In close-formation flight, the trailing aircraft experiences upwash
 * from the leader's wingtip vortices, reducing induced drag. The optimal
 * wingtip spacing depends on aircraft type, speed, and atmospheric conditions.
 *
 * J(delta) = c0 + c1*(delta - opt)^2 + c2*sin(omega_f * delta)
 *
 * where delta is the lateral spacing, opt is the nominal optimal spacing,
 * and the sinusoidal term models periodic vortex interactions.
 *
 * @knowledge L7: ES enables autonomous formation flight optimization in GPS-denied
 *                environments where the optimal spacing is not known a priori.
 */
double es_cost_formation_flight(double delta, void *user_data)
{
    double c0, c1, c2, opt, omega_f;
    if (user_data) {
        double *params = (double *)user_data;
        c0      = params[0];
        c1      = params[1];
        c2      = params[2];
        opt     = params[3];
        omega_f = params[4];
    } else {
        /* Typical values for F-16 class aircraft at cruise */
        c0      = 0.8;      /* Base drag coefficient */
        c1      = 0.02;     /* Quadratic penalty for non-optimal spacing */
        c2      = 0.05;     /* Vortex interaction amplitude */
        opt     = 15.0;     /* Optimal spacing in meters */
        omega_f = 0.5;      /* Spatial frequency of vortex interaction */
    }

    double d = delta - opt;
    double cost = c0 + c1 * d * d + c2 * sin(omega_f * delta);

    return cost;
}

/**
 * Anti-lock Braking System (ABS) slip optimization.
 *
 * The tire-road friction coefficient mu varies with wheel slip lambda:
 *
 *   mu(lambda) = mu_max * lambda / (c1*lambda^2 + c2*lambda + c3)
 *
 * where lambda = (v_vehicle - omega_wheel*R) / v_vehicle is the slip ratio.
 * The maximum friction occurs at the peak of this curve, typically around
 * lambda = 0.15-0.20. Beyond the peak, friction decreases (unstable region).
 *
 * ES adjusts brake pressure to maintain lambda at the peak friction point
 * without requiring knowledge of road surface conditions (dry, wet, ice).
 *
 * J(lambda) = -mu(lambda)  (minimizing => maximizing friction)
 *
 * @knowledge L7: ABS slip optimization is a canonical example of ES in automotive
 *                control where the optimal operating point changes with road
 *                conditions (dry asphalt vs. wet vs. ice).
 * @reference Drakunov, S., et al. (1995). ABS control using optimum search
 *            via sliding modes. IEEE Trans CST, 3(1).
 */
double es_cost_abs_slip(double lambda, void *user_data)
{
    double mu_max, c1, c2, c3;
    if (user_data) {
        double *params = (double *)user_data;
        mu_max = params[0];
        c1     = params[1];
        c2     = params[2];
        c3     = params[3];
    } else {
        /* Typical dry asphalt parameters */
        mu_max = 1.0;
        c1     = 20.0;
        c2     = -6.0;
        c3     = 1.0;
    }

    /* Clamp slip to valid range */
    if (lambda < 0.0)  lambda = 0.0;
    if (lambda > 1.0)  lambda = 1.0;

    /* Pacejka-like friction model */
    double denom = c1 * lambda * lambda + c2 * lambda + c3;
    if (denom < 1e-12) denom = 1e-12;

    double mu = mu_max * lambda / denom;

    /* Return negative friction for minimization */
    return -mu;
}

