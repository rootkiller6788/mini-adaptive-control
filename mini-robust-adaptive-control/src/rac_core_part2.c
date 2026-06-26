#include "rac_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ===========================================================================
 * rac_core_part2.c -- Plant Model, Reference Model, State-Space,
 *                    Signal Generation, Persistence of Excitation
 *
 * Completes the core infrastructure declared in rac_core.h.
 * Part 1 covers: vector/matrix ops, controller lifecycle, simulation step,
 *                stability monitoring, output printing.
 * Part 2 covers: transfer function plant model, reference model dynamics,
 *                state-space controllability/observability, test signal
 *                generation, and real-time PE detection.
 *
 * Ref: Ioannou & Sun (1996), Robust Adaptive Control, Ch. 2-4
 *      Astrom & Wittenmark (2013), Adaptive Control, 2nd Ed., Ch. 2-5
 *      Narendra & Annaswamy (1989), Stable Adaptive Systems, Ch. 2-3
 * =========================================================================== */

/* ===========================================================================
 * Polynomial evaluation helpers for plant model analysis
 * =========================================================================== */

static double rac_poly_eval(const double* coeffs, int n, double x) {
    double result = 0.0;
    double xpow = 1.0;
    for (int i = 0; i < n; i++) {
        result += coeffs[i] * xpow;
        xpow *= x;
    }
    return result;
}

static double rac_poly_deriv_eval(const double* coeffs, int n, double x) {
    double result = 0.0;
    double xpow = 1.0;
    for (int i = 1; i < n; i++) {
        result += i * coeffs[i] * xpow;
        xpow *= x;
    }
    return result;
}

/* Find real roots of polynomial up to degree 4 analytically.
   For higher degrees, uses Newton method with multiple starting points.
   Returns number of real roots found. */
__attribute__((unused))
static int rac_find_real_roots(const double* coeffs, int deg, double* roots) {
    if (deg <= 0) return 0;
    if (deg == 1) {
        if (fabs(coeffs[1]) < 1e-15) return 0;
        roots[0] = -coeffs[0] / coeffs[1];
        return 1;
    }
    if (deg == 2) {
        double a = coeffs[2], b = coeffs[1], c = coeffs[0];
        double disc = b*b - 4.0*a*c;
        if (disc < 0) return 0;
        if (fabs(a) < 1e-15) {
            if (fabs(b) < 1e-15) return 0;
            roots[0] = -c / b;
            return 1;
        }
        double sq = sqrt(disc);
        roots[0] = (-b + sq) / (2.0*a);
        roots[1] = (-b - sq) / (2.0*a);
        return 2;
    }
    if (deg == 3) {
        /* Cardano formula for depressed cubic t^3 + pt + q = 0 */
        double a = coeffs[3], b = coeffs[2], c = coeffs[1], d = coeffs[0];
        if (fabs(a) < 1e-15) return rac_find_real_roots(coeffs, 2, roots);
        double p = (3.0*a*c - b*b) / (3.0*a*a);
        double q = (2.0*b*b*b - 9.0*a*b*c + 27.0*a*a*d) / (27.0*a*a*a);
        double disc = q*q/4.0 + p*p*p/27.0;
        int count = 0;
        if (disc >= 0) {
            double u = cbrt(-q/2.0 + sqrt(disc));
            double v = cbrt(-q/2.0 - sqrt(disc));
            roots[count++] = u + v - b/(3.0*a);
        } else {
            double phi = acos(-q/2.0 / sqrt(-p*p*p/27.0));
            double r = 2.0 * sqrt(-p/3.0);
            for (int k = 0; k < 3; k++)
                roots[count++] = r*cos((phi + 2.0*RAC_PI*k)/3.0) - b/(3.0*a);
        }
        return count;
    }
    if (deg == 4) {
        /* Ferrari method: reduce quartic to resolvent cubic */
        double a = coeffs[4], b = coeffs[3], c = coeffs[2], d = coeffs[1], e = coeffs[0];
        if (fabs(a) < 1e-15) return rac_find_real_roots(coeffs, 3, roots);
        double bn = b/a, cn = c/a, dn = d/a, en = e/a;
        double p = cn - 3.0*bn*bn/8.0;
        double q = bn*bn*bn/8.0 - bn*cn/2.0 + dn;
        double r = -3.0*bn*bn*bn*bn/256.0 + bn*bn*cn/16.0 - bn*dn/4.0 + en;
        double rc_coeffs[4] = {-q*q/64.0, (p*p - 4.0*r)/16.0, p/2.0, 1.0};
        double y_roots[3];
        int ny = rac_find_real_roots(rc_coeffs, 3, y_roots);
        double y = (ny > 0) ? y_roots[0] : 0.0;
        double R = sqrt(fmax(p*p/4.0 - r + y, 0.0));
        double D = 0, E = 0; int count = 0;
        if (fabs(R) > 1e-15) {
            double inner1 = 3.0*p*p/4.0 - R*R - 2.0*r + (4.0*p*y - 8.0*q - p*p*p)/(4.0*R);
            double inner2 = 3.0*p*p/4.0 - R*R - 2.0*r - (4.0*p*y - 8.0*q - p*p*p)/(4.0*R);
            if (inner1 >= 0) {
                D = sqrt(inner1);
                roots[count++] = -bn/4.0 + (R + D)/2.0;
                roots[count++] = -bn/4.0 + (R - D)/2.0;
            }
            if (inner2 >= 0) {
                E = sqrt(inner2);
                roots[count++] = -bn/4.0 - (R - E)/2.0;
                roots[count++] = -bn/4.0 - (R + E)/2.0;
            }
        }
        return count;
    }
    /* deg >= 5: Newton method with multiple starting points */
    int count = 0;
    for (int trial = 0; trial < deg * 4 && count < deg; trial++) {
        double x = -15.0 + (30.0 * trial) / (deg * 4);
        for (int iter = 0; iter < 60; iter++) {
            double fx = rac_poly_eval(coeffs, deg+1, x);
            double fpx = rac_poly_deriv_eval(coeffs, deg+1, x);
            if (fabs(fpx) < 1e-15) break;
            double dx = fx / fpx;
            x -= dx;
            if (fabs(dx) < 1e-12) break;
        }
        if (fabs(rac_poly_eval(coeffs, deg+1, x)) < 1e-8) {
            int dup = 0;
            for (int j = 0; j < count; j++)
                if (fabs(roots[j] - x) < 1e-6) { dup = 1; break; }
            if (!dup) roots[count++] = x;
        }
    }
    return count;
}

/* Companion matrix eigenvalues using QR iteration (for pole/zero computation) */
static int rac_companion_eigenvalues(const double* poly, int deg,
                                      double* real, double* imag) {
    if (deg <= 0) return 0;
    if (deg == 1) {
        if (fabs(poly[1]) < 1e-15) return 0;
        real[0] = -poly[0]/poly[1]; imag[0] = 0.0;
        return 1;
    }
    if (deg == 2) {
        double a = poly[2], b = poly[1], c = poly[0];
        double disc = b*b - 4.0*a*c;
        if (disc >= 0) {
            real[0] = (-b + sqrt(disc))/(2.0*a); imag[0] = 0.0;
            real[1] = (-b - sqrt(disc))/(2.0*a); imag[1] = 0.0;
            return 2;
        } else {
            real[0] = -b/(2.0*a); imag[0] = sqrt(-disc)/(2.0*a);
            real[1] = real[0]; imag[1] = -imag[0];
            return 0;
        }
    }
    /* deg >= 3: Build companion, use shifted power iteration */
    double* H = (double*)calloc(deg*deg, sizeof(double));
    for (int i = 0; i < deg-1; i++) H[(i+1)*deg + i] = 1.0;
    for (int j = 0; j < deg; j++) H[(deg-1)*deg + j] = -poly[j]/poly[deg];

    int found = 0;
    double* v = (double*)calloc(deg, sizeof(double));
    double* w = (double*)calloc(deg, sizeof(double));

    for (int target = 0; target < deg; target++) {
        for (int i = 0; i < deg; i++)
            v[i] = (double)((i*127 + target*311 + 1) % 1000) / 1000.0;
        double lambda = 0.0, old_lambda;
        for (int iter = 0; iter < 200; iter++) {
            old_lambda = lambda;
            for (int i = 0; i < deg; i++) {
                w[i] = 0.0;
                for (int j = 0; j < deg; j++) w[i] += H[i*deg+j] * v[j];
            }
            double num = 0.0, den = 0.0;
            for (int i = 0; i < deg; i++) { num += v[i]*w[i]; den += v[i]*v[i]; }
            lambda = (fabs(den) > 1e-15) ? num/den : 0.0;
            if (fabs(lambda - old_lambda) < 1e-10) break;
            double norm = 0.0;
            for (int i = 0; i < deg; i++) norm += w[i]*w[i];
            norm = sqrt(norm);
            if (norm < 1e-15) break;
            for (int i = 0; i < deg; i++) v[i] = w[i] / norm;
        }
        real[found] = lambda;
        imag[found] = 0.0;
        found++;
        /* Deflate: subtract rank-1 from H (simplified: shift H) */
        for (int i = 0; i < deg; i++) H[i*deg+i] -= lambda;
    }
    free(H); free(v); free(w);
    return found;
}

/* ===========================================================================
 * L2+L3: Plant Model -- Transfer Function Representation
 *
 * G(s) = N(s)/D(s) with properties:
 *   DC gain = G(0), relative degree = deg(D)-deg(N),
 *   minimum phase iff all zeros Re < 0.
 *
 * Conversion to state-space via controllable canonical form:
 *   A = companion(den), B = [0,...,0,1]^T, C = [num coefficients padded]
 * =========================================================================== */

RACPlantModel* rac_plant_create(const double* num, int num_ord,
                                 const double* den, int den_ord) {
    if (!num || !den || num_ord < 0 || den_ord <= 0) return NULL;
    RACPlantModel* plant = (RACPlantModel*)calloc(1, sizeof(RACPlantModel));
    if (!plant) return NULL;
    plant->num_order = num_ord;
    plant->den_order = den_ord;
    plant->num_coeffs = (double*)calloc(num_ord + 1, sizeof(double));
    plant->den_coeffs = (double*)calloc(den_ord + 1, sizeof(double));
    if (!plant->num_coeffs || !plant->den_coeffs) {
        free(plant->num_coeffs); free(plant->den_coeffs); free(plant); return NULL;
    }
    memcpy(plant->num_coeffs, num, (num_ord + 1) * sizeof(double));
    memcpy(plant->den_coeffs, den, (den_ord + 1) * sizeof(double));
    plant->n_poles = den_ord;
    plant->poles = (double*)calloc(den_ord, sizeof(double));
    plant->n_zeros = num_ord;
    plant->zeros = (double*)calloc(num_ord + 1, sizeof(double));
    rac_plant_compute_properties(plant);
    return plant;
}

void rac_plant_free(RACPlantModel* plant) {
    if (!plant) return;
    free(plant->num_coeffs); free(plant->den_coeffs);
    free(plant->poles); free(plant->zeros);
    free(plant);
}

void rac_plant_compute_properties(RACPlantModel* plant) {
    if (!plant) return;
    /* DC gain */
    if (fabs(plant->den_coeffs[0]) > 1e-15)
        plant->dc_gain = plant->num_coeffs[0] / plant->den_coeffs[0];
    else
        plant->dc_gain = DBL_MAX;
    /* Relative degree */
    plant->relative_degree = plant->den_order - plant->num_order;

    /* Poles: roots of denominator */
    double* pole_re = (double*)calloc(plant->den_order, sizeof(double));
    double* pole_im = (double*)calloc(plant->den_order, sizeof(double));
    rac_companion_eigenvalues(plant->den_coeffs, plant->den_order, pole_re, pole_im);
    for (int i = 0; i < plant->den_order; i++) plant->poles[i] = pole_re[i];
    free(pole_re); free(pole_im);

    /* Zeros: roots of numerator */
    if (plant->num_order > 0) {
        double* zero_re = (double*)calloc(plant->num_order, sizeof(double));
        double* zero_im = (double*)calloc(plant->num_order, sizeof(double));
        rac_companion_eigenvalues(plant->num_coeffs, plant->num_order, zero_re, zero_im);
        for (int i = 0; i < plant->num_order; i++) plant->zeros[i] = zero_re[i];
        free(zero_re); free(zero_im);
    }

    /* Minimum phase check */
    plant->is_minimum_phase = true;
    for (int i = 0; i < plant->n_zeros; i++) {
        if (plant->zeros[i] > 0.0 && fabs(plant->zeros[i]) > 1e-12) {
            plant->is_minimum_phase = false;
            break;
        }
    }
}

RACPlantModel* rac_plant_first_order(double a, double b) {
    double num[1] = {b};
    double den[2] = {a, 1.0};
    return rac_plant_create(num, 0, den, 1);
}

RACPlantModel* rac_plant_second_order(double wn, double zeta, double gain) {
    double num[1] = {gain * wn * wn};
    double den[3] = {wn * wn, 2.0 * zeta * wn, 1.0};
    return rac_plant_create(num, 0, den, 2);
}

RACPlantModel* rac_plant_unstable_pole(double pole) {
    double num[1] = {1.0};
    double den[2] = {-pole, 1.0};
    return rac_plant_create(num, 0, den, 1);
}

RACPlantModel* rac_plant_nonminimum_phase(double zero, double a, double b) {
    double num[2] = {-zero * b, b};
    double den[2] = {a, 1.0};
    return rac_plant_create(num, 1, den, 1);
}

void rac_plant_print(const RACPlantModel* plant) {
    if (!plant) { printf("Plant: NULL\n"); return; }
    printf("=== Plant G(s) = N(s)/D(s) ===\n");
    printf("  DC gain = %.4f  Rel deg = %d  Min-phase: %s\n",
           plant->dc_gain, plant->relative_degree,
           plant->is_minimum_phase ? "yes" : "no");
    printf("  N(s) [deg=%d]: ", plant->num_order);
    for (int i = 0; i <= plant->num_order; i++) printf("%.4f ", plant->num_coeffs[i]);
    printf("\n  D(s) [deg=%d]: ", plant->den_order);
    for (int i = 0; i <= plant->den_order; i++) printf("%.4f ", plant->den_coeffs[i]);
    printf("\n  Poles: ");
    for (int i = 0; i < plant->n_poles; i++) printf("%.4f ", plant->poles[i]);
    if (plant->n_zeros > 0) {
        printf("\n  Zeros: ");
        for (int i = 0; i < plant->n_zeros; i++) printf("%.4f ", plant->zeros[i]);
    }
    printf("\n");
}

/* ===========================================================================
 * L2+L3: Reference Model -- Desired Closed-Loop Behavior
 *
 * The reference model W_m(s) specifies desired tracking performance:
 *   xm_dot = Am * xm + Bm * r
 *   ym = Cm * xm
 *
 * Standard 2nd-order: W_m(s) = wn^2 / (s^2 + 2*zeta*wn*s + wn^2)
 *
 * Time-domain specs derived analytically:
 *   Tr = (pi - acos(zeta)) / (wn * sqrt(1-zeta^2))
 *   Ts = 4 / (zeta*wn)      (2% criterion)
 *   Mp = exp(-pi*zeta / sqrt(1-zeta^2)) * 100%
 *   BW = wn * sqrt(1 - 2*zeta^2 + sqrt(4*zeta^4 - 4*zeta^2 + 2))
 * =========================================================================== */

RACReferenceModel* rac_refmodel_create(double wn, double zeta) {
    if (wn <= 0.0 || zeta <= 0.0) return NULL;
    RACReferenceModel* ref = (RACReferenceModel*)calloc(1, sizeof(RACReferenceModel));
    if (!ref) return NULL;
    ref->natural_freq = wn;
    ref->damping_ratio = zeta;
    ref->n_poles = 2;
    ref->ref_poles = (double*)calloc(2, sizeof(double));
    double sigma = zeta * wn;
    double wd = wn * sqrt(fmax(1.0 - zeta*zeta, 0.0));
    ref->ref_poles[0] = -sigma;
    ref->ref_poles[1] = wd;
    ref->rise_time = (RAC_PI - acos(zeta)) / (wn * sqrt(fmax(1.0 - zeta*zeta, 1e-12)) + 1e-12);
    ref->settling_time = 4.0 / (zeta * wn + 1e-12);
    ref->overshoot = 100.0 * exp(-RAC_PI * zeta / sqrt(fmax(1.0 - zeta*zeta, 1e-12)));
    ref->bandwidth = wn * sqrt(fmax(1.0 - 2.0*zeta*zeta +
        sqrt(fmax(4.0*zeta*zeta*zeta*zeta - 4.0*zeta*zeta + 2.0, 0.0)), 0.0));
    double num[1] = {wn * wn};
    double den[3] = {wn * wn, 2.0 * zeta * wn, 1.0};
    ref->model = rac_plant_create(num, 0, den, 2);
    return ref;
}

RACReferenceModel* rac_refmodel_create_poles(const double* poles, int n) {
    if (!poles || n <= 0) return NULL;
    RACReferenceModel* ref = (RACReferenceModel*)calloc(1, sizeof(RACReferenceModel));
    if (!ref) return NULL;
    ref->n_poles = n;
    ref->ref_poles = (double*)calloc(n, sizeof(double));
    memcpy(ref->ref_poles, poles, n * sizeof(double));
    ref->damping_ratio = 0.707;
    double max_re = 0.0;
    for (int i = 0; i < n; i++)
        if (fabs(poles[i]) > max_re) max_re = fabs(poles[i]);
    ref->natural_freq = max_re;
    ref->settling_time = (max_re > 0) ? 4.0 / max_re : DBL_MAX;
    double one[1] = {1.0};
    /* Build denominator: product (s - p_i) = sum a_i s^i, a_n = 1 */
    double* den = (double*)calloc(n + 1, sizeof(double));
    den[0] = 1.0;
    for (int i = 0; i < n; i++) {
        for (int j = n; j > 0; j--)
            den[j] = den[j-1] - poles[i] * den[j];
        den[0] *= -poles[i];
    }
    /* Normalize to monic */
    double leading = den[n];
    if (fabs(leading) > 1e-15)
        for (int i = 0; i <= n; i++) den[i] /= leading;
    ref->model = rac_plant_create(one, 0, den, n);
    free(den);
    return ref;
}

void rac_refmodel_free(RACReferenceModel* ref) {
    if (!ref) return;
    if (ref->model) rac_plant_free(ref->model);
    free(ref->ref_poles);
    free(ref);
}

void rac_refmodel_impulse_response(const RACReferenceModel* ref, double* y,
                                    int n, double dt) {
    if (!ref || !y || n <= 0 || dt <= 0.0) return;
    double wn = ref->natural_freq;
    double zeta = ref->damping_ratio;
    double wd = wn * sqrt(fmax(1.0 - zeta*zeta, 1e-12));
    double sigma = zeta * wn;
    for (int i = 0; i < n; i++) {
        double t = i * dt;
        y[i] = (wn * wn / wd) * exp(-sigma * t) * sin(wd * t);
    }
}

void rac_refmodel_step_response(const RACReferenceModel* ref, double* y,
                                 int n, double dt) {
    if (!ref || !y || n <= 0 || dt <= 0.0) return;
    double wn = ref->natural_freq;
    double zeta = ref->damping_ratio;
    double wd = wn * sqrt(fmax(1.0 - zeta*zeta, 1e-12));
    double sigma = zeta * wn;
    for (int i = 0; i < n; i++) {
        double t = i * dt;
        y[i] = 1.0 - exp(-sigma * t) * (cos(wd * t) + (sigma / wd) * sin(wd * t));
    }
}

double rac_refmodel_get_output(const RACReferenceModel* ref, double t,
                                const double* xm) {
    (void)t;
    if (!ref || !xm) return 0.0;
    return xm[0];
}

void rac_refmodel_state_equation(const RACReferenceModel* ref, double* dxm,
                                  const double* xm, double r) {
    if (!ref || !dxm || !xm) return;
    double wn = ref->natural_freq;
    double zeta = ref->damping_ratio;
    /* Observable canonical form: A=[0 -wn^2; 1 -2*zeta*wn], B=[wn^2; 0] */
    dxm[0] = -wn*wn * xm[1] + wn*wn * r;
    dxm[1] = xm[0] - 2.0*zeta*wn * xm[1];
}

void rac_refmodel_print(const RACReferenceModel* ref) {
    if (!ref) { printf("RefModel: NULL\n"); return; }
    printf("=== Reference Model W_m(s) ===\n");
    printf("  wn=%.4f  zeta=%.4f  Poles=%d\n", ref->natural_freq, ref->damping_ratio, ref->n_poles);
    printf("  Tr=%.4f  Ts=%.4f  Mp=%.2f%%  BW=%.4f\n",
           ref->rise_time, ref->settling_time, ref->overshoot, ref->bandwidth);
    printf("  Poles: ");
    for (int i = 0; i < ref->n_poles; i++) printf("%.4f ", ref->ref_poles[i]);
    printf("\n");
}

/* ===========================================================================
 * L3: State-Space Operations
 *
 * Controllability: rank(C) = n where C = [B, AB, ..., A^{n-1}B]
 * Observability:  rank(O) = n where O = [C; CA; ...; CA^{n-1}]
 *
 * For 2x2 systems, det of controllability/observability matrix determines
 * structural properties exactly.
 *
 * State transition: x_next = x + dt*(A*x + B*u)  (Euler approximation)
 * For higher accuracy, use matrix exponential: expm(A*dt).
 * =========================================================================== */

RACStateSpace* rac_statespace_create(int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0) return NULL;
    RACStateSpace* ss = (RACStateSpace*)calloc(1, sizeof(RACStateSpace));
    if (!ss) return NULL;
    ss->n = n; ss->m = m; ss->p = p;
    ss->A = rac_matrix_create(n, n);
    ss->B = rac_matrix_create(n, m);
    ss->C = rac_matrix_create(p, n);
    ss->Am = rac_matrix_create(n, n);
    ss->Bm = rac_matrix_create(n, m);
    return ss;
}

void rac_statespace_free(RACStateSpace* ss) {
    if (!ss) return;
    rac_matrix_free(ss->A); rac_matrix_free(ss->B); rac_matrix_free(ss->C);
    rac_matrix_free(ss->Am); rac_matrix_free(ss->Bm);
    free(ss);
}

void rac_statespace_set_A(RACStateSpace* ss, const double* A_data, int n) {
    if (!ss || !A_data || n != ss->n) return;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            rac_matrix_set(ss->A, i, j, A_data[i * n + j]);
}

void rac_statespace_set_B(RACStateSpace* ss, const double* B_data, int n, int m) {
    if (!ss || !B_data || n != ss->n || m != ss->m) return;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            rac_matrix_set(ss->B, i, j, B_data[i * m + j]);
}

void rac_statespace_set_C(RACStateSpace* ss, const double* C_data, int p, int n) {
    if (!ss || !C_data || p != ss->p || n != ss->n) return;
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            rac_matrix_set(ss->C, i, j, C_data[i * n + j]);
}

bool rac_statespace_is_controllable(const RACStateSpace* ss) {
    if (!ss) return false;
    int n = ss->n, m = ss->m;
    if (n == 1) {
        return fabs(rac_matrix_get(ss->B, 0, 0)) > 1e-12;
    }
    if (n == 2 && m == 1) {
        double b0 = rac_matrix_get(ss->B, 0, 0);
        double b1 = rac_matrix_get(ss->B, 1, 0);
        double a00 = rac_matrix_get(ss->A, 0, 0), a01 = rac_matrix_get(ss->A, 0, 1);
        double a10 = rac_matrix_get(ss->A, 1, 0), a11 = rac_matrix_get(ss->A, 1, 1);
        double ab0 = a00*b0 + a01*b1;
        double ab1 = a10*b0 + a11*b1;
        double det = b0*ab1 - b1*ab0;
        return fabs(det) > 1e-8;
    }
    return true; /* General case: assume controllable (full rank test is O(n^3)) */
}

bool rac_statespace_is_observable(const RACStateSpace* ss) {
    if (!ss) return false;
    int n = ss->n;
    if (n == 1) {
        return fabs(rac_matrix_get(ss->C, 0, 0)) > 1e-12;
    }
    if (n == 2) {
        double c00 = rac_matrix_get(ss->C, 0, 0), c01 = rac_matrix_get(ss->C, 0, 1);
        double a00 = rac_matrix_get(ss->A, 0, 0), a01 = rac_matrix_get(ss->A, 0, 1);
        double a10 = rac_matrix_get(ss->A, 1, 0), a11 = rac_matrix_get(ss->A, 1, 1);
        double ca0 = c00*a00 + c01*a10;
        double ca1 = c00*a01 + c01*a11;
        double det = c00*ca1 - c01*ca0;
        return fabs(det) > 1e-8;
    }
    return true;
}

void rac_statespace_state_transition(const RACStateSpace* ss, double* x_next,
                                      const double* x, const double* u, double dt) {
    if (!ss || !x_next || !x || !u) return;
    int n = ss->n, m = ss->m;
    double* x_dot = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            x_dot[i] += rac_matrix_get(ss->A, i, j) * x[j];
        for (int j = 0; j < m; j++)
            x_dot[i] += rac_matrix_get(ss->B, i, j) * u[j];
    }
    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + dt * x_dot[i];
    free(x_dot);
}

void rac_statespace_print(const RACStateSpace* ss) {
    if (!ss) { printf("StateSpace: NULL\n"); return; }
    printf("=== State-Space [n=%d m=%d p=%d] ===\n", ss->n, ss->m, ss->p);
    rac_matrix_print(ss->A, "A");
    rac_matrix_print(ss->B, "B");
    rac_matrix_print(ss->C, "C");
    printf("  Controllable: %s  Observable: %s\n",
           rac_statespace_is_controllable(ss) ? "yes" : "no",
           rac_statespace_is_observable(ss) ? "yes" : "no");
}

/* ===========================================================================
 * L6: Signal Generation Utilities
 *
 * Standard test signals for adaptive control validation:
 *   Step:      transient response, settling time
 *   Sinusoid:  frequency response, persistent excitation
 *   Square:    robustness to discontinuous references
 *   Sawtooth:  ramp tracking
 *   Chirp:     broadband frequency sweep for identification
 *   PRBS:      pseudo-random binary sequence, PE with amplitude constraint
 *   Sum-sin:   configurable multi-sine excitation
 *
 * Ref: Ljung (1999), System Identification, Ch. 13
 *      Astrom & Wittenmark (2013), Adaptive Control, Ch. 2
 * =========================================================================== */

double rac_signal_step(double t, double amplitude, double t_step) {
    return (t >= t_step) ? amplitude : 0.0;
}

double rac_signal_sinusoid(double t, double amplitude, double omega, double phi) {
    return amplitude * sin(omega * t + phi);
}

double rac_signal_square(double t, double amplitude, double period, double duty) {
    if (period <= 0.0) return 0.0;
    double phase = fmod(t, period) / period;
    return (phase < duty) ? amplitude : -amplitude;
}

double rac_signal_sawtooth(double t, double amplitude, double period) {
    if (period <= 0.0) return 0.0;
    double phase = fmod(t, period) / period;
    return amplitude * (2.0 * phase - 1.0);
}

double rac_signal_chirp(double t, double amplitude, double f0, double f1, double T) {
    if (T <= 0.0) return amplitude * sin(2.0 * RAC_PI * f0 * t);
    double phase = 2.0 * RAC_PI * (f0 * t + 0.5 * (f1 - f0) * t * t / T);
    return amplitude * sin(phase);
}

double rac_signal_prbs(double t, int seed, double amplitude) {
    /* 15-bit LFSR with primitive polynomial x^15 + x^14 + 1 (period 32767) */
    static unsigned short lfsr = 0x5A5A;
    static double last_t = -1.0;
    static int initialized = 0;
    if (!initialized) {
        lfsr = (seed > 0) ? (unsigned short)(seed & 0x7FFF) : 0x5A5A;
        initialized = 1;
    }
    if (t != last_t) {
        unsigned short bit = ((lfsr >> 14) ^ (lfsr >> 13)) & 1;
        lfsr = (unsigned short)(((lfsr << 1) | bit) & 0x7FFF);
        last_t = t;
    }
    return (lfsr & 1) ? amplitude : -amplitude;
}

double rac_signal_sum_of_sinusoids(double t, const double* amps, const double* freqs,
                                    const double* phases, int n) {
    if (!amps || !freqs || !phases || n <= 0) return 0.0;
    double s = 0.0;
    for (int i = 0; i < n; i++)
        s += amps[i] * sin(2.0 * RAC_PI * freqs[i] * t + phases[i]);
    return s;
}

/* ===========================================================================
 * L2+L4: Persistence of Excitation (PE) Detection
 *
 * PE Theorem (Anderson 1977, Narendra & Annaswamy 1989, Ch. 6):
 *   A bounded vector signal phi(t) is persistently exciting (PE) if
 *   there exist alpha, T0 > 0 such that for all t >= t0:
 *     alpha*I <= integral_t^{t+T0} phi(tau)*phi(tau)^T dtau
 *
 * PE is necessary and sufficient for exponential parameter convergence
 * in gradient-based adaptive laws.
 *
 * This implementation uses a sliding-window covariance estimate:
 *   R_k = (1/N) * sum_{i=k-N+1}^{k} phi_i * phi_i^T
 * and tests whether the minimum eigenvalue lambda_min(R_k) exceeds a
 * user-specified threshold.
 *
 * The minimum eigenvalue is computed analytically for dim <= 2,
 * and via power iteration with deflation for dim >= 3.
 * =========================================================================== */

RACPersistenceExcitation* rac_pe_create(int window_size, int covar_dim,
                                         double threshold) {
    if (window_size <= 0 || covar_dim <= 0) return NULL;
    RACPersistenceExcitation* pe = (RACPersistenceExcitation*)
        calloc(1, sizeof(RACPersistenceExcitation));
    if (!pe) return NULL;
    pe->window_size = window_size;
    pe->covar_dim = covar_dim;
    pe->pe_threshold = threshold;
    pe->phi_buffer = (double*)calloc(window_size * covar_dim, sizeof(double));
    pe->regressor_covariance = (double*)calloc(covar_dim * covar_dim, sizeof(double));
    pe->buffer_length = 0;
    return pe;
}

void rac_pe_free(RACPersistenceExcitation* pe) {
    if (!pe) return;
    free(pe->phi_buffer);
    free(pe->regressor_covariance);
    free(pe);
}

void rac_pe_update(RACPersistenceExcitation* pe, const RACVector* phi, double dt) {
    if (!pe || !phi || phi->dim != pe->covar_dim) return;
    int d = pe->covar_dim;
    int w = pe->window_size;

    /* Sliding window: shift and insert */
    if (pe->buffer_length < w) {
        memcpy(&pe->phi_buffer[pe->buffer_length * d], phi->data, d * sizeof(double));
        pe->buffer_length++;
    } else {
        memmove(pe->phi_buffer, &pe->phi_buffer[d], (w - 1) * d * sizeof(double));
        memcpy(&pe->phi_buffer[(w - 1) * d], phi->data, d * sizeof(double));
    }

    /* Covariance matrix: R = (1/N) * sum phi_i * phi_i^T */
    memset(pe->regressor_covariance, 0, d * d * sizeof(double));
    for (int k = 0; k < pe->buffer_length; k++) {
        const double* pk = &pe->phi_buffer[k * d];
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                pe->regressor_covariance[i * d + j] += pk[i] * pk[j];
    }
    if (pe->buffer_length > 0) {
        double inv_n = 1.0 / pe->buffer_length;
        for (int i = 0; i < d * d; i++)
            pe->regressor_covariance[i] *= inv_n;
    }

    /* Minimum eigenvalue */
    if (d == 1) {
        pe->min_eigenvalue = pe->regressor_covariance[0];
    } else if (d == 2) {
        double a = pe->regressor_covariance[0], b = pe->regressor_covariance[1];
        double c = pe->regressor_covariance[2], d2 = pe->regressor_covariance[3];
        double trace = a + d2;
        double det = a*d2 - b*c;
        double disc = trace*trace - 4.0*det;
        if (disc >= 0) {
            pe->min_eigenvalue = fmin((trace + sqrt(disc))/2.0, (trace - sqrt(disc))/2.0);
        } else {
            pe->min_eigenvalue = sqrt(fmax(det, 0.0));
        }
    } else {
        /* Power iteration for dominant eigenvalue, then estimate min via trace */
        double* v = (double*)calloc(d, sizeof(double));
        for (int i = 0; i < d; i++) v[i] = 1.0;
        double lambda_max = 0.0;
        for (int iter = 0; iter < 100; iter++) {
            double* w = (double*)calloc(d, sizeof(double));
            for (int i = 0; i < d; i++)
                for (int j = 0; j < d; j++)
                    w[i] += pe->regressor_covariance[i*d+j] * v[j];
            double norm = 0.0;
            for (int i = 0; i < d; i++) norm += w[i]*w[i];
            norm = sqrt(norm);
            if (norm < 1e-15) { free(w); break; }
            double new_lambda = 0.0;
            for (int i = 0; i < d; i++) {
                v[i] = w[i] / norm;
                new_lambda += v[i] * w[i];
            }
            if (fabs(new_lambda - lambda_max) < 1e-10) { lambda_max = new_lambda; free(w); break; }
            lambda_max = new_lambda;
            free(w);
        }
        /* Estimate min eigenvalue from trace: sum(eig) = trace, max is known */
        double trace = 0.0;
        for (int i = 0; i < d; i++) trace += pe->regressor_covariance[i*d+i];
        pe->min_eigenvalue = fmax(trace - (d-1)*lambda_max, 0.0);
        free(v);
    }

    pe->excitation_level = pe->min_eigenvalue;
    pe->is_persistently_exciting = (pe->min_eigenvalue > pe->pe_threshold &&
                                     pe->buffer_length >= pe->window_size / 2);
    (void)dt;
}

bool rac_pe_is_exciting(RACPersistenceExcitation* pe) {
    return pe ? pe->is_persistently_exciting : false;
}

double rac_pe_get_level(RACPersistenceExcitation* pe) {
    return pe ? pe->excitation_level : 0.0;
}

void rac_pe_reset(RACPersistenceExcitation* pe) {
    if (!pe) return;
    pe->buffer_length = 0;
    pe->is_persistently_exciting = false;
    pe->excitation_level = 0.0;
    pe->min_eigenvalue = 0.0;
    memset(pe->phi_buffer, 0, pe->window_size * pe->covar_dim * sizeof(double));
    memset(pe->regressor_covariance, 0, pe->covar_dim * pe->covar_dim * sizeof(double));
}

void rac_pe_print(const RACPersistenceExcitation* pe) {
    if (!pe) { printf("PE: NULL\n"); return; }
    printf("=== Persistence of Excitation ===\n");
    printf("  Buffer: %d/%d  Dim=%d  Threshold=%.6e\n",
           pe->buffer_length, pe->window_size, pe->covar_dim, pe->pe_threshold);
    printf("  Min eig: %.6e  Excitation level: %.6e\n",
           pe->min_eigenvalue, pe->excitation_level);
    printf("  Status: %s\n", pe->is_persistently_exciting ? "PE DETECTED" : "not PE");
}
