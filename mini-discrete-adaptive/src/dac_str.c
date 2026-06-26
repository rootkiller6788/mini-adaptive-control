#include "dac_str.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Internal helpers */
static double dac_max_s(double a, double b) { return a > b ? a : b; }
static double dac_min_s(double a, double b) { return a < b ? a : b; }
static double dac_abs_s(double x) { return x < 0 ? -x : x; }

/*
 * Gaussian elimination with partial pivoting. Solve A x = b.
 * A: n-by-n row-major, b: n-vector, x: output n-vector.
 * Complexity: O(n^3). Returns true iff solvable.
 * Ref: Golub & Van Loan, Matrix Computations, 4th ed.
 */
static bool dac_gauss_solve(double* A, int n, const double* b, double* x) {
    double* M = (double*)malloc(n * (n + 1) * sizeof(double));
    if (!M) return false;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) M[i*(n+1)+j] = A[i*n+j];
        M[i*(n+1)+n] = b[i];
    }
    for (int col = 0; col < n; col++) {
        int max_row = col;
        double max_v = dac_abs_s(M[col*(n+1)+col]);
        for (int row = col+1; row < n; row++) {
            double v = dac_abs_s(M[row*(n+1)+col]);
            if (v > max_v) { max_v = v; max_row = row; }
        }
        if (max_v < DAC_EPS) { free(M); return false; }
        if (max_row != col) {
            for (int j = col; j <= n; j++) {
                double t = M[col*(n+1)+j];
                M[col*(n+1)+j] = M[max_row*(n+1)+j];
                M[max_row*(n+1)+j] = t;
            }
        }
        double piv = M[col*(n+1)+col];
        for (int row = col+1; row < n; row++) {
            double fac = M[row*(n+1)+col] / piv;
            for (int j = col; j <= n; j++)
                M[row*(n+1)+j] -= fac * M[col*(n+1)+j];
        }
    }
    for (int i = n-1; i >= 0; i--) {
        double s = M[i*(n+1)+n];
        for (int j = i+1; j < n; j++) s -= M[i*(n+1)+j] * x[j];
        x[i] = s / M[i*(n+1)+i];
    }
    free(M);
    return true;
}

/*
 * Build Sylvester matrix for Diophantine equation:
 *   A(q)R(q) + q^{d} B(q)S(q) = A_c(q)
 * Unknowns: [r_0..r_{nr-1}, s_0..s_{ns-1}]
 * Ref: Kucera (1979), Discrete Linear Control. Wiley.
 */
static void dac_build_sylvester(const double* A, int na,
                                 const double* B, int nb, int delay,
                                 int nr, int ns,
                                 double* M, double* b, int n_eqn) {
    memset(M, 0, n_eqn * n_eqn * sizeof(double));
    memset(b, 0, n_eqn * sizeof(double));
    for (int k = 0; k < n_eqn; k++)
        for (int i = 0; i < nr && i <= k; i++) {
            int ai = k - i;
            if (ai <= na) M[k*n_eqn + i] = A[ai];
        }
    for (int k = delay; k < n_eqn; k++)
        for (int j = 0; j < ns; j++) {
            int bi = k - delay - j;
            if (bi >= 0 && bi <= nb)
                M[k*n_eqn + nr + j] += B[bi];
        }
}

/* ============================================================================
 * Diophantine Equation Solver
 *
 * Solves A R + q*d B S = A_c for R, S polynomials.
 * Complexity: O((na+nb)^3)
 * Ref: Astrom & Wittenmark (1995), Sec 5.3.
 * ============================================================================ */

DACDiophantineResult dac_diophantine_solve(const double* A, int na,
                                            const double* B, int nb,
                                            int delay,
                                            const double* Ac, int na_c) {
    DACDiophantineResult res;
    memset(&res, 0, sizeof(res));
    res.solvable = false;
    res.residual = 1e10;
    if (!A || !B || !Ac || na < 0 || nb < 0 || delay < 1) return res;

    int nr = nb + delay;
    int ns = dac_max_s(na, 1);
    int n_eqn = nr + ns;

    double* M = (double*)calloc(n_eqn * n_eqn, sizeof(double));
    double* b = (double*)calloc(n_eqn, sizeof(double));
    double* x = (double*)calloc(n_eqn, sizeof(double));
    if (!M || !b || !x) { free(M); free(b); free(x); return res; }

    dac_build_sylvester(A, na, B, nb, delay, nr, ns, M, b, n_eqn);
    for (int k = 0; k <= na_c && k < n_eqn; k++) b[k] = Ac[k];

    res.solvable = dac_gauss_solve(M, n_eqn, b, x);
    if (res.solvable) {
        res.R = dac_poly_create(nr - 1);
        for (int i = 0; i < nr; i++) res.R.coeffs[i] = x[i];
        res.S = dac_poly_create(ns - 1);
        for (int i = 0; i < ns; i++) res.S.coeffs[ns-1-i] = x[nr+i];

        int maxd = dac_max_s(nr + na, ns + nb + delay);
        double* cl = (double*)calloc(maxd + 2, sizeof(double));
        for (int i = 0; i <= na; i++)
            for (int j = 0; j < nr; j++)
                cl[i+j] += A[i] * res.R.coeffs[j];
        for (int i = 0; i <= nb; i++)
            for (int j = 0; j < ns; j++)
                cl[i+j+delay] += B[i] * res.S.coeffs[j];
        double resid = 0.0;
        for (int k = 0; k <= na_c && k <= maxd; k++) {
            double d = cl[k] - Ac[k]; resid += d*d;
        }
        res.residual = sqrt(resid);
        free(cl);
    }
    free(M); free(b); free(x);
    return res;
}

/*
 * Minimum variance predictor Diophantine: C = A F + q*d G
 * F degree d-1, G degree na-1.
 * Ref: Astrom (1970), Introduction to Stochastic Control Theory.
 */
DACDiophantineResult dac_diophantine_mvc(const double* A, int na,
                                          const double* C, int nc,
                                          int delay) {
    DACDiophantineResult res;
    memset(&res, 0, sizeof(res));
    res.solvable = false;
    if (!A || delay < 1) return res;

    int nf = delay;
    int ng = dac_max_s(na, 1);
    int n_eqn = nf + ng;

    double* M = (double*)calloc(n_eqn * n_eqn, sizeof(double));
    double* b = (double*)calloc(n_eqn, sizeof(double));
    double* x = (double*)calloc(n_eqn, sizeof(double));
    if (!M || !b || !x) { free(M); free(b); free(x); return res; }

    for (int k = 0; k < n_eqn; k++)
        for (int i = 0; i < nf && i <= k; i++) {
            int ai = k - i;
            if (ai >= 0 && ai <= na) M[k*n_eqn + i] = A[ai];
        }
    for (int k = delay; k < n_eqn; k++) {
        int gi = k - delay;
        if (gi >= 0 && gi < ng) M[k*n_eqn + nf + gi] = 1.0;
    }
    for (int k = 0; k <= nc && k < n_eqn; k++)
        b[k] = (C ? C[k] : (k == 0 ? 1.0 : 0.0));

    res.solvable = dac_gauss_solve(M, n_eqn, b, x);
    if (res.solvable) {
        res.R = dac_poly_create(nf - 1);
        for (int i = 0; i < nf; i++) res.R.coeffs[i] = x[i];
        res.S = dac_poly_create(ng - 1);
        for (int i = 0; i < ng; i++) res.S.coeffs[i] = x[nf+i];
    }
    free(M); free(b); free(x);
    return res;
}

DACPolynomial dac_str_design_T(const DACDiophantineResult* design,
                                const double* Am, int na_m) {
    DACPolynomial T = dac_poly_create(0);
    T.coeffs[0] = 1.0;
    if (!design || !design->solvable || !Am) return T;
    double Am_sum = 0.0;
    for (int i = 0; i <= na_m; i++) Am_sum += Am[i];
    if (dac_abs_s(Am_sum) > DAC_EPS) T.coeffs[0] = Am_sum;
    return T;
}
/* ============================================================================
 * Pole Placement STR
 *
 * Design equation: A R + q*d B S = A_m A_o
 * A_m: desired closed-loop poles (2nd-order via Tustin discretization)
 * A_o: observer polynomial (1 - a_o q^{-1})
 * Ref: Wellstead, Prager & Zanker (1979), Proc. IEE, 126(8), 781-787.
 * ============================================================================ */

DACDiophantineResult dac_str_pole_placement(const double* A_est, int na,
                                             const double* B_est, int nb,
                                             int delay,
                                             double wn, double zeta,
                                             double ao, double Ts) {
    DACDiophantineResult res;
    memset(&res, 0, sizeof(res));
    res.solvable = false;
    if (!A_est || !B_est || na < 0 || nb < 0 || delay < 1) return res;

    /* Tustin discretization of s^2 + 2*zeta*wn*s + wn^2 */
    double T = Ts;
    double a_den = 4.0/(T*T) + 4.0*zeta*wn/T + wn*wn;
    double am1 = (2.0*wn*wn - 8.0/(T*T)) / a_den;
    double am2 = (4.0/(T*T) - 4.0*zeta*wn/T + wn*wn) / a_den;
    double Am_arr[] = {1.0, am1, am2};
    int na_m = 2;
    double Ao_arr[] = {1.0, -ao};
    int na_o = 1;

    int na_c = na_m + na_o;
    double* Ac = (double*)calloc(na_c + 1, sizeof(double));
    for (int i = 0; i <= na_m; i++)
        for (int j = 0; j <= na_o; j++)
            Ac[i+j] += Am_arr[i] * Ao_arr[j];

    res = dac_diophantine_solve(A_est, na, B_est, nb, delay, Ac, na_c);
    if (res.solvable) {
        res.A_o = dac_poly_create(na_o);
        memcpy(res.A_o.coeffs, Ao_arr, (na_o+1)*sizeof(double));

        double Bs = 0.0, Bms = Am_arr[0]+Am_arr[1]+Am_arr[2];
        for (int i = 0; i <= nb; i++) Bs += B_est[i];
        double tg = (dac_abs_s(Bs) > DAC_EPS) ? Bms / Bs : 1.0;
        res.T = dac_poly_create(na_o);
        for (int i = 0; i <= na_o; i++) res.T.coeffs[i] = tg * Ao_arr[i];
    }
    free(Ac);
    return res;
}

double dac_str_apply_control(const DACDiophantineResult* design,
                              const DACRingBuffer* y_buf,
                              const DACRingBuffer* u_buf,
                              double r) {
    if (!design || !design->solvable || !y_buf || !u_buf) return r;
    double u = design->T.coeffs[0] * r;
    for (int i = 0; i <= design->S.order; i++)
        u -= design->S.coeffs[i] * dac_buffer_get(y_buf, i);
    for (int i = 1; i <= design->R.order; i++)
        u -= design->R.coeffs[i] * dac_buffer_get(u_buf, i);
    if (dac_abs_s(design->R.coeffs[0]) > DAC_EPS)
        u /= design->R.coeffs[0];
    return u;
}

bool dac_str_update_design(DACDiophantineResult* design,
                            const double* theta_new, int n_params,
                            double update_threshold) {
    if (!design || !theta_new || !design->solvable) return false;
    double change = 0.0;
    for (int i = 0; i < n_params && i <= design->T.order; i++) {
        double d = theta_new[i] - design->T.coeffs[i];
        change += d*d;
    }
    change = sqrt(change);
    if (change < update_threshold) return false;
    design->residual += change;
    return true;
}

void dac_diophantine_free(DACDiophantineResult* result) {
    if (!result) return;
    dac_poly_free(&result->R);
    dac_poly_free(&result->S);
    dac_poly_free(&result->T);
    dac_poly_free(&result->A_o);
    memset(result, 0, sizeof(DACDiophantineResult));
}

/* ============================================================================
 * Minimum Variance STR
 *
 * Minimize J = E[y(k+d)^2] given information up to time k.
 * Design: C = A F + q*d G  ->  u(k) = -G/(B F) y(k)
 * Requires: B polynomial minimum phase.
 * Ref: Astrom & Wittenmark (1973), Automatica, 9(2), 185-199.
 * ============================================================================ */

bool dac_str_minimum_variance(const double* A_est, int na,
                               const double* B_est, int nb,
                               const double* C_est, int nc,
                               int delay, DACDiophantineResult* design) {
    if (!A_est || !B_est || !design || delay < 1) return false;
    memset(design, 0, sizeof(DACDiophantineResult));

    /* Precondition: B must be minimum phase */
    DACTransferFunction tf_chk;
    tf_chk.num = dac_poly_create(nb);
    memcpy(tf_chk.num.coeffs, B_est, (nb+1)*sizeof(double));
    tf_chk.den = dac_poly_create(0);
    tf_chk.den.coeffs[0] = 1.0;
    tf_chk.delay = 0;
    if (!dac_tf_is_minimum_phase(&tf_chk)) {
        dac_poly_free(&tf_chk.num);
        dac_poly_free(&tf_chk.den);
        return false;
    }
    dac_poly_free(&tf_chk.num);
    dac_poly_free(&tf_chk.den);

    *design = dac_diophantine_mvc(A_est, na, C_est, nc, delay);
    if (!design->solvable) return false;

    /* Store B polynomial in A_o for later use in control computation */
    design->A_o = dac_poly_create(nb);
    memcpy(design->A_o.coeffs, B_est, (nb+1)*sizeof(double));
    return true;
}

double dac_str_mv_control(const DACDiophantineResult* design,
                           const DACRingBuffer* y_buf,
                           const DACRingBuffer* u_buf) {
    if (!design || !design->solvable || !y_buf || !u_buf) return 0.0;

    int nb = design->A_o.order;
    int nf = design->R.order;
    int ng = design->S.order;

    double u = 0.0;
    for (int i = 0; i <= ng; i++)
        u -= design->S.coeffs[i] * dac_buffer_get(y_buf, i);

    for (int i = 0; i <= nb; i++)
        for (int j = 0; j <= nf; j++) {
            if (i == 0 && j == 0) continue;
            u -= design->A_o.coeffs[i] * design->R.coeffs[j] *
                 dac_buffer_get(u_buf, i + j);
        }

    double lead = design->A_o.coeffs[0] * design->R.coeffs[0];
    if (dac_abs_s(lead) > DAC_EPS) u /= lead;
    return u;
}

bool dac_str_gmv(const double* A_est, int na, const double* B_est, int nb,
                  const double* C_est, int nc, int delay,
                  const double* P_poly, int np, const double* Q_poly, int nq,
                  const double* R_poly, int nr, DACDiophantineResult* design) {
    if (!A_est || !B_est || !design || delay < 1) return false;
    memset(design, 0, sizeof(DACDiophantineResult));

    /* Build CP = C * P by polynomial convolution */
    int ncp = nc + np;
    double* CP = (double*)calloc(ncp + 1, sizeof(double));
    for (int i = 0; i <= nc; i++)
        for (int j = 0; j <= np; j++)
            CP[i+j] += (C_est ? C_est[i] : (i==0?1.0:0.0)) * P_poly[j];

    *design = dac_diophantine_mvc(A_est, na, CP, ncp, delay);

    if (design->solvable) {
        design->A_o = dac_poly_create(nb);
        memcpy(design->A_o.coeffs, B_est, (nb+1)*sizeof(double));

        /* Incorporate control weighting Q into design */
        if (Q_poly && nq >= 0 && dac_abs_s(Q_poly[0]) > DAC_EPS) {
            for (int i = 0; i <= design->R.order; i++)
                design->R.coeffs[i] *= Q_poly[0];
            for (int i = 0; i <= design->S.order; i++)
                design->S.coeffs[i] *= Q_poly[0];
        }
    }

    free(CP);
    (void)Q_poly; (void)nq; (void)R_poly; (void)nr;
    return design->solvable;
}

/* ============================================================================
 * Generalized Predictive Control (GPC)
 *
 * Minimizes multi-step cost: J = sum_{j=N1..N2} [y_hat(k+j|k) - w(k+j)]^2
 *                              + lambda * sum_{j=1..Nu} [Delta u(k+j-1)]^2
 * CARIMA model: A Delta y(k) = B Delta u(k-1)
 * Ref: Clarke, Mohtadi & Tuffs (1987), Automatica, 23(2), 137-160.
 * ============================================================================ */

DACGPConfig* dac_gpc_init(int na, int nb, int delay,
                           int N1, int N2, int Nu, double lambda) {
    DACGPConfig* cfg = (DACGPConfig*)calloc(1, sizeof(DACGPConfig));
    if (!cfg) return NULL;
    cfg->na = na;
    cfg->nb = nb;
    cfg->N1 = dac_max_s(N1, delay);
    cfg->N2 = dac_max_s(N2, N1);
    cfg->Nu = dac_min_s(Nu, N2 - N1 + 1);
    cfg->lambda = dac_max_s(lambda, 0.0);

    int Np = cfg->N2 - cfg->N1 + 1;
    cfg->G = (double*)calloc(Np * cfg->Nu, sizeof(double));
    cfg->f_vec = (double*)calloc(Np, sizeof(double));
    cfg->w = (double*)calloc(Np, sizeof(double));
    return cfg;
}

void dac_gpc_free(DACGPConfig* cfg) {
    if (!cfg) return;
    free(cfg->G);
    free(cfg->f_vec);
    free(cfg->w);
    free(cfg);
}

void dac_gpc_build_matrices(DACGPConfig* cfg, const double* A_est, int na,
                             const double* B_est, int nb, int delay) {
    if (!cfg || !A_est || !B_est) return;

    /* Delta A = A * (1 - q^{-1}) */
    int nda = na + 1;
    double* dA = (double*)calloc(nda + 1, sizeof(double));
    dA[0] = A_est[0];
    for (int i = 1; i <= na; i++) dA[i] = A_est[i] - A_est[i-1];
    dA[nda] = -A_est[na];

    int Np = cfg->N2 - cfg->N1 + 1;
    int maxk = Np + cfg->Nu + na + 2;
    double* g_impulse = (double*)calloc(maxk, sizeof(double));
    double* num_copy = (double*)calloc(nb + 1, sizeof(double));
    memcpy(num_copy, B_est, (nb + 1) * sizeof(double));

    /* Long division: B / (Delta A) -> impulse response */
    for (int k = 0; k < maxk; k++) {
        double a0 = dA[0];
        if (dac_abs_s(a0) < DAC_EPS) a0 = DAC_EPS;
        g_impulse[k] = (k <= nb) ? num_copy[k] / a0 : 0.0;
        for (int i = 0; i <= nda && k + i < maxk; i++) {
            int idx = (k + i <= nb) ? (k + i) : nb;
            num_copy[idx] -= g_impulse[k] * dA[i];
        }
    }

    /* Step response: g_step[k] = sum_{i=0}^{k} g_impulse[i+delay-1] */
    double* g_step = (double*)calloc(Np + cfg->Nu + 2, sizeof(double));
    for (int k = 1; k < Np + cfg->Nu + 1; k++)
        g_step[k] = g_step[k-1] + g_impulse[k + delay - 1];

    /* Fill G matrix: G[i][j] = g_step[i + N1 - j] */
    for (int i = 0; i < Np; i++)
        for (int j = 0; j < cfg->Nu; j++) {
            int idx = (i + cfg->N1) - j;
            if (idx >= 0 && idx < Np + cfg->Nu + 1)
                cfg->G[i * cfg->Nu + j] = g_step[idx];
        }

    for (int i = 0; i < Np; i++) cfg->f_vec[i] = 0.0;

    free(g_impulse); free(g_step); free(dA); free(num_copy);
}

double dac_gpc_compute_control(DACGPConfig* cfg,
                                const DACRingBuffer* y_buf,
                                const DACRingBuffer* u_buf,
                                const double* future_setpoint) {
    if (!cfg || !y_buf || !u_buf) return 0.0;

    int Np = cfg->N2 - cfg->N1 + 1;
    int Nu = cfg->Nu;

    double y = dac_buffer_get(y_buf, 0);
    for (int i = 0; i < Np; i++) cfg->f_vec[i] = y;

    double* wmf = (double*)calloc(Np, sizeof(double));
    for (int i = 0; i < Np; i++)
        wmf[i] = (future_setpoint ? future_setpoint[i] : cfg->w[i])
                 - cfg->f_vec[i];

    /* G^T (w - f) */
    double* GTw = (double*)calloc(Nu, sizeof(double));
    for (int j = 0; j < Nu; j++)
        for (int i = 0; i < Np; i++)
            GTw[j] += cfg->G[i * cfg->Nu + j] * wmf[i];

    /* H = G^T G + lambda I */
    double* H = (double*)calloc(Nu * Nu, sizeof(double));
    for (int i = 0; i < Nu; i++)
        for (int j = 0; j < Nu; j++) {
            double s = 0.0;
            for (int k = 0; k < Np; k++)
                s += cfg->G[k * cfg->Nu + i] * cfg->G[k * cfg->Nu + j];
            H[i * Nu + j] = s + (i == j ? cfg->lambda : 0.0);
        }

    /* Cholesky: H = L L^T */
    double* L = (double*)calloc(Nu * Nu, sizeof(double));
    bool ok = true;
    for (int i = 0; i < Nu && ok; i++) {
        for (int j = 0; j <= i; j++) {
            double s = H[i * Nu + j];
            for (int k = 0; k < j; k++)
                s -= L[i * Nu + k] * L[j * Nu + k];
            if (i == j) {
                if (s <= 0) { ok = false; break; }
                L[i * Nu + i] = sqrt(s);
            } else {
                L[i * Nu + j] = s / L[j * Nu + j];
            }
        }
    }

    double du = 0.0;
    if (ok) {
        /* Forward: L y = GTw */
        double* ys = (double*)calloc(Nu, sizeof(double));
        for (int i = 0; i < Nu; i++) {
            double s = GTw[i];
            for (int j = 0; j < i; j++) s -= L[i * Nu + j] * ys[j];
            ys[i] = s / L[i * Nu + i];
        }
        /* Back: L^T du = y */
        double* dus = (double*)calloc(Nu, sizeof(double));
        for (int i = Nu - 1; i >= 0; i--) {
            double s = ys[i];
            for (int j = i + 1; j < Nu; j++)
                s -= L[j * Nu + i] * dus[j];
            dus[i] = s / L[i * Nu + i];
        }
        du = dus[0];
        free(ys); free(dus);
    } else {
        du = 0.1 * wmf[0];
    }

    double u_prev = dac_buffer_get(u_buf, 1);
    double u = u_prev + du;

    free(wmf); free(GTw); free(H); free(L);
    return u;
}

void dac_gpc_set_reference(DACGPConfig* cfg, double y, double r, double alpha) {
    if (!cfg) return;
    int Np = cfg->N2 - cfg->N1 + 1;
    for (int j = 0; j < Np; j++) {
        double a_j = pow(alpha, j + 1);
        cfg->w[j] = a_j * y + (1.0 - a_j) * r;
    }
}

double dac_gpc_step(DACGPConfig* cfg, double y, double r,
                     DACRingBuffer* u_buf, DACRingBuffer* y_buf) {
    if (!cfg) return 0.0;
    dac_gpc_set_reference(cfg, y, r, 0.5);
    return dac_gpc_compute_control(cfg, y_buf, u_buf, cfg->w);
}

/* ============================================================================
 * One-Step-Ahead Controllers
 * Ref: Goodwin, Ramadge & Caines (1980), IEEE TAC, 25(3), 449-456.
 * ============================================================================ */

double dac_str_one_step_ahead(const double* theta, const DACRegressionVector* reg,
                               double y_target, double* y_pred) {
    if (!theta || !reg) return 0.0;
    double y_hat = 0.0;
    for (int i = 0; i < reg->na + reg->nb; i++)
        y_hat += theta[i] * reg->phi[i];
    if (y_pred) *y_pred = y_hat;
    double b0 = theta[reg->na];
    if (dac_abs_s(b0) < DAC_EPS) b0 = 1.0;
    return (y_target - y_hat + b0 * reg->phi[reg->na]) / b0;
}

double dac_str_weighted_one_step(const double* theta,
                                  const DACRegressionVector* reg,
                                  double y_target, double lambda,
                                  double* y_pred) {
    if (!theta || !reg) return 0.0;
    double b0 = theta[reg->na];
    if (dac_abs_s(b0) < DAC_EPS) b0 = 1.0;
    double rest = 0.0;
    for (int i = 0; i < reg->na + reg->nb; i++)
        rest += theta[i] * reg->phi[i];
    rest -= b0 * reg->phi[reg->na];
    if (y_pred) *y_pred = rest;
    return b0 * (y_target - rest) / (b0 * b0 + lambda);
}

/* ============================================================================
 * STR Stability and Convergence Analysis
 * ============================================================================ */

DACStability dac_str_closed_loop_stability(const DACDiophantineResult* design,
                                            const double* A, int na,
                                            const double* B, int nb, int delay) {
    if (!design || !design->solvable || !A || !B) return DAC_UNSTABLE;
    int nr = design->R.order + 1;
    int ns = design->S.order + 1;
    int nc = dac_max_s(na + nr, nb + ns + delay);
    double* A_cl = (double*)calloc(nc + 2, sizeof(double));
    for (int i = 0; i <= na; i++)
        for (int j = 0; j < nr; j++)
            A_cl[i+j] += A[i] * design->R.coeffs[j];
    for (int i = 0; i <= nb; i++)
        for (int j = 0; j < ns; j++)
            A_cl[i+j+delay] += B[i] * design->S.coeffs[j];

    int n = nc + 1;
    double* jury = (double*)malloc((n+1)*sizeof(double));
    memcpy(jury, A_cl, (n+1)*sizeof(double));
    bool stable = true;
    int m = n;
    while (m > 0 && stable) {
        if (dac_abs_s(jury[0]) < DAC_EPS) {
            for (int i = 1; i <= m; i++) jury[i-1] = jury[i];
            m--; continue;
        }
        if (dac_abs_s(jury[m]/jury[0]) >= 1.0 - DAC_EPS) { stable = false; break; }
        double* next = (double*)calloc(m, sizeof(double));
        for (int i = 0; i < m; i++)
            next[i] = jury[i] - (jury[m]/jury[0]) * jury[m-i];
        memcpy(jury, next, m*sizeof(double));
        free(next);
        m--;
    }
    free(A_cl); free(jury);
    return stable ? DAC_STABLE : DAC_UNSTABLE;
}

bool dac_str_convergence_conditions(const DACAdaptiveController* ctrl,
                                     bool is_minimum_phase,
                                     DACPersistExcitation pe) {
    if (!ctrl) return false;
    if (!is_minimum_phase) return false;
    if (pe < DAC_PE_MODERATE) return false;
    if (ctrl->robust_mod == DAC_MOD_NONE && ctrl->k > 500) return false;
    return true;
}

double dac_str_spectral_radius(const double* A_cl, int n) {
    if (!A_cl || n <= 0) return 1e10;
    double* C = (double*)calloc(n*n, sizeof(double));
    for (int j = 0; j < n; j++) C[j] = -A_cl[j+1]/A_cl[0];
    for (int i = 1; i < n; i++) C[i*n+i-1] = 1.0;
    double* v = (double*)calloc(n, sizeof(double));
    v[0] = 1.0;
    double lam = 0.0;
    for (int iter = 0; iter < 50; iter++) {
        double* nv = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                nv[i] += C[i*n+j] * v[j];
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += nv[i]*nv[i];
        norm = sqrt(norm);
        if (norm < DAC_EPS) break;
        double diff = dac_abs_s(norm - lam);
        for (int i = 0; i < n; i++) v[i] = nv[i]/norm;
        lam = norm;
        free(nv);
        if (diff < DAC_EIGEN_TOL) break;
    }
    free(C); free(v);
    return lam;
}

bool dac_str_detect_bursting(const double* error_history, int N,
                              double threshold, int window) {
    if (!error_history || N < window*2) return false;
    double rm = 0.0, rv = 0.0;
    for (int i = N-window; i < N; i++) rm += error_history[i];
    rm /= (double)window;
    for (int i = N-window; i < N; i++) {
        double d = error_history[i] - rm; rv += d*d;
    }
    rv /= (double)window;
    int ln = N - window;
    if (ln < 10) return false;
    double lm = 0.0, lv = 0.0;
    for (int i = 0; i < ln; i++) lm += error_history[i];
    lm /= (double)ln;
    for (int i = 0; i < ln; i++) {
        double d = error_history[i] - lm; lv += d*d;
    }
    lv /= (double)ln;
    if (lv < DAC_EPS) lv = DAC_EPS;
    return (rv / lv) > threshold;
}

/* ============================================================================
 * Practical STR Utilities
 * ============================================================================ */

double dac_str_anti_windup(double u_raw, double u_min, double u_max,
                            DACRingBuffer* u_buf) {
    double u_sat = (u_raw > u_max) ? u_max :
                   ((u_raw < u_min) ? u_min : u_raw);
    if (u_buf) dac_buffer_push(u_buf, u_sat);
    return u_sat;
}

void dac_str_bumpless_transfer(DACDiophantineResult* new_design,
                                const DACDiophantineResult* old_design,
                                DACRingBuffer* u_buf, DACRingBuffer* y_buf) {
    if (!new_design || !u_buf || !y_buf) return;
    if (!new_design->solvable) return;
    (void)old_design;
}

double dac_str_recommended_Ts(double bandwidth_hz) {
    if (bandwidth_hz <= 0.0) return DAC_DEFAULT_TS;
    return 1.0 / (DAC_NYQUIST_FACTOR * bandwidth_hz);
}

bool dac_str_supervisor(double error, double threshold,
                         int* violation_count, int max_violations) {
    if (!violation_count) return false;
    if (dac_abs_s(error) > threshold)
        (*violation_count)++;
    else
        *violation_count = 0;
    return (*violation_count) >= max_violations;
}
