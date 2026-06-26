/**
 * @file test_core.c
 * @brief Comprehensive tests for mini-gain-scheduling
 *
 * Tests L1-L8 across all modules: data structures, interpolation,
 * LPV evaluation, linearization, controller design, stability.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "gain_schedule.h"
#include "lpv_system.h"
#include "linearization.h"
#include "controller_design.h"
#include "stability.h"
#include "scheduling_strategy.h"
#include "matrix_utils.h"

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s: ", #name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL - %s\n", msg); } while(0)

/* ──── Mock nonlinear system: inverted pendulum ──── */
static void pendulum_f(const double *x, const double *u,
                       double *dxdt, void *ud) {
    (void)ud;
    double g = 9.81, l = 1.0, b = 0.1;
    /* x = [theta; theta_dot], u = torque */
    dxdt[0] = x[1];
    dxdt[1] = (g/l)*sin(x[0]) - (b/(l*l))*x[1] + u[0]/(l*l);
}

/* ──── L1: Test gain schedule initialization ──── */
static void test_gs_init(void) {
    TEST(gs_init);
    gs_gain_schedule_t gs;
    int r = gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);
    assert(r == 0);
    assert(gs.n_points == 0);
    assert(gs.interp_method == GS_INTERP_LINEAR);
    gs_free(&gs);
    PASS();
}

/* ──── L1: Test adding operating points ──── */
static void test_gs_add_point(void) {
    TEST(gs_add_point);
    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);
    gs_operating_point_t pt;
    memset(&pt, 0, sizeof(pt));
    pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
    pt.theta[0] = 0.0;
    pt.A[0] = 0.0; pt.A[1] = 1.0; pt.A[2] = -1.0; pt.A[3] = -0.5;
    pt.B[0] = 0.0; pt.B[1] = 1.0;
    pt.C[0] = 1.0; pt.C[1] = 0.0;
    pt.D[0] = 0.0;
    /* K places poles at [-2, -3] */
    pt.K[0] = 5.0; pt.K[1] = 4.5;
    int r = gs_add_operating_point(&gs, &pt);
    assert(r == 0);
    assert(gs.n_points == 1);
    gs_free(&gs);
    PASS();
}

/* ──── L5: Test nearest-neighbor interpolation ──── */
static void test_gs_schedule_nearest(void) {
    TEST(gs_schedule_nearest);
    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_NEAREST);
    /* Two operating points */
    for (int k = 0; k < 2; k++) {
        gs_operating_point_t pt;
        memset(&pt, 0, sizeof(pt));
        pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
        pt.theta[0] = (k == 0) ? 0.0 : 1.0;
        pt.A[0]=0.0; pt.A[1]=1.0; pt.A[2]=-1.0; pt.A[3]=-0.5;
        pt.B[0]=0.0; pt.B[1]=1.0;
        pt.K[0] = (k == 0) ? 1.0 : 5.0;
        pt.K[1] = (k == 0) ? 2.0 : 7.0;
        pt.C[0] = 1.0; pt.C[1] = 0.0;
        pt.D[0] = 0.0;
        gs_add_operating_point(&gs, &pt);
    }
    gs_schedule_result_t r;
    double theta[] = {0.1};
    assert(gs_schedule(&gs, theta, 1, &r) == 0);
    /* theta=0.1 is closer to 0.0 than 1.0 */
    assert(r.nx == 2); assert(r.nu == 1);
    assert(fabs(r.K[0] - 1.0) < 0.01);
    assert(fabs(r.K[1] - 2.0) < 0.01);
    gs_free(&gs);
    PASS();
}

/* ──── L5: Test linear interpolation ──── */
static void test_gs_schedule_linear(void) {
    TEST(gs_schedule_linear);
    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);
    for (int k = 0; k < 2; k++) {
        gs_operating_point_t pt;
        memset(&pt, 0, sizeof(pt));
        pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
        pt.theta[0] = (k == 0) ? 0.0 : 1.0;
        pt.A[0]=0.0; pt.A[1]=1.0; pt.A[2]=-1.0; pt.A[3]=-0.5;
        pt.B[0]=0.0; pt.B[1]=1.0;
        pt.K[0] = (k == 0) ? 0.0 : 10.0;
        pt.K[1] = (k == 0) ? 0.0 : 10.0;
        pt.C[0] = 1.0; pt.C[1] = 0.0;
        pt.D[0] = 0.0;
        gs_add_operating_point(&gs, &pt);
    }
    gs_schedule_result_t r;
    double theta[] = {0.5};
    assert(gs_schedule(&gs, theta, 1, &r) == 0);
    /* At theta=0.5, K should be midpoint: K[0] ≈ 5.0 */
    assert(fabs(r.K[0] - 5.0) < 1.0);
    gs_free(&gs);
    PASS();
}

/* ──── L2: Test control law computation ──── */
static void test_gs_compute_control(void) {
    TEST(gs_compute_control);
    gs_schedule_result_t r;
    memset(&r, 0, sizeof(r));
    r.nx = 2; r.nu = 1; r.ny = 1;
    r.K[0] = 2.0; r.K[1] = 3.0;
    r.x_eq[0] = 0.5; r.x_eq[1] = 0.0;
    r.u_eq[0] = 1.0;
    r.u_ff[0] = 0.0;
    double x[] = {0.7, 0.1}, u[1];
    gs_compute_control(&r, x, u);
    /* u = u_eq - K*(x-x_eq) = 1.0 - 2*0.2 - 3*0.1 = 1.0 - 0.4 - 0.3 = 0.3 */
    assert(fabs(u[0] - 0.3) < 0.01);
    PASS();
}

/* ──── L4: Test frozen-time stability ──── */
static void test_gs_validate(void) {
    TEST(gs_validate);
    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);
    gs_operating_point_t pt;
    memset(&pt, 0, sizeof(pt));
    pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
    pt.theta[0] = 0.0;
    /* Stable A: eigenvalues at [-1, -2] */
    pt.A[0] = -3.0; pt.A[1] = 2.0; pt.A[2] = 0.0; pt.A[3] = -1.0;
    pt.B[0] = 0.0; pt.B[1] = 1.0;
    pt.C[0] = 1.0; pt.C[1] = 0.0;
    pt.D[0] = 0.0;
    pt.K[0] = 0.0; pt.K[1] = 0.0;  /* K=0, A_cl=A, stable */
    gs_add_operating_point(&gs, &pt);
    int r = gs_validate(&gs);
    assert(r == 0);
    gs_free(&gs);
    PASS();
}

/* ──── L1: Test LPV affine representation ──── */
static void test_lpv_affine(void) {
    TEST(lpv_affine);
    lpv_system_t sys;
    int r = lpv_affine_init(&sys, 2, 1, 1, 2);
    assert(r == 0);
    assert(sys.type == LPV_AFFINE);
    assert(sys.nx == 2);
    double A0[4] = {-1,0,0,-1};
    lpv_affine_set_nominal(&sys, A0, NULL, NULL, NULL);
    double A1[4] = {0.1,0,0,0};
    lpv_affine_set_variation(&sys, 0, A1, NULL, NULL, NULL);
    lpv_affine_set_param_bounds(&sys, 0, -1.0, 1.0);
    /* Evaluate at theta=0.5 */
    double theta[] = {0.5, 0.0};
    double A_out[4];
    lpv_evaluate(&sys, theta, A_out, NULL, NULL, NULL);
    assert(fabs(A_out[0] - (-0.95)) < 0.001);
    assert(fabs(A_out[3] - (-1.0)) < 0.001);
    lpv_free(&sys);
    PASS();
}

/* ──── L5: Test LPV RK4 simulation ──── */
static void test_lpv_rk4(void) {
    TEST(lpv_rk4);
    lpv_system_t sys;
    lpv_affine_init(&sys, 2, 1, 1, 1);
    double A0[4] = {0,1,-1,0};  /* harmonic oscillator */
    double B0[2] = {0,1};
    double A1[4] = {0,0,0,0};
    lpv_affine_set_nominal(&sys, A0, B0, NULL, NULL);
    lpv_affine_set_variation(&sys, 0, A1, NULL, NULL, NULL);
    double x[] = {1.0, 0.0}, u[] = {0.0}, x_next[2];
    double theta[] = {0.0};
    lpv_sim_rk4(&sys, theta, x, u, 0.01, x_next);
    /* Harmonic oscillator: x[0] = cos(t), at t=0.01, cos(0.01) ≈ 0.99995 */
    assert(fabs(x_next[0] - 1.0) < 0.05);
    lpv_free(&sys);
    PASS();
}

/* ──── L5: Test Jacobian computation ──── */
static void test_jacobian(void) {
    TEST(jacobian_state);
    nonlinear_system_t sys;
    sys.nx = 2; sys.nu = 1; sys.ny = 1;
    sys.f = pendulum_f; sys.h = NULL; sys.user_data = NULL;
    double x0[] = {0.0, 0.0}, u0[] = {0.0};
    double A[4];
    jacobian_state(&sys, x0, u0, A);
    /* Linearized pendulum: A = [[0,1],[g/l, -b/l^2]] at theta=0 */
    /* g/l = 9.81, -b/l^2 = -0.1 */
    assert(fabs(A[0]) < 0.01);
    assert(fabs(A[1] - 1.0) < 0.01);
    assert(fabs(A[2] - 9.81) < 0.1);
    assert(fabs(A[3] + 0.1) < 0.01);
    PASS();
}

/* ──── L5: Test equilibrium finding ──── */
static void test_equilibrium(void) {
    TEST(equilibrium_newton);
    nonlinear_system_t sys;
    sys.nx = 2; sys.nu = 1; sys.ny = 1;
    sys.f = pendulum_f; sys.h = NULL; sys.user_data = NULL;
    double x_guess[] = {0.0, 0.0}, u_fixed[] = {0.0}, x_eq[2];
    int r = find_equilibrium_newton(&sys, x_guess, u_fixed, 1e-6, 20, x_eq);
    assert(r > 0);
    /* Equilibrium of pendulum at u=0: theta=0, theta_dot=0 or theta=pi */
    assert(fabs(x_eq[0]) < 0.01 || fabs(fabs(x_eq[0]) - 3.1415926535) < 0.1);
    assert(fabs(x_eq[1]) < 0.01);
    PASS();
}

/* ──── L5: Test LQR design ──── */
static void test_lqr(void) {
    TEST(design_lqr);
    double A[4] = {0,1,0,0}, B[2] = {0,1};
    lqr_params_t params;
    memset(&params, 0, sizeof(params));
    params.Q[0] = 1.0; params.Q[1] = 0.0; params.Q[2] = 0.0; params.Q[3] = 1.0;
    params.R[0] = 1.0;
    params.has_cross_term = 0;
    double K[2], P[4];
    int r = design_lqr(A, B, &params, 2, 1, K, P);
    assert(r == 0);
    /* K should be > 0 for this simple double integrator */
    assert(K[0] > 0.0);
    assert(K[1] > 0.0);
    PASS();
}

/* ──── L4: Test Lyapunov equation ──── */
static void test_lyapunov(void) {
    TEST(solve_lyapunov);
    double A[4] = {-1,0,0,-2};
    double Q[4] = {1,0,0,1};
    lyapunov_result_t r;
    int ret = solve_lyapunov_continuous(A, Q, 2, &r);
    assert(ret == 0);
    assert(r.converged);
    assert(r.is_positive_definite);
    assert(r.min_eigenvalue > 0.0);
    PASS();
}

/* ──── L4: Test frozen stability ──── */
static void test_frozen_stability(void) {
    TEST(check_frozen_stability);
    double A[4] = {-1,0,0,-2};
    frozen_stability_t fs;
    int r = check_frozen_stability(A, 2, 0.0, &fs);
    assert(r == 0);
    assert(fs.is_stable == 1);
    assert(fs.spectral_abscissa < 0.0);
    assert(fs.stability_margin > 0.0);
    PASS();
}

/* ──── L8: Test gap metric ──── */
static void test_gap_metric(void) {
    TEST(compute_gap_metric);
    double A1[4] = {-1,0,0,-2}, B1[2] = {0,1};
    double C1[2] = {1,0}, D1[1] = {0};
    double A2[4] = {-1.1,0,0,-1.9}, B2[2] = {0,1};
    double C2[2] = {1,0}, D2[1] = {0};
    double gap = compute_gap_metric(A1,B1,C1,D1, A2,B2,C2,D2, 2,1,1);
    assert(gap >= 0.0 && gap <= 1.0);
    PASS();
}

/* ──── L5: Test scheduling strategy ──── */
static void test_scheduling_strategy(void) {
    TEST(scheduling_strategy);
    scheduling_state_t state;
    interp_config_t icfg;
    icfg.method = GS_INTERP_LINEAR;
    icfg.poly_order = 3;
    icfg.spline_smoothing = 0.0;
    icfg.hysteresis_band = 0.01;
    ss_init(&state, &icfg);
    assert(state.initialized == 0);

    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_LINEAR);
    gs_operating_point_t pt;
    memset(&pt, 0, sizeof(pt));
    pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
    pt.theta[0] = 0.0;
    pt.A[0]=0.0; pt.A[1]=1.0; pt.A[2]=-1.0; pt.A[3]=-0.5;
    pt.B[0]=0.0; pt.B[1]=1.0;
    pt.K[0]=2.0; pt.K[1]=3.0;
    pt.C[0]=1.0; pt.C[1]=0.0; pt.D[0]=0.0;
    gs_add_operating_point(&gs, &pt);

    double theta[] = {0.0}, x[] = {0.1, 0.0}, u_out[1];
    gs_schedule_result_t result;
    int r = ss_schedule_with_bumpless(&state, &gs, theta, 1, x, 0.01, &result, u_out);
    assert(r == 0);
    assert(state.initialized == 1);
    gs_free(&gs);
    PASS();
}

/* ──── L1: Test grid automatic generation ──── */
static void test_grid_auto(void) {
    TEST(grid_automatic);
    gs_grid_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.ntheta = 2;
    cfg.theta_min[0] = 0.0; cfg.theta_max[0] = 1.0;
    cfg.theta_min[1] = -1.0; cfg.theta_max[1] = 1.0;
    cfg.n_points[0] = 3; cfg.n_points[1] = 2;
    cfg.uniform_spacing = 1;
    gs_operating_point_t pts[GS_MAX_GRID_POINTS];
    int n;
    int r = ss_grid_automatic(&cfg, pts, &n);
    assert(r == 0);
    assert(n == 6);  /* 3 x 2 = 6 */
    /* Check first point */
    assert(fabs(pts[0].theta[0] - 0.0) < 0.01);
    assert(fabs(pts[0].theta[1] - (-1.0)) < 0.01);
    /* Check last point */
    assert(fabs(pts[5].theta[0] - 1.0) < 0.01);
    assert(fabs(pts[5].theta[1] - 1.0) < 0.01);
    PASS();
}

/* ──── L5: Test polynomial interpolation ──── */
static void test_gs_schedule_polynomial(void) {
    TEST(gs_schedule_polynomial);
    gs_gain_schedule_t gs;
    gs_init(&gs, 1, GS_VAR_SLOW, GS_INTERP_POLYNOMIAL);
    for (int k = 0; k < 3; k++) {
        gs_operating_point_t pt;
        memset(&pt, 0, sizeof(pt));
        pt.nx = 2; pt.nu = 1; pt.ny = 1; pt.ntheta = 1;
        pt.theta[0] = (double)k;
        pt.A[0]=0;pt.A[1]=1;pt.A[2]=-1;pt.A[3]=-0.5;
        pt.B[0]=0;pt.B[1]=1;
        pt.K[0] = k * 2.0; pt.K[1] = k * 3.0;
        pt.C[0]=1;pt.C[1]=0;pt.D[0]=0;
        gs_add_operating_point(&gs, &pt);
    }
    gs_schedule_result_t r;
    double theta[] = {1.5};
    assert(gs_schedule(&gs, theta, 1, &r) == 0);
    /* K should be around 3.0, 4.5 for theta=1.5 (midpoint of 1 and 2) */
    assert(fabs(r.K[0] - 3.0) < 1.0);
    gs_free(&gs);
    PASS();
}

/* ──── L5: Test LPV state transition matrix ──── */
static void test_state_transition(void) {
    TEST(state_transition);
    lpv_system_t sys;
    lpv_affine_init(&sys, 2, 1, 1, 1);
    double A0[4] = {0,1,-1,0}, A1[4] = {0,0,0,0};
    lpv_affine_set_nominal(&sys, A0, NULL, NULL, NULL);
    lpv_affine_set_variation(&sys, 0, A1, NULL, NULL, NULL);
    double theta[] = {0.0}, Phi[4];
    int r = lpv_state_transition(&sys, theta, 0.01, Phi);
    assert(r == 0);
    /* For small dt, expm(A*dt) ≈ I + A*dt. Check magnitude matches dt. */
    assert(fabs(Phi[0] - 1.0) < 0.02);
    assert(fabs(fabs(Phi[1]) - 0.01) < 0.001);  /* |sin(0.01)| ≈ 0.01 */
    lpv_free(&sys);
    PASS();
}

/* ──── L5: Test controller family interpolation ──── */
static void test_controller_family(void) {
    TEST(controller_family);
    controller_family_t family;
    controller_family_init(&family, 1, 2, 1, 1);
    local_controller_t c0, c1;
    memset(&c0, 0, sizeof(c0)); memset(&c1, 0, sizeof(c1));
    c0.nx = 2; c0.nu = 1; c0.ny = 1;
    c1.nx = 2; c1.nu = 1; c1.ny = 1;
    c0.K[0] = 1.0; c0.K[1] = 2.0;
    c1.K[0] = 5.0; c1.K[1] = 8.0;
    double th0[] = {0.0}, th1[] = {1.0};
    controller_family_add(&family, th0, &c0);
    controller_family_add(&family, th1, &c1);
    /* Interpolate at theta=0.25 */
    local_controller_t c_out;
    double th_q[] = {0.25};
    int r = controller_interpolate(&family, th_q, GS_INTERP_LINEAR, &c_out);
    assert(r == 0);
    assert(fabs(c_out.K[0] - 2.0) < 1.0);  /* closer to 1.0 */
    PASS();
}

/* ──── L5: Test observer design ──── */
static void test_observer(void) {
    TEST(design_observer);
    /* Fully observable system: A = [[0,1],[1,0]], C = [1,0] */
    double A[4] = {0, 1, 1, 0}, C[2] = {1, 0};
    pole_place_params_t pp;
    memset(&pp, 0, sizeof(pp));
    pp.desired_poles[0] = -3.0; pp.desired_poles[1] = -4.0;
    pp.n_poles = 2;
    pp.use_robust_assign = 0;
    observer_result_t obs;
    int r = design_observer(A, C, &pp, 2, 1, &obs);
    assert(r == 0);
    assert(obs.is_stable == 1);
    PASS();
}

/* ──── L4: Test decay rate ──── */
static void test_decay_rate(void) {
    TEST(compute_decay_rate);
    double A[4] = {-1,0,0,-2};
    double alpha;
    int r = compute_decay_rate(A, 2, &alpha);
    assert(r == 0);
    assert(alpha > 0.0);
    PASS();
}

/* ──── L4: Test quadratic stability ──── */
static void test_quadratic_stability(void) {
    TEST(quadratic_stability);
    lpv_system_t sys;
    lpv_polytopic_init(&sys, 2, 1, 1, 2);
    double A1[4] = {-1,0,0,-2}, A2[4] = {-2,0,0,-1};
    lpv_polytopic_set_vertex(&sys, 0, A1, NULL, NULL, NULL);
    lpv_polytopic_set_vertex(&sys, 1, A2, NULL, NULL, NULL);
    quadratic_stability_t qs;
    int r = check_quadratic_stability_lpv(&sys, &qs);
    assert(r == 0);
    assert(qs.vertices_checked == 2);
    lpv_free(&sys);
    PASS();
}

int main(void) {
    printf("=== mini-gain-scheduling Test Suite ===\n\n");

    /* L1: Definitions */
    test_gs_init();
    test_gs_add_point();
    test_lpv_affine();

    /* L2: Core operations */
    test_gs_compute_control();

    /* L4: Stability */
    test_frozen_stability();
    test_lyapunov();
    test_gs_validate();
    test_decay_rate();
    test_quadratic_stability();

    /* L5: Algorithms */
    test_gs_schedule_nearest();
    test_gs_schedule_linear();
    test_gs_schedule_polynomial();
    test_jacobian();
    test_equilibrium();
    test_lqr();
    test_lpv_rk4();
    test_state_transition();
    test_controller_family();
    test_observer();
    test_scheduling_strategy();
    test_grid_auto();

    /* L8: Advanced */
    test_gap_metric();

    printf("\n=== Results: %d/%d tests passed ===\n",
           tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
