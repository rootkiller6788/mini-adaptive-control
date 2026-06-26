/**
 * ex3_stability.c — Stability analysis for gain-scheduled systems
 *
 * L4: Frozen-time, Lyapunov, quadratic stability, rate bounds.
 * L6: Comprehensive stability analysis example.
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "stability.h"
#include "lpv_system.h"
#include "matrix_utils.h"

int main(void) {
    printf("=== Example 3: Stability Analysis ===\n\n");

    /* 1. Frozen-time stability of a 3x3 system */
    printf("1. Frozen-Time Stability (3x3 system):\n");
    double A[9] = {-2, 1, 0, -1, -3, 0, 0, 0, -1};
    frozen_stability_t fs;
    check_frozen_stability(A, 3, 0.0, &fs);
    printf("   Spectral abscissa: %.4f\n", fs.spectral_abscissa);
    printf("   Stability margin:  %.4f\n", fs.stability_margin);
    printf("   Is stable: %s\n\n", fs.is_stable ? "YES" : "NO");

    /* 2. Lyapunov equation and decay rate */
    printf("2. Lyapunov Equation and Decay Rate:\n");
    double As[4] = {-1, 0, 0, -2}, Q[4] = {1,0,0,1};
    lyapunov_result_t lr;
    solve_lyapunov_continuous(As, Q, 2, &lr);
    printf("   P min eigenvalue: %.6f\n", lr.min_eigenvalue);
    printf("   P max eigenvalue: %.6f\n", lr.max_eigenvalue);
    printf("   P condition: %.4f\n", lr.condition_number);
    printf("   P > 0: %s\n", lr.is_positive_definite ? "YES" : "NO");

    double alpha;
    compute_decay_rate(As, 2, &alpha);
    printf("   Decay rate: %.6f\n\n", alpha);

    /* 3. Quadratic stability of polytopic LPV */
    printf("3. Quadratic Stability (Polytopic LPV):\n");
    lpv_system_t poly;
    lpv_polytopic_init(&poly, 2, 1, 1, 4);
    /* Four vertex systems */
    double Av[4][4] = {
        {-1,0,0,-2}, {-2,0,0,-1}, {-1.5,0,0,-1.5}, {-0.8,0,0,-2.5}
    };
    for (int v = 0; v < 4; v++)
        lpv_polytopic_set_vertex(&poly, v, Av[v], NULL, NULL, NULL);
    quadratic_stability_t qs;
    check_quadratic_stability_lpv(&poly, &qs);
    printf("   Vertices checked: %d\n", qs.vertices_checked);
    printf("   Quadratically stable: %s\n",
           qs.is_quadratically_stable ? "YES" : "NO");
    printf("   Decay rate bound: %.6f\n\n", qs.decay_rate);

    /* 4. Gap metric between two similar systems */
    printf("4. Gap Metric:\n");
    double A1[4] = {-1,0,0,-2}, B1[2] = {0,1};
    double C1[2] = {1,0}, D1[1] = {0};
    double A2[4] = {-1.05,0,0,-1.95}, B2[2] = {0,1};
    double C2[2] = {1,0}, D2[1] = {0};
    double gap = compute_gap_metric(A1,B1,C1,D1, A2,B2,C2,D2, 2,1,1);
    printf("   Gap(P1, P2) = %.6f\n", gap);

    /* 5. Parameter-dependent Lyapunov function */
    printf("\n5. Parameter-Dependent Lyapunov Function:\n");
    lpv_system_t aff;
    lpv_affine_init(&aff, 2, 1, 1, 1);
    lpv_affine_set_nominal(&aff, A1, B1, NULL, NULL);
    double A1var[4] = {0.1,0,0,0};
    lpv_affine_set_variation(&aff, 0, A1var, NULL, NULL, NULL);
    lpv_affine_set_param_bounds(&aff, 0, -1.0, 1.0);
    double P0[4], Pi[4];
    int feasible;
    compute_parameter_dependent_lyapunov(&aff, P0, Pi, 1, &feasible);
    printf("   Feasible: %s\n", feasible ? "YES" : "NO");
    if (feasible) {
        printf("   P0 = [[%.4f, %.4f], [%.4f, %.4f]]\n",
               P0[0], P0[1], P0[2], P0[3]);
    }

    printf("\n=== Stability Analysis Complete ===\n");
    lpv_free(&aff); lpv_free(&poly);
    return 0;
}
