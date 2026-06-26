/**
 * ex2_lpv_sim.c — LPV system simulation and stability
 *
 * L1-L4: LPV affine representation, RK4 simulation,
 * frozen-time stability, quadratic stability.
 * L6: Canonical LPV spring-mass-damper example.
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "lpv_system.h"
#include "stability.h"

int main(void) {
    printf("=== Example 2: LPV System Simulation and Stability ===\n\n");

    /* Affine LPV: spring-mass-damper with varying stiffness
     * A(theta) = [[0, 1], [-(k0+theta*k1), -c]]
     * k0=1.0, k1=0.5, c=0.2, theta in [-1,1] */
    lpv_system_t sys;
    lpv_affine_init(&sys, 2, 1, 1, 1);
    double A0[4] = {0.0, 1.0, -1.0, -0.2};
    double B0[2] = {0.0, 1.0};
    lpv_affine_set_nominal(&sys, A0, B0, NULL, NULL);
    double A1[4] = {0.0, 0.0, -0.5, 0.0};
    lpv_affine_set_variation(&sys, 0, A1, NULL, NULL, NULL);
    lpv_affine_set_param_bounds(&sys, 0, -1.0, 1.0);
    printf("A(theta) = A0 + theta*A1, theta in [-1,1]\n\n");

    /* Frozen-time stability */
    printf("Frozen-time stability check:\n");
    printf("%8s %10s %10s\n", "theta", "max Re", "stable?");
    for (int i = 0; i <= 5; i++) {
        double th = -1.0 + i*0.4, theta[] = {th};
        double A[4];
        lpv_evaluate(&sys, theta, A, NULL, NULL, NULL);
        frozen_stability_t fs;
        check_frozen_stability(A, 2, 0.0, &fs);
        printf("%8.2f %10.4f %10s\n", th, fs.spectral_abscissa,
               fs.is_stable ? "YES" : "NO");
    }

    /* Quadratic stability */
    printf("\nQuadratic stability via polytopic vertices:\n");
    lpv_system_t poly;
    lpv_affine_to_polytopic(&sys, &poly);
    quadratic_stability_t qs;
    check_quadratic_stability_lpv(&poly, &qs);
    printf("  Vertices: %d\n", poly.rep.polytopic.n_vertices);
    printf("  Stable: %s, Decay: %.6f\n",
           qs.is_quadratically_stable ? "YES" : "NO", qs.decay_rate);

    /* RK4 simulation with time-varying theta */
    printf("\nRK4 simulation (theta = sin(t)):\n");
    double x[2] = {1.0, 0.0}, u[1] = {0.0}, dt = 0.05;
    for (int step = 0; step <= 40; step++) {
        double t = step*dt, th[1] = {sin(t)};
        if (step % 8 == 0)
            printf("  t=%.2f: x=(%.4f,%.4f), theta=%.4f\n",
                   t, x[0], x[1], th[0]);
        lpv_sim_rk4(&sys, th, x, u, dt, x);
    }

    lpv_free(&poly); lpv_free(&sys);
    return 0;
}
