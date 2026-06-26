/**
 * @file example_rls_identification.c
 * @brief Demonstrates RLS parameter identification with PE analysis.
 *
 * Uses RLS to identify parameters of a simple linear system.
 * Shows how PE of the input affects parameter convergence.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "pe_core.h"
#include "pe_estimation.h"

int main(void)
{
    printf("=== RLS Parameter Identification with PE Analysis ===\n\n");

    /* True system: y(t) = 0.5*u(t-1) + 0.3*u(t-2) + noise */
    double theta_true[2] = {0.5, 0.3};
    int dim = 2;
    int N = 200;

    /* Initialize RLS estimator */
    pe_rls_estimator_t rls;
    pe_rls_init(&rls, dim, 0.99, 1000.0);

    /* Generate PE input (sum of 3 sinusoids) */
    printf("Using PE input (sum of 3 sinusoids)...\n");
    double pe_level_track[200];

    for (int k = 0; k < N; k++) {
        double t = k * 0.01;
        /* u(t) = sum of 3 sinusoids (PE of order 6) */
        double y = theta_true[0] * (k > 0 ? sin(2.0*M_PI*1.0*(t-0.01)) + 0.8*sin(2.0*M_PI*2.7*(t-0.01)) + 0.6*sin(2.0*M_PI*5.3*(t-0.01)) : 0.0)
                 + theta_true[1] * (k > 1 ? sin(2.0*M_PI*1.0*(t-0.02)) + 0.8*sin(2.0*M_PI*2.7*(t-0.02)) + 0.6*sin(2.0*M_PI*5.3*(t-0.02)) : 0.0);

        /* Build regressor: [u(t-1), u(t-2)] */
        pe_regressor_t reg;
        pe_regressor_init(&reg, dim);
        double t1 = t - 0.01, t2 = t - 0.02;
        reg.components[0] = (k > 0) ? sin(2.0*M_PI*1.0*t1) + 0.8*sin(2.0*M_PI*2.7*t1) + 0.6*sin(2.0*M_PI*5.3*t1) : 0.0;
        reg.components[1] = (k > 1) ? sin(2.0*M_PI*1.0*t2) + 0.8*sin(2.0*M_PI*2.7*t2) + 0.6*sin(2.0*M_PI*5.3*t2) : 0.0;
        reg.timestamp = t;

        double pe_level;
        pe_rls_update_pe(&rls, &reg, y, &pe_level);
        pe_level_track[k] = pe_level;

        pe_regressor_free(&reg);
    }

    printf("Final parameter estimates:\n");
    printf("  theta[0] = %.6f (true: %.6f)\n", rls.theta[0], theta_true[0]);
    printf("  theta[1] = %.6f (true: %.6f)\n", rls.theta[1], theta_true[1]);
    printf("  Estimate error: ||theta - theta_true|| = %.6f\n",
        sqrt((rls.theta[0]-theta_true[0])*(rls.theta[0]-theta_true[0]) +
             (rls.theta[1]-theta_true[1])*(rls.theta[1]-theta_true[1])));
    printf("  Final PE level: %.6f\n", pe_level_track[N-1]);
    printf("  Covariance trace: %.6f\n\n", rls.P[0] + rls.P[3]);

    int pe_verified = pe_rls_verify_covariance_decay(&rls, 0.01);
    printf("PE verified by covariance decay: %s\n", pe_verified ? "YES" : "NO");

    free(rls.theta); free(rls.P);
    return 0;
}
