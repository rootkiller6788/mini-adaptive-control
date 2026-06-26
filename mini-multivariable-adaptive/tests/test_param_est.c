/* test_param_est.c -- Tests for MIMO Parameter Estimation */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "mimo_core.h"
#include "mimo_param_est.h"

int main(void) {
    printf("=== Test: Parameter Estimation ===\n");
    /* Test RLS */
    MimoRLS* rls = mimo_rls_create(2, 0.98, 100.0);
    assert(rls != NULL);

    double phi[2] = {1.0, 0.5};
    double theta_out[2];
    int ret = mimo_rls_update(rls, phi, 2.5, theta_out, NULL);
    printf("  RLS update: ret=%d, theta=[%.4f, %.4f]\n", ret, theta_out[0], theta_out[1]);

    double info = mimo_rls_information(rls);
    printf("  RLS information: %.4f\n", info);

    mimo_rls_free(rls);

    /* Test Gradient */
    MimoGradient* grad = mimo_gradient_create(2, 0.1);
    assert(grad != NULL);
    ret = mimo_gradient_update(grad, phi, 2.5, theta_out, 0.01);
    printf("  Gradient update: ret=%d, theta=[%.4f, %.4f]\n", ret, theta_out[0], theta_out[1]);
    mimo_gradient_free(grad);

    /* Test AIC */
    double errors[5] = {0.1, -0.2, 0.05, 0.15, -0.1};
    double aic = mimo_aic(errors, 5, 2);
    double bic = mimo_bic(errors, 5, 2);
    printf("  AIC=%.4f, BIC=%.4f\n", aic, bic);

    printf("ALL PARAM EST TESTS PASSED\n");
    return 0;
}
