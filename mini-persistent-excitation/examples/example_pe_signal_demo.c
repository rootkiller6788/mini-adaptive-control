/**
 * @file example_pe_signal_demo.c
 * @brief Demonstrates PE signal generation and verification.
 *
 * Generates five different PE signal types, verifies each is PE,
 * and reports the excitation order achieved.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "pe_core.h"
#include "pe_signal.h"
#include "pe_detection.h"

int main(void)
{
    printf("=== PE Signal Generation Demo ===\n\n");
    int N = 256;
    int dim = 2;

    /* 1. Sum of sinusoids */
    printf("1. Sum-of-Sinusoids Signal\n");
    pe_signal_spec_t spec;
    pe_signal_spec_init(&spec, PE_SIGNAL_SINUSOIDAL_SUM);
    spec.num_components = 3;
    spec.amplitude = 1.0;
    spec.frequencies = (double *)malloc(3 * sizeof(double));
    spec.phases = (double *)malloc(3 * sizeof(double));
    spec.amplitudes = (double *)malloc(3 * sizeof(double));
    spec.frequencies[0] = 0.5; spec.frequencies[1] = 1.7; spec.frequencies[2] = 3.1;
    spec.phases[0] = 0.0; spec.phases[1] = 1.0; spec.phases[2] = 2.0;
    spec.amplitudes[0] = 1.0; spec.amplitudes[1] = 1.0; spec.amplitudes[2] = 1.0;

    pe_regressor_t *regs = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs[k], dim);
        double t = k * 0.02;
        regs[k].components[0] = pe_signal_sinusoidal_sum(&spec, t);
        regs[k].components[1] = pe_signal_sinusoidal_sum(&spec, t + 0.1);
        regs[k].timestamp = t;
    }
    pe_verification_result_t result;
    pe_detect_eigenvalue_method(regs, N, &result);
    printf("   PE holds: %s\n", result.pe_holds ? "YES" : "NO");
    printf("   lambda_min: %.6f, lambda_max: %.6f\n", result.condition.lambda_min, result.condition.lambda_max);
    printf("   Effective alpha: %.6f\n\n", result.condition.alpha);
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs[k]);
    free(regs);
    pe_signal_spec_free(&spec);

    /* 2. PRBS Signal */
    printf("2. PRBS Signal\n");
    pe_signal_spec_t spec2;
    pe_signal_spec_init(&spec2, PE_SIGNAL_PRBS);
    spec2.amplitude = 1.0;
    spec2.num_components = 7;
    pe_regressor_t *regs2 = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs2[k], dim);
        regs2[k].components[0] = pe_signal_prbs_generate(&spec2, k);
        regs2[k].components[1] = pe_signal_prbs_generate(&spec2, k + 100);
        regs2[k].timestamp = (double)k;
    }
    pe_detect_eigenvalue_method(regs2, N, &result);
    printf("   PE holds: %s\n", result.pe_holds ? "YES" : "NO");
    printf("   lambda_min: %.6f\n\n", result.condition.lambda_min);
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs2[k]);
    free(regs2);

    /* 3. Chirp Signal */
    printf("3. Chirp Signal\n");
    pe_signal_spec_t spec3;
    pe_signal_spec_init(&spec3, PE_SIGNAL_CHIRP);
    spec3.amplitude = 1.0;
    spec3.freq_min = 1.0; spec3.freq_max = 20.0;
    pe_regressor_t *regs3 = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs3[k], dim);
        double t = k * 0.02;
        regs3[k].components[0] = pe_signal_chirp_generate(&spec3, t, 2.0);
        regs3[k].components[1] = pe_signal_chirp_generate(&spec3, t + 0.5, 2.0);
        regs3[k].timestamp = t;
    }
    pe_detect_eigenvalue_method(regs3, N, &result);
    printf("   PE holds: %s\n", result.pe_holds ? "YES" : "NO");
    printf("   lambda_min: %.6f\n\n", result.condition.lambda_min);
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs3[k]);
    free(regs3);

    /* 4. Multisine with Schroeder Phases */
    printf("4. Multisine (Schroeder phases)\n");
    pe_signal_spec_t spec4;
    pe_signal_spec_init(&spec4, PE_SIGNAL_MULTISINE);
    spec4.num_components = 5;
    spec4.amplitude = 1.0;
    spec4.freq_min = 1.0; spec4.freq_max = 20.0;
    pe_signal_design_frequencies(&spec4, 1); /* log spacing */
    pe_regressor_t *regs4 = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs4[k], dim);
        double t = k * 0.02;
        regs4[k].components[0] = pe_signal_multisine_generate(&spec4, t);
        regs4[k].components[1] = pe_signal_multisine_generate(&spec4, t + 0.1);
        regs4[k].timestamp = t;
    }
    pe_detect_eigenvalue_method(regs4, N, &result);
    printf("   PE holds: %s\n", result.pe_holds ? "YES" : "NO");
    printf("   lambda_min: %.6f\n\n", result.condition.lambda_min);
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs4[k]);
    free(regs4);
    pe_signal_spec_free(&spec4);

    /* 5. White Noise */
    printf("5. White Noise Approximation\n");
    uint64_t seed = 12345ULL;
    pe_regressor_t *regs5 = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs5[k], dim);
        regs5[k].components[0] = pe_signal_white_noise_sample(&spec2, &seed);
        regs5[k].components[1] = pe_signal_white_noise_sample(&spec2, &seed);
        regs5[k].timestamp = (double)k;
    }
    pe_detect_eigenvalue_method(regs5, N, &result);
    printf("   PE holds: %s\n", result.pe_holds ? "YES" : "NO");
    printf("   lambda_min: %.6f\n\n", result.condition.lambda_min);
    pe_verification_result_free(&result);
    for (int k = 0; k < N; k++) pe_regressor_free(&regs5[k]);
    free(regs5);

    printf("=== Demo Complete ===\n");
    return 0;
}
