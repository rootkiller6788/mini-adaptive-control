/**
 * @file bench_pe.c
 * @brief Performance benchmark for PE detection methods.
 *
 * Compares execution time of different PE detection methods
 * for various regressor dimensions and window sizes.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#include "pe_core.h"
#include "pe_detection.h"
#include "pe_signal.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double get_time_ms(void) {
    return (double)clock() / (CLOCKS_PER_SEC / 1000.0);
}

static void fill_pe_regressors(pe_regressor_t *regs, int N, int dim) {
    for (int k = 0; k < N; k++) {
        pe_regressor_init(&regs[k], dim);
        double t = k * 0.01;
        for (int d = 0; d < dim; d++)
            regs[k].components[d] = sin(2.0 * M_PI * (1.0 + 0.7 * d) * t);
        regs[k].timestamp = t;
    }
}

int main(void) {
    printf("=== PE Detection Benchmark ===\n\n");
    int dims[] = {2, 4, 8};
    int sizes[] = {50, 100, 200};

    for (int di = 0; di < 3; di++) {
        int dim = dims[di];
        printf("Dimension p=%d:\n", dim);

        for (int si = 0; si < 3; si++) {
            int N = sizes[si];
            pe_regressor_t *regs = (pe_regressor_t *)malloc((size_t)N * sizeof(pe_regressor_t));
            fill_pe_regressors(regs, N, dim);

            pe_verification_result_t result;
            double t_start = get_time_ms();
            pe_detect_eigenvalue_method(regs, N, &result);
            double t_eig = get_time_ms() - t_start;
            pe_verification_result_free(&result);

            t_start = get_time_ms();
            pe_detect_determinant_ratio(regs, N, 1e-8, &result);
            double t_det = get_time_ms() - t_start;
            pe_verification_result_free(&result);

            printf("  N=%3d: eigenvalue=%.3fms, determinant=%.3fms | PE=%s\n",
                   N, t_eig, t_det, result.pe_holds ? "YES" : "NO");

            for (int k = 0; k < N; k++) pe_regressor_free(&regs[k]);
            free(regs);
        }
        printf("\n");
    }
    printf("=== Benchmark Complete ===\n");
    return 0;
}
