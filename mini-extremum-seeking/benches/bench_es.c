/**
 * @file bench_es.c
 * @brief Performance benchmark for ES step operations
 *
 * Measures throughput of core ES operations (filters, perturbation, step)
 * in iterations per second for different algorithm variants.
 */

#include "extremum_seeking.h"
#include "classical_es.h"
#include "newton_es.h"
#include "sliding_mode_es.h"
#include "discrete_es.h"
#include <stdio.h>
#include <time.h>

static double cost_fn(double theta, void *d) {
    (void)d;
    return theta * theta;
}

static double bench_classical(long n_iter, double dt)
{
    es_classical_config_t cfg;
    es_classical_config_init(&cfg, 100.0, dt);
    es_controller_t *ctrl = es_classical_create(&cfg);
    es_set_cost_function(ctrl, cost_fn, NULL);

    clock_t start = clock();
    for (long i = 0; i < n_iter; i++) { es_step(ctrl); }
    clock_t end = clock();

    es_classical_destroy(ctrl);
    return (double)(end - start) / CLOCKS_PER_SEC;
}

static double bench_newton(long n_iter, double dt)
{
    es_newton_config_t cfg;
    es_newton_config_init(&cfg, 100.0, dt);
    es_newton_controller_t *ctrl = es_newton_create(&cfg);
    es_set_cost_function(&ctrl->base, cost_fn, NULL);

    clock_t start = clock();
    for (long i = 0; i < n_iter; i++) { es_newton_step(ctrl); }
    clock_t end = clock();

    es_newton_destroy(ctrl);
    return (double)(end - start) / CLOCKS_PER_SEC;
}

static double bench_sliding_mode(long n_iter, double dt)
{
    es_sm_config_t cfg;
    es_sm_config_init(&cfg, 5.0, 100.0, dt);
    es_sliding_mode_controller_t *ctrl = es_sm_create(&cfg);
    ctrl->cost_func = cost_fn;

    clock_t start = clock();
    for (long i = 0; i < n_iter; i++) { es_sm_step(ctrl); }
    clock_t end = clock();

    es_sm_destroy(ctrl);
    return (double)(end - start) / CLOCKS_PER_SEC;
}

static double bench_discrete(long n_iter, double Ts)
{
    es_discrete_config_t cfg;
    es_discrete_config_init(&cfg, 100.0, Ts);
    es_discrete_controller_t *ctrl = es_discrete_create(&cfg);
    ctrl->cost_func = cost_fn;

    clock_t start = clock();
    for (long i = 0; i < n_iter; i++) { es_discrete_step(ctrl); }
    clock_t end = clock();

    es_discrete_destroy(ctrl);
    return (double)(end - start) / CLOCKS_PER_SEC;
}

int main(void)
{
    long N = 500000;
    double dt = 0.0001;

    printf("=== ES Performance Benchmark (%ld iterations) ===\n\n", N);

    double t;

    t = bench_classical(N, dt);
    printf("Classical ES:     %10.3f s  (%8.0f steps/s)\n",
           t, (double)N / t);

    t = bench_newton(N, dt);
    printf("Newton ES:        %10.3f s  (%8.0f steps/s)\n",
           t, (double)N / t);

    t = bench_sliding_mode(N, dt);
    printf("Sliding Mode ES:  %10.3f s  (%8.0f steps/s)\n",
           t, (double)N / t);

    t = bench_discrete(N, dt);
    printf("Discrete ES:      %10.3f s  (%8.0f steps/s)\n",
           t, (double)N / t);

    printf("\n=== Done ===\n");
    return 0;
}
