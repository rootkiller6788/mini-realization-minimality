/**
 * @file bench_realization.c
 * @brief Performance benchmarks for minimal realization operations
 *
 * Benchmarks: matrix multiplication, rank computation, eigenvalue computation,
 * Kalman decomposition, and balanced realization on increasing system sizes.
 */
#include "minimal_realization.h"
#include "balanced_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

static void bench_matrix_mul(size_t n) {
    printf("  matrix_mul %zux%zu * %zux%zu... ", n, n, n, n);
    matrix_t A = matrix_alloc(n, n);
    matrix_t B = matrix_alloc(n, n);
    matrix_t C = matrix_alloc(n, n);
    matrix_set_identity(&A);
    matrix_set_identity(&B);

    double t0 = get_time_sec();
    for (int rep = 0; rep < 10; rep++) {
        matrix_mul(&A, &B, &C);
    }
    double t1 = get_time_sec();
    printf("%.3f ms/op\n", (t1 - t0) * 1000.0 / 10.0);

    matrix_free(&A); matrix_free(&B); matrix_free(&C);
}

static void bench_rank(size_t n) {
    printf("  matrix_rank %zux%zu... ", n, n);
    matrix_t A = matrix_alloc(n, n);
    matrix_set_identity(&A);

    double t0 = get_time_sec();
    for (int rep = 0; rep < 20; rep++) {
        matrix_rank(&A, 1e-12);
    }
    double t1 = get_time_sec();
    printf("%.3f ms/op\n", (t1 - t0) * 1000.0 / 20.0);

    matrix_free(&A);
}

static void bench_eigenvalues(size_t n) {
    printf("  eigenvalues %zux%zu... ", n, n);
    matrix_t A = matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) {
        matrix_set(&A, i, i, -(double)(i + 1)); /* diagonal, stable */
        if (i < n - 1) matrix_set(&A, i, i + 1, 0.1);
    }
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));

    double t0 = get_time_sec();
    matrix_eigenvalues(&A, er, ei, 200 * n);
    double t1 = get_time_sec();
    printf("%.3f ms\n", (t1 - t0) * 1000.0);

    free(er); free(ei); matrix_free(&A);
}

static void bench_kalman_decomp(size_t n) {
    printf("  kalman_decompose n=%zu... ", n);
    ss_model_t sys = ss_model_alloc(n, 1, 1);
    for (size_t i = 0; i < n; i++) {
        matrix_set(&sys.A, i, i, -(double)(i + 1));
        if (i < n - 1) matrix_set(&sys.A, i, i + 1, 1.0);
    }
    matrix_set(&sys.B, n - 1, 0, 1.0);
    matrix_set(&sys.C, 0, 0, 1.0);

    kalman_decomp_t kd = kalman_decomp_alloc(n, 1, 1);
    double t0 = get_time_sec();
    kalman_decompose(&sys, &kd);
    double t1 = get_time_sec();
    printf("%.3f ms\n", (t1 - t0) * 1000.0);

    kalman_decomp_free(&kd);
    ss_model_free(&sys);
}

int main(void) {
    printf("=== Minimal Realization Benchmarks ===\n\n");

    size_t sizes[] = {2, 5, 10, 0};

    for (size_t i = 0; sizes[i] > 0; i++) {
        printf("-- Size n=%zu --\n", sizes[i]);
        bench_matrix_mul(sizes[i]);
        bench_rank(sizes[i]);
        if (sizes[i] <= 10) bench_eigenvalues(sizes[i]);
        if (sizes[i] <= 10) bench_kalman_decomp(sizes[i]);
        printf("\n");
    }

    printf("=== Benchmarks Complete ===\n");
    return 0;
}
