#include "pod_core.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Performance benchmark for POD computation */
int main(void) {
    int n = 100, m = 50;
    printf("POD Benchmark: n=%d, m=%d\n", n, m);

    /* Build random snapshot matrix */
    double** X = pod_mat_alloc(m, n);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            X[i][j] = pod_rand_normal() * 0.1;

    /* Method of snapshots */
    double t0 = pod_wallclock_ms();
    SVDecomposition* svd = pod_svd_method_of_snapshots((const double**)X, n, m);
    double t1 = pod_wallclock_ms();
    printf("Method of Snapshots SVD: %.2f ms, rank=%d\n", t1 - t0, svd->rank);

    /* Economy SVD */
    double t2 = pod_wallclock_ms();
    SVDecomposition* svd2 = pod_svd_economy((const double**)X, n, m);
    double t3 = pod_wallclock_ms();
    printf("Economy SVD (QR+Jacobi): %.2f ms, rank=%d\n", t3 - t2, svd2->rank);

    /* Matrix multiply bench */
    double** A = pod_mat_alloc(m, m);
    double** Bmat = pod_mat_alloc(m, n);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            A[i][j] = pod_rand_normal();
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            Bmat[i][j] = pod_rand_normal();
    double** Cmat = pod_mat_alloc(m, n);
    double t4 = pod_wallclock_ms();
    pod_mat_mul((const double**)A, (const double**)Bmat, Cmat, m, m, n);
    double t5 = pod_wallclock_ms();
    printf("Matrix multiply (%dx%d * %dx%d): %.2f ms\n", m, m, m, n, t5 - t4);

    pod_mat_free(A, m); pod_mat_free(Bmat, m); pod_mat_free(Cmat, m);
    pod_svd_free(svd); pod_svd_free(svd2); pod_mat_free(X, m);
    return 0;
}
