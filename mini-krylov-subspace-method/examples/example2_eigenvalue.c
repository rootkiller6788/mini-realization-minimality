#include "../include/krylov_core.h"
#include "../include/krylov_arnoldi.h"
#include "../include/krylov_lanczos.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Example 2: Large-Scale Eigenvalue Computation via Arnoldi/Lanczos
 *
 * Demonstrates computing dominant eigenvalues of a matrix
 * using the Krylov subspace methods.
 */

int main(void)
{
    printf("Example 2: Krylov Subspace Eigenvalue Computation\n");
    printf("=================================================\n\n");

    size_t n = 100;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);

    /* Create a sparse-like tridiagonal matrix */
    for (size_t j = 0; j < n; j++) {
        A.data[j + j * n] = 2.0;
        if (j > 0) {
            A.data[j + (j - 1) * n] = -1.0;
            A.data[(j - 1) + j * n] = -1.0;
        }
    }

    /* Starting vector */
    ksp_vector_t b = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++)
        b.data[i] = 1.0 / sqrt((double)n);

    /* Find 8 eigenvalues using Lanczos (symmetric A) */
    size_t k = 20;
    double *alpha = (double *)calloc(k, sizeof(double));
    double *beta  = (double *)calloc(k + 1, sizeof(double));
    ksp_matrix_t V;
    int ret = ksp_lanczos(&A, &b, k, alpha, beta, &V);
    printf("Lanczos: %d steps, result code = %d\n", (int)k, ret);

    /* Compute eigenvalues of tridiagonal T_k */
    double *evals = (double *)calloc(k, sizeof(double));
    ksp_matrix_t evecs;
    ksp_tridiag_eigen(alpha, beta, k, evals, &evecs);

    printf("\nComputed Ritz values (Lanczos, k=%zu):\n", k);
    printf("The exact eigenvalues of the tridiagonal [-1,2,-1] matrix are:\n");
    printf("  lambda_j = 2 - 2*cos(pi*j/(n+1))\n\n");

    for (size_t i = 0; i < 8; i++) {
        /* Exact eigenvalue for comparison */
        double exact_j = (double)(n - i);
        double exact = 2.0 - 2.0 * cos(3.141592653589793 * exact_j / (double)(n + 1));
        printf("  lambda[%2zu] computed = %12.8f, exact = %12.8f, error = %e\n",
               i, evals[k - 1 - i], exact, fabs(evals[k - 1 - i] - exact));
    }

    /* Error bounds for Ritz values */
    double *err_bounds = (double *)calloc(k, sizeof(double));
    double *evec_data = (double *)calloc(k * k, sizeof(double));
    for (size_t j = 0; j < k; j++)
        for (size_t i = 0; i < k; i++)
            evec_data[i + j * k] = evecs.data[i + j * k];
    ksp_lanczos_error_bound(alpha, beta, k, evec_data, err_bounds);
    printf("\nRitz error bounds (last 4 Ritz values):\n");
    for (size_t i = k - 4; i < k; i++)
        printf("  error_bound[%zu] = %e\n", i, err_bounds[i]);

    /* Also try Arnoldi for comparison */
    printf("\nComparing with Arnoldi:\n");
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&A, &b, k, &K);
    double *ritz_a = (double *)calloc(K.k, sizeof(double));
    double *ritz_ai = (double *)calloc(K.k, sizeof(double));
    ksp_ritz_values(&K.H, K.k, ritz_a, ritz_ai);
    for (size_t i = 0; i < 5; i++)
        printf("  Arnoldi Ritz[%zu] = %12.8f + %12.8f i\n",
               i, ritz_a[i], ritz_ai[i]);

    free(alpha); free(beta); free(evals);
    free(err_bounds); free(evec_data);
    free(ritz_a); free(ritz_ai);
    ksp_matrix_free(&A); ksp_vector_free(&b);
    ksp_matrix_free(&V); ksp_matrix_free(&evecs);
    ksp_krylov_basis_free(&K);
    return 0;
}
