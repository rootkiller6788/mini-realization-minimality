#include "../include/krylov_core.h"
#include "../include/krylov_arnoldi.h"
#include "../include/krylov_lanczos.h"
#include "../include/krylov_rational.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Example 3: Large Linear System Solve via Krylov Methods
 *
 * Compare GMRES, Conjugate Gradient, and Rational Krylov
 * for solving large sparse linear systems.
 */

int main(void)
{
    printf("Example 3: Solving Large Linear Systems\n");
    printf("=======================================\n\n");

    size_t n = 50;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);

    /* SPD matrix: tridiagonal [1, 2, 1] scaled */
    for (size_t j = 0; j < n; j++) {
        A.data[j + j * n] = 2.0;
        if (j > 0) {
            A.data[j + (j - 1) * n] = -1.0;
            A.data[(j - 1) + j * n] = -1.0;
        }
    }

    /* Right-hand side: b = A * ones (known solution) */
    ksp_vector_t x_exact = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) x_exact.data[i] = 1.0;
    ksp_vector_t b = ksp_vector_alloc(n);
    ksp_matvec(&A, &x_exact, &b);

    printf("System: %zux%zu, SPD tridiagonal\n", n, n);
    printf("Known solution: x = [1, 1, ..., 1]\n\n");

    /* Method 1: Conjugate Gradient */
    ksp_vector_t x_cg = ksp_vector_alloc(n);
    size_t iter_cg;
    int ret_cg = ksp_conjugate_gradient(&A, &b, &x_cg, n, 1e-10, &iter_cg);
    printf("1. Conjugate Gradient:\n");
    printf("   Iterations: %zu (theoretical max: %zu)\n", iter_cg, n);
    double err_cg = 0.0;
    for (size_t i = 0; i < n; i++)
        err_cg += (x_cg.data[i] - 1.0) * (x_cg.data[i] - 1.0);
    printf("   Solution error (2-norm): %e\n", sqrt(err_cg));
    printf("   Status: %s\n\n", (ret_cg == 0) ? "Converged" : "Not converged");

    /* Method 2: GMRES */
    ksp_vector_t x_gm = ksp_vector_alloc(n);
    size_t iter_gm;
    double res_gm;
    int ret_gm = ksp_gmres(&A, &b, 30, 1e-10, &x_gm, &iter_gm, &res_gm);
    printf("2. GMRES:\n");
    printf("   Iterations: %zu\n", iter_gm);
    printf("   Final residual: %e\n", res_gm);
    double err_gm = 0.0;
    for (size_t i = 0; i < n; i++)
        err_gm += (x_gm.data[i] - 1.0) * (x_gm.data[i] - 1.0);
    printf("   Solution error (2-norm): %e\n", sqrt(err_gm));
    printf("   Status: %s\n\n", (ret_gm == 0) ? "Converged" : "Not converged");

    /* Method 3: MINRES */
    ksp_vector_t x_mr = ksp_vector_alloc(n);
    size_t iter_mr;
    int ret_mr = ksp_minres(&A, &b, &x_mr, n, 1e-10, &iter_mr);
    printf("3. MINRES:\n");
    printf("   Iterations: %zu\n", iter_mr);
    double err_mr = 0.0;
    for (size_t i = 0; i < n; i++)
        err_mr += (x_mr.data[i] - 1.0) * (x_mr.data[i] - 1.0);
    printf("   Solution error (2-norm): %e\n", sqrt(err_mr));
    printf("   Status: %s\n\n", (ret_mr == 0) ? "Converged" : "Not converged");

    /* Method 4: Shift-and-invert (solve using eigenvalue approach) */
    ksp_vector_t b2 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b2.data[i] = b.data[i];
    double evals_si[10];
    ksp_matrix_t V_si;
    int ret_si = ksp_shift_invert_arnoldi(&A, &b2, 0.0, 10, evals_si, &V_si);
    printf("4. Shift-and-invert Arnoldi (eigenvalues near 0):\n");
    printf("   Result: %d\n", ret_si);
    printf("   Closest eigenvalues to 0:\n");
    for (size_t i = 0; i < 3 && i < 10; i++)
        printf("     lambda[%zu] = %e\n", i, evals_si[i]);
    printf("   (For SPD matrix, smallest eigenvalue indicates conditioning)\n");

    ksp_vector_free(&x_exact); ksp_vector_free(&b);
    ksp_vector_free(&x_cg); ksp_vector_free(&x_gm); ksp_vector_free(&x_mr);
    ksp_vector_free(&b2);
    ksp_matrix_free(&A); ksp_matrix_free(&V_si);
    return 0;
}
