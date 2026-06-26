#ifndef POD_UTILITY_H
#define POD_UTILITY_H

#include "pod_core.h"
#include <stdbool.h>

/* ============================================================================
 * POD Utility Functions — Linear Algebra and Numerical Methods
 *
 * Provides the numerical backbone for POD computations:
 *   - SVD (Golub-Reinsch and one-sided Jacobi)
 *   - QR decomposition (Householder reflections)
 *   - Eigenvalue decomposition for symmetric matrices
 *   - Matrix/vector operations optimized for model reduction
 *
 * References:
 *   Golub & Van Loan (2013) — Matrix Computations, 4th ed.
 *   Demmel & Kahan (1990) — Accurate SVD
 *   Trefethen & Bau (1997) — Numerical Linear Algebra
 * ============================================================================ */

/* ============================================================================
 * L5: SVD Computation — Core Algorithms
 * ============================================================================ */

/* Compute the economy SVD of a matrix X (n × m) using the one-sided
 * Jacobi method (Demmel & Kahan, 1990).
 *
 * For n ≫ m (method of snapshots case), compute:
 *   1. QR factorization: X = Q R  (Q: n×m orthogonal, R: m×m triangular)
 *   2. SVD of R: R = U_R Σ V^T   (small m×m problem)
 *   3. Left vectors: U = Q U_R    (n×m)
 *
 * Complexity: O(n m²) for QR + O(m³) for SVD of R.
 * This is much cheaper than the full SVD O(n² m + n m²). */
SVDecomposition* pod_svd_economy(const double** X, int n, int m);

/* Compute SVD via the explicit method of snapshots:
 *   1. Correlation matrix: C = X^T X  (m × m)     O(n m²)
 *   2. Eigendecomposition: C = V Λ V^T              O(m³)
 *   3. Singular values: σ_i = √λ_i
 *   4. Left vectors: U = X V Σ^{-1}                 O(n m²)
 *
 * This is the classic Sirovich (1987) method. */
SVDecomposition* pod_svd_method_of_snapshots(const double** X, int n, int m);

/* Compute full SVD using Golub-Reinsch bidiagonalization.
 * For general n, m. Uses one-sided Jacobi for the bidiagonal SVD.
 * O(n m² + n² m) complexity. */
SVDecomposition* pod_svd_golub_reinsch(const double** X, int n, int m);

/* Compute the rank-k truncated SVD.
 * Same as economy SVD but returns only the first k singular components.
 * Saves memory when only a few modes are needed. */
SVDecomposition* pod_svd_truncated(const double** X, int n, int m, int k);

/* ============================================================================
 * L5: Eigendecomposition for Symmetric Matrices
 * ============================================================================ */

/* Compute eigenvalues and eigenvectors of a symmetric m×m matrix.
 * Uses Jacobi method (Golub & Van Loan, §8.4):
 *   - Cyclic Jacobi with threshold-based skipping
 *   - Diagonalizes A via sequence of Givens rotations
 *
 * Guarantees orthonormal eigenvectors for symmetric A.
 * Complexity: O(m³) for dense, typical convergence in ~log(m) sweeps. */
void pod_eigen_symm(const double** A, int m,
                    double* eigenvalues, double** eigenvectors);

/* Tridiagonalize a symmetric matrix via Householder reflections.
 * Reduces A to tridiagonal form T = Q^T A Q.
 * First step for the QR eigenvalue algorithm. */
void pod_tridiagonalize(const double** A, int m,
                        double** Q, double* diagonal, double* subdiagonal);

/* Compute eigenvalues of a symmetric tridiagonal matrix.
 * Uses the implicit QL/QR algorithm with Wilkinson shifts.
 * O(m²) complexity. */
void pod_eigen_tridiag(const double* diagonal, const double* subdiagonal,
                       int m, double* eigenvalues, double** eigenvectors);

/* ============================================================================
 * L5: QR Decomposition
 * ============================================================================ */

/* QR decomposition via Householder reflections.
 * A = Q R where Q is orthogonal and R is upper triangular.
 *
 * Input:  A (n × m), with n ≥ m
 * Output: Q (n × m), R (m × m)
 *
 * Complexity: O(n m²). */
void pod_qr_householder(double** A, int n, int m,
                        double** Q, double** R);

/* QR decomposition with column pivoting.
 * A P = Q R
 * Column norms are used to determine pivot order.
 * Used for rank-revealing QR and Q-DEIM. */
void pod_qr_pivoted(double** A, int n, int m,
                    double** Q, double** R, int* pivot);

/* ============================================================================
 * L3: Matrix and Vector Operations
 * ============================================================================ */

/* Matrix multiplication: C = A B
 * A (m×k), B (k×n) → C (m×n)
 * Standard triple-loop kernel. */
void pod_mat_mul(const double** A, const double** B, double** C,
                 int m, int k, int n);

/* Matrix transpose multiply: C = A^T B
 * A (k×m), B (k×n) → C (m×n)
 * Cache-friendly loop ordering for the transpose. */
void pod_mat_mul_at_b(const double** A, const double** B, double** C,
                      int k, int m, int n);

/* Matrix multiply with transpose: C = A B^T
 * A (m×k), B (n×k) → C (m×n) */
void pod_mat_mul_a_bt(const double** A, const double** B, double** C,
                      int m, int k, int n);

/* Solve linear system A x = b where A is m×m.
 * Uses LU decomposition with partial pivoting.
 * Returns 0 on success, non-zero if singular. */
int pod_linear_solve(const double** A, const double* b, double* x, int m);

/* Compute matrix inverse A^{-1} for small m (m ≤ 50).
 * Uses LU decomposition. For larger m, use pod_linear_solve instead. */
int pod_matrix_inverse(const double** A, double** A_inv, int m);

/* ============================================================================
 * L3: Vector Norms and Distances
 * ============================================================================ */

double pod_vector_l2(const double* v, int n);
double pod_vector_l1(const double* v, int n);
double pod_vector_linf(const double* v, int n);
double pod_vector_dot(const double* a, const double* b, int n);
void   pod_vector_axpy(double alpha, const double* x, double* y, int n);
void   pod_vector_scale(double alpha, double* v, int n);
void   pod_vector_copy(const double* src, double* dst, int n);
void   pod_vector_sub(const double* a, const double* b, double* c, int n);

/* ============================================================================
 * L5: Gram-Schmidt Orthogonalization
 * ============================================================================ */

/* Classical Gram-Schmidt orthogonalization.
 * Given vectors v_1, ..., v_m, compute orthonormal q_1, ..., q_m.
 * WARNING: unstable for nearly linearly dependent vectors. */
void pod_gram_schmidt_classical(double** vectors, int n, int m);

/* Modified Gram-Schmidt (MGS) — numerically stable.
 * Equivalent to QR via successive projections.
 * Recommended for POD basis verification. */
void pod_gram_schmidt_modified(double** vectors, int n, int m);

/* MGS with iterative refinement (twice is enough).
 * The "twice is enough" rule: reorthogonalization to handle
 * near-linear dependence (Giraud et al., 2005). */
void pod_gram_schmidt_mgs2(double** vectors, int n, int m);

/* ============================================================================
 * L5: Memory Management Utilities
 * ============================================================================ */

double** pod_mat_alloc(int rows, int cols);
void     pod_mat_free(double** mat, int rows);
double*  pod_vec_alloc(int n);
void     pod_vec_free(double* v);
void     pod_mat_copy(const double** src, double** dst, int rows, int cols);
void     pod_mat_set_identity(double** A, int n);
void     pod_mat_zero(double** A, int rows, int cols);
double** pod_mat_clone(const double** src, int rows, int cols);

double   pod_mat_trace(const double** A, int n);
double   pod_mat_det_2x2(double a, double b, double c, double d);
double   pod_mat_det_3x3(const double** A);
void     pod_mat_transpose(const double** A, double** At, int m, int n);

/* ============================================================================
 * L5: Random Number Generation for Sampling
 * ============================================================================ */

/* Uniform random in [0,1] */
double pod_rand_uniform(void);

/* Standard normal N(0,1) via Box-Muller */
double pod_rand_normal(void);

/* Generate vector of i.i.d. standard normal entries */
void pod_rand_normal_vector(double* v, int n);

/* ============================================================================
 * L5: Timing and Diagnostics
 * ============================================================================ */

double pod_wallclock_ms(void);
void   pod_progress_bar(int current, int total, const char* label);

#endif /* POD_UTILITY_H */
