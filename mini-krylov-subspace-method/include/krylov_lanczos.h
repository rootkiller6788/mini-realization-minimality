/**
 * @file krylov_lanczos.h
 * @brief Lanczos iteration for symmetric/Hermitian matrices
 *
 * For symmetric A = A^T, the Arnoldi process simplifies dramatically:
 * the Hessenberg matrix H_k becomes symmetric tridiagonal T_k.
 *
 * Three-term recurrence:
 *   beta_{j+1} v_{j+1} = A v_j - alpha_j v_j - beta_j v_{j-1}
 *
 * where alpha_j = v_j^T A v_j (diagonal),
 *       beta_j  = ||A v_{j-1} - alpha_{j-1} v_{j-1} - beta_{j-1} v_{j-2}||_2
 *
 * Reference: C. Lanczos, "An iteration method for the solution of the
 *            eigenvalue problem of linear differential and integral
 *            operators" (1950)
 *            Golub & Van Loan, "Matrix Computations" (2013)
 *            Parlett, "The Symmetric Eigenvalue Problem" (1998)
 *
 * Theorem (Lanczos — Kaniel-Paige-Saad convergence):
 *   For symmetric A, the Ritz values {theta_j} from T_k converge to
 *   extreme eigenvalues of A. The convergence rate depends on the
 *   gap ratio of eigenvalues.
 *
 * Course mapping:
 *   MIT 18.335 — Symmetric eigenvalue computation
 *   Stanford CME 324 — Iterative eigenvalue methods
 *   Berkeley Math 128B — Lanczos and CG
 *   CMU 18-660 — Numerical linear algebra
 *   ETH 227-0220 — Structure-preserving model reduction
 */

#ifndef KRYLOV_LANCZOS_H
#define KRYLOV_LANCZOS_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: Lanczos Algorithm
 * ================================================================ */

/**
 * @brief Lanczos iteration for symmetric A
 * @param A    Symmetric matrix, n×n (only upper triangle used)
 * @param b    Starting vector, size n
 * @param k    Desired Krylov dimension
 * @param alpha [out] diagonal entries, size k
 * @param beta  [out] off-diagonal entries, size k+1 (beta[0] = ||b||_2)
 * @param V     [out] orthonormal Lanczos vectors, n×k
 *
 * The tridiagonal matrix T_k has alpha on diagonal, beta on off-diagonals:
 *   T_k = [alpha[0]  beta[1]      0      ...              ]
 *          [beta[1]   alpha[1]  beta[2]    0     ...      ]
 *          [  0       beta[2]   alpha[2]  beta[3]  ...    ]
 *          ...
 *
 * Complexity: O(k n^2) dense, O(k nnz(A)) sparse
 */
int ksp_lanczos(const ksp_matrix_t *A, const ksp_vector_t *b,
                size_t k, double *alpha, double *beta,
                ksp_matrix_t *V);

/**
 * @brief Non-symmetric Lanczos (bi-Lanczos) for general A
 *
 * Constructs two Krylov bases:
 *   K_k(A, v1) = span{v1, A v1, ..., A^{k-1} v1}
 *   K_k(A^T, w1) = span{w1, A^T w1, ..., (A^T)^{k-1} w1}
 *
 * with bi-orthogonality: w_i^T v_j = 0 for i != j
 * resulting in a tridiagonal T_k = W_k^T A V_k.
 *
 * Reference: Cullum & Willoughby, "Lanczos Algorithms for Large
 *            Symmetric Eigenvalue Computations" (1985)
 */
int ksp_lanczos_nonsymmetric(const ksp_matrix_t *A,
                              const ksp_vector_t *b,
                              const ksp_vector_t *b_left,
                              size_t k, double *alpha, double *beta,
                              double *gamma,
                              ksp_matrix_t *V, ksp_matrix_t *W);

/**
 * @brief Look-ahead Lanczos to handle breakdown
 *
 * When w_i^T v_i ≈ 0 (serious breakdown), use a look-ahead step
 * with a 2×2 block pivot to continue the iteration.
 *
 * Reference: Freund, Gutknecht, Nachtigal (1993)
 */
int ksp_lanczos_lookahead(const ksp_matrix_t *A,
                           const ksp_vector_t *b,
                           const ksp_vector_t *b_left,
                           size_t k, double *alpha, double *beta,
                           ksp_matrix_t *V, ksp_matrix_t *W,
                           size_t *block_sizes, size_t *nblocks);

/**
 * @brief Solve eigenvalue problem using Lanczos tridiagonal
 * @param alpha  diagonal entries, size k
 * @param beta   off-diagonal entries, size k+1
 * @param k      dimension
 * @param evals  [out] eigenvalues (sorted ascending)
 * @param evecs  [out] eigenvectors, k×k (each column is an eigenvector)
 *
 * Uses symmetric tridiagonal QR (dqds) or bisection + inverse iteration.
 * Complexity: O(k^2)
 */
int ksp_tridiag_eigen(const double *alpha, const double *beta,
                      size_t k, double *evals, ksp_matrix_t *evecs);

/**
 * @brief Conjugate Gradient (CG) method for A x = b
 *
 * CG is mathematically equivalent to the Lanczos method applied
 * to solving A x = b with symmetric positive definite A.
 *
 * Algorithm:
 *   r0 = b - A x0, p0 = r0
 *   for j = 0,1,...:
 *     alpha_j = (r_j^T r_j) / (p_j^T A p_j)
 *     x_{j+1} = x_j + alpha_j p_j
 *     r_{j+1} = r_j - alpha_j A p_j
 *     beta_j = (r_{j+1}^T r_{j+1}) / (r_j^T r_j)
 *     p_{j+1} = r_{j+1} + beta_j p_j
 *
 * Reference: Hestenes & Stiefel (1952)
 */
int ksp_conjugate_gradient(const ksp_matrix_t *A, const ksp_vector_t *b,
                            ksp_vector_t *x, size_t maxiter, double tol,
                            size_t *iterations);

/**
 * @brief MINRES — Minimum Residual Method for symmetric (maybe indefinite) A
 *
 * MINRES is the minimum residual variant of the Lanczos iteration.
 * Minimizes ||b - A x_k||_2 at each step.
 */
int ksp_minres(const ksp_matrix_t *A, const ksp_vector_t *b,
               ksp_vector_t *x, size_t maxiter, double tol,
               size_t *iterations);

/**
 * @brief Reorthogonalization for Lanczos (semi-orthogonal)
 *
 * Due to finite-precision arithmetic, Lanczos vectors lose orthogonality
 * when Ritz values converge. Semi-orthogonalization maintains
 * v_i^T v_j ≤ sqrt(eps) for |i-j| small.
 *
 * Reference: Simon (1984), Parlett & Scott (1979)
 */
int ksp_lanczos_semiortho(const ksp_matrix_t *A, const ksp_vector_t *b,
                           size_t k, double *alpha, double *beta,
                           ksp_matrix_t *V,
                           double *omega, size_t window);

/**
 * @brief Initialize and free Lanczos workspace
 */
void ksp_lanczos_ws_init(ksp_lanczos_ws_t *ws, size_t n, size_t max_k,
                          double tol);
void ksp_lanczos_ws_free(ksp_lanczos_ws_t *ws);

/**
 * @brief Track eigenvalue convergence in Lanczos
 *   For each Ritz value theta_j, estimate the error bound
 *   |lambda - theta_j| <= |beta_k * y_j(k)| where y_j is the
 *   eigenvector of T_k for theta_j.
 */
void ksp_lanczos_error_bound(const double *alpha, const double *beta,
                             size_t k, const double *evecs,
                             double *error_bounds);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_LANCZOS_H */
