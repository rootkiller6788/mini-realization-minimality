/**
 * @file krylov_arnoldi.h
 * @brief Arnoldi iteration for general (non-symmetric) matrices
 *
 * The Arnoldi algorithm constructs an orthonormal basis V_k of the Krylov
 * subspace K_k(A, v1) and a Hessenberg matrix Hbar_k such that:
 *   A V_k = V_{k+1} Hbar_k
 *
 * where   V_k   in R^{n×k} has orthonormal columns,
 *   Hbar_k in R^{(k+1)×k} is upper Hessenberg.
 *
 * The eigenvalues of H_k = Hbar_k(1:k, 1:k) are Ritz values —
 * approximations to eigenvalues of A.
 *
 * Reference: W.E. Arnoldi, "The principle of minimized iterations
 *            in the solution of the matrix eigenvalue problem" (1951)
 *            Saad, "Iterative Methods for Sparse Linear Systems" (2003)
 *
 * Theorem (Arnoldi decomposition):
 *   After k steps without breakdown, the Arnoldi process produces
 *   A V_k = V_k H_k + f_k e_k^T
 *   where f_k = h_{k+1,k} v_{k+1} is the residual.
 *   If h_{k+1,k} = 0, then K_k is an invariant subspace and
 *   the eigenvalues of H_k are exact eigenvalues of A.
 *
 * Course mapping:
 *   ETH 227-0220 — Model order reduction
 *   MIT 18.335 — Large-scale eigenvalue problems
 *   Stanford AA218 — Numerical linear algebra
 *   Berkeley CS 267 — Parallel computing for large-scale problems
 */

#ifndef KRYLOV_ARNOLDI_H
#define KRYLOV_ARNOLDI_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: Arnoldi Algorithm — Core Implementation
 * ================================================================ */

/**
 * @brief Construct Krylov basis using Arnoldi iteration
 * @param A    Input matrix, size n×n
 * @param b    Starting vector, size n
 * @param dim  Desired subspace dimension k
 * @param K    [out] Krylov basis with V (n×k) and H ((k+1)×k)
 *
 * Algorithm:
 *   1. v1 = b / ||b||_2,  beta = ||b||_2
 *   2. for j = 1..k:
 *        w = A * v_j
 *        正交化 w 对 v_1..v_j:
 *          h_{i,j} = v_i^T w  for i=1..j
 *          w = w - sum_i h_{i,j} v_i
 *        h_{j+1,j} = ||w||_2
 *        if h_{j+1,j} < tol: breakdown (invariant subspace)
 *        v_{j+1} = w / h_{j+1,j}
 *
 * Complexity: O(k^2 n) time, O(k n) space for Projected Arnoldi
 */
int ksp_arnoldi(const ksp_matrix_t *A, const ksp_vector_t *b,
                size_t dim, ksp_krylov_basis_t *K);

/**
 * @brief Arnoldi with iterative refinement (Modified Gram-Schmidt)
 *
 * The Modified Gram-Schmidt (MGS) variant improves numerical orthogonality
 * by subtracting one component at a time and re-orthogonalizing:
 *
 *   for i = 1..j:
 *     h_{i,j} = v_i^T w
 *     w = w - h_{i,j} v_i
 *
 * This reduces orthogonalization error from O(eps * kappa^2) to O(eps * kappa).
 */
int ksp_arnoldi_mgs(const ksp_matrix_t *A, const ksp_vector_t *b,
                    size_t dim, ksp_krylov_basis_t *K);

/**
 * @brief Arnoldi with full reorthogonalization (DGKS correction)
 *
 * Daniel-Gragg-Kaufman-Stewart reorthogonalization:
 * after MGS, if ||w||_2 / ||w_before||_2 < eta, reorthogonalize again.
 */
int ksp_arnoldi_dgks(const ksp_matrix_t *A, const ksp_vector_t *b,
                     size_t dim, ksp_krylov_basis_t *K, double eta);

/**
 * @brief Extract Ritz eigenvalues from Arnoldi Hessenberg matrix
 * @param H    Hessenberg matrix H_k (k×k, upper part of Hbar)
 * @param eig_real [out] real parts of Ritz values
 * @param eig_imag [out] imag parts of Ritz values
 * @param k    dimension
 *
 * Uses QR algorithm on the Hessenberg submatrix H(1:k,1:k).
 */
int ksp_ritz_values(const ksp_hessenberg_t *H, size_t k,
                    double *eig_real, double *eig_imag);

/**
 * @brief Compute Ritz residual norms
 *   ||A x_i - theta_i x_i||_2 = ||h_{k+1,k} e_k^T y_i||
 *   where (theta_i, y_i) are eigenpairs of H_k.
 *
 * Returns > 0 for converged Ritz pairs.
 */
double ksp_ritz_residual(const ksp_hessenberg_t *H, double beta,
                         const double *eigvec_comp, size_t k);

/**
 * @brief Implicitly restarted Arnoldi (IRA) — Sorensen's method
 *
 * Given an Arnoldi factorization of order m > k_needed,
 * apply m - k_needed implicit QR shifts to compress the factorization
 * to length k_needed while preserving the Ritz values near the shifts.
 *
 * Reference: D.C. Sorensen, "Implicit Application of Polynomial Filters
 *            in a k-Step Arnoldi Method" (1992)
 */
int ksp_arnoldi_ira(const ksp_matrix_t *A, const ksp_vector_t *b,
                    size_t k_needed, size_t m_total,
                    const double *shifts, size_t nshifts,
                    ksp_krylov_basis_t *K);

/**
 * @brief Compute Arnoldi approximation f(A) b using Krylov projection
 *
 *   f(A) b ≈ ||b|| * V_k * f(H_k) * e1
 *
 * This is the core of exponential integrators and model reduction.
 * Reference: N. Higham, "Functions of Matrices" (2008), Ch. 13
 */
int ksp_arnoldi_fa(const ksp_matrix_t *A, const ksp_vector_t *b,
                   size_t dim, double (*f)(double),
                   ksp_vector_t *result);

/**
 * @brief Restarted Arnoldi for linear system A x = b (GMRES-like)
 *
 * Equivalent to the GMRES method:
 *   x_k = V_k y_k  where y_k minimizes || beta e1 - Hbar_k y ||
 *
 * Returns the approximate solution and residual norm.
 */
int ksp_gmres(const ksp_matrix_t *A, const ksp_vector_t *b,
              size_t maxiter, double tol, ksp_vector_t *x,
              size_t *iterations, double *residual);

/**
 * @brief Compute the Arnoldi relation residual
 *   ||A V_k - V_k H_k||_F
 */
double ksp_arnoldi_residual_norm(const ksp_matrix_t *A,
                                  const ksp_krylov_basis_t *K);

/**
 * @brief Initialize Arnoldi workspace
 */
void ksp_arnoldi_ws_init(ksp_arnoldi_ws_t *ws, size_t n, size_t max_k,
                          double tol);

/**
 * @brief Free Arnoldi workspace
 */
void ksp_arnoldi_ws_free(ksp_arnoldi_ws_t *ws);

/**
 * @brief Free Krylov basis (V and H matrices)
 */
void ksp_krylov_basis_free(ksp_krylov_basis_t *K);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_ARNOLDI_H */
