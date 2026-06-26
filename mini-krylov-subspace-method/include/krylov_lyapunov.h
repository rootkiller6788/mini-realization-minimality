/**
 * @file krylov_lyapunov.h
 * @brief Krylov subspace methods for Lyapunov and Sylvester equations
 *
 * Solving large-scale Lyapunov equations:
 *   A X + X A^T + B B^T = 0   (continuous-time)
 *   A X A^T - X + B B^T = 0   (discrete-time)
 *
 * Krylov subspace methods exploit the fact that the solution X has
 * rapidly decaying singular values, so a low-rank approximation
 *   X ≈ V Y V^T
 * suffices where V spans a Krylov subspace.
 *
 * Key methods:
 *   - Low-rank ADI (Alternating Direction Implicit) with Krylov acceleration
 *   - Extended Krylov for Lyapunov
 *   - Rational Krylov for Lyapunov
 *
 * Reference: Benner, Li, Truhar, "On the ADI method for Sylvester
 *            equations" (2009)
 *            Simoncini, "A new iterative method for solving large-scale
 *            Lyapunov matrix equations" (2007)
 *            Saak, Benner, Kohler, "A Newton-Krylov method for the
 *            algebraic Riccati equation" (2010)
 *
 * Course mapping:
 *   ETH 227-0220 — Large-scale matrix equations
 *   MIT 6.242 — Lyapunov theory and computation
 *   Princeton MAE 546 — Optimal estimation and control
 */

#ifndef KRYLOV_LYAPUNOV_H
#define KRYLOV_LYAPUNOV_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: Lyapunov Equation Solvers
 * ================================================================ */

/**
 * @brief Low-rank ADI for continuous Lyapunov equation
 *
 *   A X + X A^T + B B^T = 0
 *
 * ADI iteration with p shifts:
 *   X_0 = 0
 *   (A + p_i I) X_{i+1/2} = -B B^T - X_i (A^T - p_i I)
 *   (A + p_i I) X_{i+1} = -B B^T - X_{i+1/2}^T (A^T - p_i I)
 *
 * Low-rank version: X ≈ Z Z^T with Z having few columns.
 *
 * @param A    System matrix, n×n (Hurwitz stable)
 * @param B    Input matrix, n×m
 * @param shifts ADI shifts, length nshifts
 * @param max_rank Maximum rank of approximation
 * @param Z    [out] Low-rank factor, n×rank
 * @param rank [out] Actual rank
 */
int ksp_lowrank_adi_lyap(const ksp_matrix_t *A, const ksp_matrix_t *B,
                          const double *shifts, size_t nshifts,
                          size_t max_rank, ksp_matrix_t *Z,
                          size_t *rank, double tol);

/**
 * @brief Extended Krylov for Lyapunov (EKSM)
 *
 * Uses the extended Krylov subspace:
 *   K_m(A, B) ∪ K_m(A^{-1}, A^{-1} B)
 *
 * to compute a low-rank approximation of X.
 *
 * Reference: Simoncini (2007)
 */
int ksp_lyapunov_extended_krylov(const ksp_matrix_t *A,
                                  const ksp_matrix_t *B,
                                  size_t k, double tol,
                                  ksp_matrix_t *Z, size_t *rank);

/**
 * @brief Krylov + Galerkin for Lyapunov
 *
 * Solve: V^T (A V Y V^T + V Y V^T A^T + B B^T) V = 0
 * for small Y, then X ≈ V Y V^T.
 */
int ksp_lyapunov_krylov_galerkin(const ksp_matrix_t *A,
                                  const ksp_matrix_t *B,
                                  size_t k, ksp_matrix_t *X);

/**
 * @brief Optimal shift selection for ADI (Penzl heuristic)
 *
 * Given spectrum bounds for A (or approximate eigenvalues via Arnoldi),
 * compute optimal ADI shifts minimizing the convergence factor.
 *
 * Reference: Penzl (2000), Wachspress (1988)
 */
int ksp_adi_optimal_shifts(const double *ritz_real,
                            const double *ritz_imag,
                            size_t nritz, size_t nshifts,
                            double *shifts);

/**
 * @brief Discrete-time Lyapunov: A X A^T - X + B B^T = 0
 *
 * Krylov subspace approach using the fact that
 *   X = sum_{j=0}^{inf} A^j B B^T (A^T)^j
 */
int ksp_dt_lyapunov_krylov(const ksp_matrix_t *A, const ksp_matrix_t *B,
                            size_t k, ksp_matrix_t *X);

/**
 * @brief Verify Lyapunov residual
 *   ||A X + X A^T + B B^T||_F / ||B B^T||_F
 */
double ksp_lyapunov_residual(const ksp_matrix_t *A, const ksp_matrix_t *X,
                              const ksp_matrix_t *B);

/**
 * @brief Sylvester: A X + X B + C = 0 via Krylov
 *
 * Block Krylov approach: build V = K_k(A, C) and W = K_k(B^T, I),
 * then solve a small Sylvester using the projected matrices.
 */
int ksp_solve_sylvester_block_krylov(const ksp_matrix_t *A,
                                      const ksp_matrix_t *B,
                                      const ksp_matrix_t *C,
                                      size_t k, ksp_matrix_t *X,
                                      double tol);

/**
 * @brief Compute the controllability Gramian using Krylov
 *   W_c = integral_0^inf exp(A t) B B^T exp(A^T t) dt
 *
 * Krylov subspace: span{B, A B, ..., A^{k-1} B}
 */
int ksp_gramian_krylov(const ksp_matrix_t *A, const ksp_matrix_t *B,
                        size_t k, ksp_matrix_t *Wc);

/**
 * @brief Compute the observability Gramian using Krylov
 *   W_o = integral_0^inf exp(A^T t) C^T C exp(A t) dt
 */
int ksp_gramian_obs_krylov(const ksp_matrix_t *A, const ksp_matrix_t *C,
                            size_t k, ksp_matrix_t *Wo);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_LYAPUNOV_H */
