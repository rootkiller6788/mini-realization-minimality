/**
 * @file krylov_rational.h
 * @brief Rational Krylov subspace methods
 *
 * Rational Krylov extends standard Krylov by allowing shifts:
 *   K_k((A - sigma_1 I)^{-1}, (A - sigma_2 I)^{-1}, ..., b)
 *
 * Key advantage: multiple expansion points for moment matching,
 * enabling better approximation over wider frequency ranges.
 *
 * Reference: A. Ruhe, "Rational Krylov: A practical algorithm for
 *            large sparse nonsymmetric matrix pencils" (1998)
 *            Berljafa, Guttel, "The RKFIT algorithm for nonlinear
 *            rational approximation" (2017)
 *            Druskin, Simoncini, "Adaptive rational Krylov subspaces
 *            for large-scale dynamical systems" (2011)
 *
 * Course mapping:
 *   ETH 227-0220 — Advanced model reduction
 *   MIT 18.335 — Rational Krylov eigenvalue methods
 *   Stanford CME 345 — Model reduction
 */

#ifndef KRYLOV_RATIONAL_H
#define KRYLOV_RATIONAL_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: Rational Krylov Algorithms
 * ================================================================ */

/**
 * @brief Rational Krylov decomposition
 *
 * Given shifts sigma_0, sigma_1, ..., sigma_{k-1} and starting vector b,
 * build an orthonormal basis V_{k+1} such that:
 *   A V_k K_k^T + A V_{k+1} H_{k+1,k} = V_{k+1} (diag(sigma))
 *
 * where K_k is an upper triangular matrix (rational Arnoldi decomposition).
 *
 * In practice, this is the Rational Arnoldi Algorithm:
 *   v1 = b / ||b||_2
 *   for j = 1..k:
 *     solve (A - sigma_j I) w = A v_j   (or w = (A - sigma_j I)^{-1} v_j)
 *     orthogonalize w against v_1..v_j
 *     v_{j+1} = w / ||w||_2
 *
 * @param A      Matrix, n×n
 * @param b      Starting vector
 * @param sigma  Array of shifts, length k
 * @param k      Number of shifts / Krylov dimension
 * @param K      [out] Rational Krylov basis
 */
int ksp_rational_arnoldi(const ksp_matrix_t *A, const ksp_vector_t *b,
                          const double *sigma, size_t k,
                          ksp_krylov_basis_t *K);

/**
 * @brief Rational Lanczos for symmetric A
 *
 * For symmetric A, the rational Arnoldi simplifies to a three-term
 * recurrence (rational Lanczos):
 *   solve (I - A/sigma_j) w = v_j
 *   v_{j+1} normalization
 *
 * @param alpha [out] diagonal entries
 * @param beta  [out] off-diagonal entries
 */
int ksp_rational_lanczos(const ksp_matrix_t *A, const ksp_vector_t *b,
                          const double *sigma, size_t k,
                          double *alpha, double *beta, ksp_matrix_t *V);

/**
 * @brief RKFIT — Rational Krylov Fitting for nonlinear eigenvalue problems
 *
 * Given samples (lambda_i, f_i) of a nonlinear function, find a
 * rational approximation r(z) = numerator(z) / denominator(z)
 * that best fits the data using rational Krylov.
 *
 * Reference: Berljafa & Guttel, "Generalized rational Krylov
 *            decompositions with an application to rational
 *            approximation" (2015)
 */
int ksp_rkfit(const double *lambda, const double *f,
              size_t nsamples, size_t deg_numer, size_t deg_denom,
              double *poles, double *coeffs);

/**
 * @brief Rational Krylov for the matrix exponential
 *
 * Approximates exp(A) b or exp(-A) b using rational approximations
 * (e.g., Caratheodory-Fejer, uniform rational approximation).
 *
 * Reference: Trefethen, Weideman, Schmelzer, "Talbot quadratures
 *            and rational approximations" (2006)
 */
int ksp_rational_exponential(const ksp_matrix_t *A, const ksp_vector_t *b,
                              double t, size_t n_poles,
                              ksp_vector_t *result);

/**
 * @brief Extended Krylov subspace (rational Krylov at 0 and ∞)
 *
 *   EK_k(A, b) = span{ A^{-k+1} b, ..., A^{-1} b, b, A b, ..., A^{k-1} b }
 *
 * This combines the standard Krylov (∞) and inverted Krylov (0) subspaces.
 * Useful for problems with both high and low frequency information.
 *
 * Reference: Druskin & Knizhnerman (1998)
 */
int ksp_extended_krylov(const ksp_matrix_t *A, const ksp_vector_t *b,
                         size_t k, ksp_matrix_t *V);

/**
 * @brief Shift-and-invert Arnoldi
 *
 * Standard technique to compute eigenvalues near a target sigma:
 *   K_k((A - sigma I)^{-1}, b)
 *
 * Eigenvalues of A near sigma correspond to largest eigenvalues
 * of (A - sigma I)^{-1}.
 */
int ksp_shift_invert_arnoldi(const ksp_matrix_t *A, const ksp_vector_t *b,
                              double sigma, size_t k,
                              double *evals, ksp_matrix_t *V);

/**
 * @brief Dual rational Krylov for two-sided model reduction
 *
 * Builds both input and output Krylov bases with rational shifts
 * for improved moment matching.
 */
int ksp_dual_rational_krylov(const ksp_realization_t *sys,
                              const double *sigma_v, size_t kv,
                              const double *sigma_w, size_t kw,
                              ksp_matrix_t *V, ksp_matrix_t *W);

/**
 * @brief Adaptive shift selection using the Zolotarev problem
 *
 * Selects optimal shifts for the rational Krylov approximation
 * of the matrix exponential over an interval.
 *
 * Based on Zolotarev's third problem for rational approximation
 * of the exponential.
 */
int ksp_zolotarev_shifts(double a, double b, size_t k,
                          double *shifts_real, double *shifts_imag);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_RATIONAL_H */
