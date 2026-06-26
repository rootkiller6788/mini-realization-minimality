/**
 * @file krylov_moment_matching.h
 * @brief Krylov-based moment matching for model order reduction
 *
 * Given a linear dynamical system:
 *   E dx/dt = A x(t) + B u(t)
 *        y(t) = C x(t)
 *
 * with transfer function H(s) = C (sE - A)^{-1} B.
 *
 * Moment matching: find a reduced system (Ar, Br, Cr) such that
 * the first k moments of H(s) and H_r(s) match at expansion points.
 *
 * The k-th moment at sigma is defined as:
 *   m_k(sigma) = C (sigma E - A)^{-(k+1)} B
 *
 * Key theorem: The projection subspace
 *   V = K_{k}((sigma E - A)^{-1}E, (sigma E - A)^{-1}B)
 * matches the first k moments of H(s) at s = sigma.
 *
 * Reference: E.J. Grimme, "Krylov Projection Methods for Model Reduction"
 *            (PhD thesis, U. Illinois, 1997)
 *            A.C. Antoulas, "Approximation of Large-Scale Dynamical Systems" (2005)
 *            R.W. Freund, "Krylov-subspace methods for reduced-order modeling
 *            in circuit simulation" (2000)
 *
 * Course mapping:
 *   ETH 227-0220 — Model Reduction — core topic
 *   MIT 6.242 — Advanced linear systems
 *   Stanford CME 345 — Model reduction
 *   Berkeley EE 222 — Nonlinear systems
 *   CMU 18-776 — Model order reduction
 */

#ifndef KRYLOV_MOMENT_MATCHING_H
#define KRYLOV_MOMENT_MATCHING_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L4: Fundamental Theorems — Moment Matching
 * ================================================================ */

/**
 * @brief Compute moments of transfer function H(s) at expansion point sigma
 *
 *   m_k = C (sigma I - A)^{-(k+1)} B,   k = 0, 1, ..., order-1
 *
 * Algorithm: solve successive linear systems
 *   P0 = (sigma I - A)^{-1} B
 *   P_{j+1} = (sigma I - A)^{-1} P_j
 *   m_j = C P_j
 *
 * @param sys   Linear system (A, B, C)
 * @param spec  Moment specification (sigma, order)
 * @return 0 on success
 *
 * Complexity: O(order * n^3) dense, O(order * n^2) for sparse-direct
 */
int ksp_compute_moments(const ksp_realization_t *sys,
                         const ksp_moment_spec_t *spec);

/**
 * @brief Build Krylov projection subspace for moment matching
 *
 * Input Krylov subspace:
 *   V = K_q(A_sigma^{-1} E, A_sigma^{-1} B)
 *   where A_sigma = sigma E - A
 *
 * The columns of V span the subspace that matches the first q moments.
 *
 * @param sys     Full-order system (A, B, C)
 * @param sigma   Expansion point
 * @param q       Number of moments to match
 * @param V       [out] Projection matrix, n×q
 * @return 0 on success
 */
int ksp_build_moment_subspace(const ksp_realization_t *sys,
                               double sigma, size_t q,
                               ksp_matrix_t *V);

/**
 * @brief Two-sided moment matching (Petrov-Galerkin)
 *
 * Uses both input and output Krylov subspaces:
 *   V = K_q(A_sigma^{-1} E, A_sigma^{-1} B)
 *   W = K_q(A_sigma^{-T} E^T, A_sigma^{-T} C^T)
 *
 * Matches 2q moments (q input + q output).
 *
 * Reference: C. de Villemagne & R.E. Skelton (1987)
 */
int ksp_two_sided_moment_matching(const ksp_realization_t *sys,
                                   double sigma, size_t q,
                                   ksp_matrix_t *V, ksp_matrix_t *W);

/**
 * @brief SISO rational Krylov: match moments at multiple points
 *
 * For expansion points sigma_1, sigma_2, ..., sigma_k with
 * multiplicities m_1, m_2, ..., m_k, construct V such that
 * the first m_j moments at each sigma_j are matched.
 *
 * Total moments matched = sum_j m_j.
 */
int ksp_rational_krylov_moments(const ksp_realization_t *sys,
                                 const double *sigma,
                                 const size_t *multiplicities,
                                 size_t npoints,
                                 ksp_matrix_t *V);

/* ================================================================
 * L5: Model Order Reduction Algorithms
 * ================================================================ */

/**
 * @brief One-sided Krylov reduction (Galerkin projection)
 *
 * Given V (n×r), compute reduced model:
 *   Ar = V^T A V
 *   Br = V^T B
 *   Cr = C V
 *
 * The reduced transfer function matches r moments.
 *
 * Reference: Grimme (1997), Antoulas (2005)
 */
int ksp_one_sided_reduction(const ksp_realization_t *sys,
                             const ksp_matrix_t *V,
                             ksp_rom_t *rom);

/**
 * @brief Two-sided reduction (Petrov-Galerkin)
 *
 *   Ar = W^T A V,  Br = W^T B,  Cr = C V
 *   where W^T V = I (bi-orthonormal bases)
 *
 * Matches 2r moments.
 */
int ksp_two_sided_reduction(const ksp_realization_t *sys,
                             const ksp_matrix_t *V,
                             const ksp_matrix_t *W,
                             ksp_rom_t *rom);

/**
 * @brief SPRIM — Structure-Preserving Reduced-order Interconnect Macromodeling
 *
 * Preserves block structure of the original system during reduction.
 * Reference: Freund (2004)
 */
int ksp_sprim_reduction(const ksp_realization_t *sys,
                         const ksp_matrix_t *V,
                         size_t nblock,
                         ksp_rom_t *rom);

/**
 * @brief Evaluate reduced model quality via H2/Hinf error
 *
 * Computes the transfer function of the original and reduced systems
 * at a given set of frequencies.
 *
 * @param sys     Full-order system
 * @param rom     Reduced-order model
 * @param freqs   Frequency points (imaginary parts)
 * @param nfreqs  Number of frequency points
 * @param err     [out] |H(jω) - H_r(jω)| at each frequency
 */
int ksp_model_error_freq(const ksp_realization_t *sys,
                          const ksp_rom_t *rom,
                          const double *freqs, size_t nfreqs,
                          double *err);

/**
 * @brief Adaptive expansion point selection (IRKA-like)
 *
 * Iterative Rational Krylov Algorithm (IRKA):
 *   1. Choose initial sigma
 *   2. Build V and W
 *   3. Compute reduced model
 *   4. Update sigma = -eigvals(Ar) (mirror images)
 *   5. Repeat until convergence
 *
 * Reference: Gugercin, Antoulas, Beattie (2008)
 *            "H2 Model Reduction for Large-Scale Linear Dynamical Systems"
 */
int ksp_irka(const ksp_realization_t *sys, size_t r,
             ksp_rom_t *rom, double *sigma, size_t maxiter,
             double tol, size_t *iterations);

/**
 * @brief Generate test realization for model reduction examples
 *
 * Creates a simple second-order system:
 *   dx/dt = Ax + Bu,  y = Cx
 * with known eigenvalues.
 */
ksp_realization_t ksp_test_realization(size_t n, size_t m_in, size_t p_out);

/**
 * @brief Free reduced-order model
 */
void ksp_rom_free(ksp_rom_t *rom);

/**
 * @brief Free realization
 */
void ksp_realization_free(ksp_realization_t *sys);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_MOMENT_MATCHING_H */
