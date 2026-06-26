/**
 * @file krylov_projection.h
 * @brief Projection-based model reduction framework
 *
 * General projection framework for linear dynamical systems:
 *   Given V, W in R^{n×r} with W^T V = I_r, the reduced system is
 *   Ar = W^T A V,  Br = W^T B,  Cr = C V.
 *
 * The approximated transfer function:
 *   H_r(s) = Cr (s I_r - Ar)^{-1} Br
 *
 * matches H(s) = C (s I_n - A)^{-1} B in a Petrov-Galerkin sense.
 *
 * Reference: Benner, Cohen, Ohlberger, Willcox,
 *            "Model Reduction and Approximation: Theory and Algorithms" (2017)
 *            Baur, Benner, Feng, "Model Order Reduction for Linear and Nonlinear
 *            Systems" (2014)
 *
 * Course mapping:
 *   ETH 227-0220 — Projection-based MOR
 *   MIT 6.242 — Advanced state-space methods
 *   Princeton MAE 546 — Optimal control with reduced models
 *   Caltech CDS 140 — Nonlinear dynamics and reduction
 */

#ifndef KRYLOV_PROJECTION_H
#define KRYLOV_PROJECTION_H

#include "krylov_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L3: Mathematical Structures — Projection
 * ================================================================ */

/**
 * @brief Orthogonal projection onto subspace spanned by V
 *   P = V V^T  (n×n projector onto range(V))
 *   P^2 = P, P^T = P  (orthogonal projector)
 */
void ksp_orthogonal_projector(const ksp_matrix_t *V, ksp_matrix_t *P);

/**
 * @brief Oblique projection: P = V (W^T V)^{-1} W^T
 *   P^2 = P, but P != P^T in general
 */
void ksp_oblique_projector(const ksp_matrix_t *V, const ksp_matrix_t *W,
                            ksp_matrix_t *P);

/**
 * @brief Galerkin projection: reduce system via orthogonal V
 *   x ≈ V x_r,  residual V^T (E V dx_r/dt - A V x_r - B u) = 0
 */
int ksp_galerkin_reduction(const ksp_realization_t *sys,
                            const ksp_matrix_t *V,
                            ksp_rom_t *rom);

/**
 * @brief Petrov-Galerkin: W^T residual = 0 with W^T V = I
 */
int ksp_petrov_galerkin_reduction(const ksp_realization_t *sys,
                                   const ksp_matrix_t *V,
                                   const ksp_matrix_t *W,
                                   ksp_rom_t *rom);

/* ================================================================
 * L4: Fundamental Theorems
 * ================================================================ */

/**
 * @brief Verify moment matching property
 *
 * Theorem: If V = K_q((sigma I - A)^{-1}, (sigma I - A)^{-1} B),
 * then H^{(j)}(sigma) = H_r^{(j)}(sigma) for j = 0, 1, ..., q-1.
 *
 * This function computes and verifies this property numerically.
 *
 * @param sys   Full-order system
 * @param rom   Reduced-order model
 * @param sigma Expansion point
 * @param q     Number of moments
 * @param error [out] max relative error in moments
 */
int ksp_verify_moment_matching(const ksp_realization_t *sys,
                                const ksp_rom_t *rom,
                                double sigma, size_t q,
                                double *error);

/**
 * @brief Projection error bound theorem
 *
 * The H2-norm of the error system is bounded by:
 *   ||H - H_r||_{H2} ≤ C * ||(I - P) A (I - P)||
 *
 * where P = V V^T is the orthogonal projector.
 *
 * Computes the error bound constant.
 */
double ksp_projection_error_bound(const ksp_realization_t *sys,
                                   const ksp_matrix_t *V,
                                   const ksp_matrix_t *W);

/**
 * @brief Sylvester equation for moment matching
 *
 * Theorem: The projection subspace V satisfies a Sylvester equation:
 *   A V - V S = B R
 *
 * for some S ∈ R^{r×r} and R ∈ R^{r×m}.
 *
 * Solves for S given A, V, B.
 */
int ksp_moment_sylvester(const ksp_matrix_t *A, const ksp_matrix_t *V,
                          const ksp_matrix_t *B, ksp_matrix_t *S,
                          ksp_matrix_t *R);

/* ================================================================
 * L5: Algorithms
 * ================================================================ */

/**
 * @brief Balanced truncation via projection (using Gramians computed
 *        approximately via Krylov subspace methods)
 *
 * Standard balanced truncation requires solving Lyapunov equations.
 * Low-rank ADI/Krylov methods solve for approximate Gramians:
 *   X ≈ Z_X Z_X^T,  Y ≈ Z_Y Z_Y^T
 *
 * Then balanced truncation uses the dominant eigenspace of X Y.
 */
int ksp_approximate_balanced_truncation(const ksp_realization_t *sys,
                                         size_t r, ksp_rom_t *rom,
                                         double tol);

/**
 * @brief Compute the Hankel singular values of the reduced system
 *   sigma_i = sqrt(lambda_i(P Q))
 * where P, Q are the Gramians of the reduced system.
 */
int ksp_hankel_singular_values(const ksp_rom_t *rom, double *hsv);

/**
 * @brief Sylvester equation solver via Krylov methods
 *
 * Solves A X + X B + C = 0 (continuous Lyapunov/Sylvester)
 * using the Smith method accelerated by Krylov (ADI).
 */
int ksp_solve_sylvester_krylov(const ksp_matrix_t *A,
                                const ksp_matrix_t *B,
                                const ksp_matrix_t *C,
                                ksp_matrix_t *X,
                                size_t krylov_dim, double tol);

/**
 * @brief Projection preservation of passivity
 *
 * For passive systems (positive real), Galerkin projection preserves
 * passivity. This function verifies the passivity condition:
 *   A + A^T ≤ 0, B = C^T  =>  Ar + Ar^T ≤ 0, Br = Cr^T
 */
int ksp_check_passivity(const ksp_realization_t *sys);
int ksp_check_passivity_rom(const ksp_rom_t *rom);

/**
 * @brief Projection preservation of stability
 *   If A is Hurwitz (Re λ(A) < 0), does projection preserve stability?
 *   In general NO for one-sided projection, YES for two-sided if
 *   W = (V^T)^{-1}.
 */
int ksp_check_hurwitz(const ksp_matrix_t *A, double tol);

/**
 * @brief Rayleigh-Ritz procedure for eigenvalue approximation
 *   Given subspace V, compute Ritz pairs (θ, V y):
 *     V^T A V y = θ V^T V y
 *   In orthonormal basis: H y = θ y where H = V^T A V.
 */
int ksp_rayleigh_ritz(const ksp_matrix_t *A, const ksp_matrix_t *V,
                       double *ritz_vals, ksp_matrix_t *ritz_vecs);

/**
 * @brief Construct a projection matrix preserving a given set of
 *        eigenvectors (modal truncation)
 */
int ksp_modal_truncation(const ksp_matrix_t *A,
                          const size_t *mode_indices, size_t nmode,
                          ksp_matrix_t *V);

/**
 * @brief Compute projectors for deflation in Krylov methods
 *   Given converged eigenvectors V_conv, compute the deflated matrix
 *     A_deflated = (I - V_conv (V_conv^T V_conv)^{-1} V_conv^T) A
 */
int ksp_deflation_projector(const ksp_matrix_t *V_conv,
                             ksp_matrix_t *P);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_PROJECTION_H */
