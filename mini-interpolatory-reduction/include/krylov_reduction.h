/*
 * krylov_reduction.h — Krylov Subspace Methods for Model Order Reduction
 *
 * L1 Definitions:
 *   - Krylov subspace of order k for matrix A and vector b:
 *       Kₖ(A, b) = span{ b, Ab, A²b, ..., Aᵏ⁻¹b }
 *
 *   - Rational Krylov subspace with shift σ:
 *       Kₖ((σI−A)⁻¹, (σI−A)⁻¹b)
 *     which is equivalent to:
 *       span{ (σI−A)⁻¹b, (σI−A)⁻²b, ..., (σI−A)⁻ᵏb }
 *
 *   - Block Krylov subspace for MIMO (B ∈ ℝⁿˣᵐ, m > 1):
 *       Kₖ(A, B) = colspan[ B, AB, A²B, ..., Aᵏ⁻¹B ]
 *
 * L2 Core Concepts:
 *   - Arnoldi iteration: orthogonal projection onto Krylov subspace
 *   - Lanczos iteration: non-symmetric Lanczos for two-sided projection
 *   - Rational Arnoldi: shifted system solves at each step
 *   - Block Arnoldi: handles multi-input systems with deflation
 *   - Reorthogonalization: improves numerical stability (DGKS correction)
 *
 * L3 Mathematical Structures:
 *   - Upper Hessenberg matrix from Arnoldi: Avₖ = Σᵢ₌₁ᵏ⁺¹ h_{i,k} vᵢ
 *   - Tridiagonal matrix from Lanczos: AVₖ = VₖTₖ + βₖvₖ₊₁eₖᵀ
 *   - Rational Arnoldi decomposition: AVₖ₊₁Kₖ = Vₖ₊₁Hₖ  (shifted form)
 *
 * L4 Fundamental Theorems:
 *   - Arnoldi/Grimme Theorem: The Galerkin projection onto Kₖ(A⁻¹, A⁻¹B)
 *     matches the first 2k moments of the transfer function at infinity
 *     (i.e., Padé approximation).
 *
 *   - Rational Krylov Equivalence: Moment matching at σᵢ is equivalent
 *     to projecting onto the union of rational Krylov subspaces at σᵢ.
 *     K = ∪ᵢ Kₘᵢ((σᵢI−A)⁻¹, (σᵢI−A)⁻¹B)
 *
 * Reference: Saad — "Iterative Methods for Sparse Linear Systems" (2003)
 *            Antoulas — "Approximation of Large-Scale Dynamical Systems" (2005)
 * Courses: MIT 6.241, Stanford CME 302, Berkeley Math 221, ETH 227-0417
 */

#ifndef KRYLOV_REDUCTION_H
#define KRYLOV_REDUCTION_H

#include "interpolatory_reduction.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── Arnoldi Iteration ───────────────────────────────────────── */

/*
 * arnoldi_iteration
 *   Build an orthonormal basis Vₖ₊₁ = [v₁ ... vₖ₊₁] for
 *   Kₖ₊₁(A, b) and the upper Hessenberg matrix Hₖ (k+1 × k)
 *   such that:  A Vₖ = Vₖ₊₁ Hₖ
 *
 *   Algorithm: Modified Gram-Schmidt Arnoldi
 *     1. v₁ = b / ‖b‖
 *     2. For j = 1..k:
 *        a. w = A vⱼ
 *        b. For i = 1..j: h_{i,j} = vᵢᵀw;  w = w − h_{i,j} vᵢ
 *        c. h_{j+1,j} = ‖w‖
 *        d. If h_{j+1,j} ≈ 0: break (invariant subspace)
 *        e. v_{j+1} = w / h_{j+1,j}
 *
 *   Complexity: O(k²·n) for dense A, O(k · nnz(A)) for sparse A.
 *
 *   Parameters:
 *     A:       n×n system matrix
 *     b:       n-vector (starting vector)
 *     k:       number of Arnoldi steps
 *     V:       output basis (n × (k+1)), caller-allocated
 *     H:       output Hessenberg ((k+1) × k), caller-allocated
 *     actual:  output — actual rank achieved (≤ k)
 *
 *   Returns: 0 on success, -1 on error.
 */
int arnoldi_iteration(const Matrix* A, const real_t* b, int k,
                      Matrix* V, Matrix* H, int* actual);

/*
 * arnoldi_iteration_mgs
 *   Arnoldi with Modified Gram-Schmidt and reorthogonalization.
 *   MGS improves numerical orthogonality over classical GS.
 *   Optional second MGS pass (DGKS criterion) when ‖w‖ < η·‖A vⱼ‖.
 */
int arnoldi_iteration_mgs(const Matrix* A, const real_t* b, int k,
                          Matrix* V, Matrix* H, int* actual, real_t reorth_tol);

/* ── Rational Arnoldi (Shifted) ──────────────────────────────── */

/*
 * rational_arnoldi_shift
 *   Build rational Krylov basis at a single shift σ:
 *     Kₖ((σI−A)⁻¹, (σI−A)⁻¹b)
 *
 *   This is equivalent to standard Arnoldi on matrix A_shift = (σI−A)⁻¹
 *   with starting vector b_shift = (σI−A)⁻¹b.
 *
 *   Each step requires solving (σI−A)x = vⱼ, which is the dominant cost.
 *
 *   Theorem: Projecting onto this subspace ensures that the reduced model
 *   matches the first k moments of H(s) at s = σ.
 *
 *   Parameters:
 *     A, b, k:  as in arnoldi_iteration
 *     sigma:     shift (real or complex — use real part for real solves)
 *     V, H, actual: as in arnoldi_iteration
 *
 *   Returns: 0 on success, -1 on failure (singular σI−A).
 */
int rational_arnoldi_shift(const Matrix* A, const real_t* b, int k,
                            complex_t sigma,
                            Matrix* V, Matrix* H, int* actual);

/* ── Multi-Shift Rational Krylov ─────────────────────────────── */

/*
 * multi_shift_rational_krylov
 *   Build the union of rational Krylov subspaces at multiple shifts:
 *     K = Kₘ₁(σ₁) ∪ Kₘ₂(σ₂) ∪ ... ∪ Kₘₛ(σₛ)
 *
 *   Each block uses rational Arnoldi at shift σᵢ.
 *   The resulting basis is orthogonalized against all previous blocks.
 *
 *   This is the workhorse for interpolatory model reduction:
 *   the reduced model interpolates H(s) at each σᵢ with multiplicity mᵢ.
 *
 *   Parameters:
 *     A, b:     system matrix and starting vector
 *     shifts:   array of s complex shifts
 *     orders:   array of s multiplicities (kᵢ moments at each σᵢ)
 *     n_shifts: number of shifts s
 *     V, H:     output global basis and Hessenberg
 *     total_k:  output total subspace dimension
 */
int multi_shift_rational_krylov(const Matrix* A, const real_t* b,
                                 const complex_t* shifts,
                                 const int* orders, int n_shifts,
                                 Matrix* V, Matrix* H, int* total_k);

/* ── Two-Sided Lanczos (Non-Symmetric) ───────────────────────── */

/*
 * two_sided_lanczos
 *   Build bi-orthogonal bases Vₖ and Wₖ for the right and left
 *   Krylov subspaces Kₖ(A, b) and Kₖ(Aᵀ, cᵀ), such that
 *     Wₖᵀ Vₖ = I  and  Wₖᵀ A Vₖ = Tₖ
 *   where Tₖ is tridiagonal.
 *
 *   Algorithm (non-symmetric Lanczos):
 *     1. Choose v₁, w₁ such that w₁ᵀv₁ = 1
 *     2. For j = 1..k:
 *        αⱼ = wⱼᵀA vⱼ
 *        v̂ = A vⱼ − αⱼ vⱼ − βⱼ₋₁ vⱼ₋₁  (β₀v₀ = 0)
 *        ŵ = Aᵀ wⱼ − αⱼ wⱼ − γⱼ₋₁ wⱼ₋₁
 *        βⱼ = √|ŵᵀv̂|,  γⱼ = (ŵᵀv̂)/βⱼ
 *        vⱼ₊₁ = v̂/βⱼ,  wⱼ₊₁ = ŵ/γⱼ
 *
 *   Complexity: O(k·n²) for dense A.
 *
 *   Theorem: Two-sided Lanczos model reduction matches 2k moments
 *   versus k moments for one-sided Arnoldi (Padé case).
 */
int two_sided_lanczos(const Matrix* A, const real_t* b, const real_t* c,
                       int k, Matrix* V, Matrix* W, Matrix* T, int* actual);

/* ── Block Arnoldi (MIMO) ────────────────────────────────────── */

/*
 * block_arnoldi
 *   Build block Krylov basis for multi-input systems:
 *     Kₖ(A, B) = colspan[ B, AB, A²B, ..., Aᵏ⁻¹B ]
 *
 *   Each block step adds m vectors. Deflation removes linearly dependent
 *   vectors to maintain full column rank.
 *
 *   The resulting decomposition: A Vₖ = Vₖ₊₁ Ĥₖ  (block Hessenberg).
 *
 *   Complexity: O(k·m·n²) for dense A.
 *
 *   Parameters:
 *     A:        n×n system matrix
 *     B_mat:    n×m input matrix (column vectors stored in Matrix)
 *     k:        number of block steps
 *     V, H:     output block Arnoldi basis and block Hessenberg
 *     actual:   output — actual subspace dimension achieved
 */
int block_arnoldi(const Matrix* A, const Matrix* B_mat, int k,
                  Matrix* V, Matrix* H, int* actual);

/* ── Krylov-Based Model Reduction ────────────────────────────── */

/*
 * krylov_reduce_arnoldi
 *   One-step Krylov subspace reduction at infinity (Padé approximation).
 *
 *   Builds Kₖ(A⁻¹, A⁻¹B) via Arnoldi on A⁻¹, then projects
 *   Â = VᵀAV, B̂ = VᵀB, Ĉ = CV.
 *
 *   Matches first 2k moments at s = ∞ (first 2k Markov parameters).
 *
 *   Reference: Grimme (1997), Gallivan-Grimme-Van Dooren (1994)
 */
int krylov_reduce_arnoldi(const StateSpace* sys, int order,
                           ReducedModel* model);

/*
 * krylov_reduce_rational
 *   Rational Krylov reduction at specified shifts.
 *   Wraps multi_shift_rational_krylov + projection.
 */
int krylov_reduce_rational(const StateSpace* sys,
                            const InterpConfig* cfg,
                            ReducedModel* model);

/*
 * krylov_reduce_lanczos
 *   Two-sided Lanczos reduction (Padé at infinity).
 *   Matches 2k moments. May produce complex reduced model
 *   (non-symmetric projection).
 */
int krylov_reduce_lanczos(const StateSpace* sys, int order,
                           ReducedModel* model);

#ifdef __cplusplus
}
#endif

#endif /* KRYLOV_REDUCTION_H */
