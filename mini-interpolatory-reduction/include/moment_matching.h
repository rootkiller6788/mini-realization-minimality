/*
 * moment_matching.h — Moment Matching Theory and Computation
 *
 * L1 Definitions:
 *   - k-th moment of transfer function H(s) at expansion point σ:
 *       ηₖ(σ) = (1/k!) · dᵏH/dsᵏ|_{s=σ}
 *     For SISO: ηₖ(σ) = C(σI−A)⁻⁽ᵏ⁺¹⁾B  ∈ ℂ
 *
 *   - Moments at infinity (σ = ∞): Markov parameters
 *       M₀ = D,  Mₖ = CAᵏ⁻¹B  for k ≥ 1
 *
 *   - Moment matching condition: Ĥ(s) matches H(s) at σ up to order J if
 *       η̂ₖ(σ) = ηₖ(σ)   for k = 0, 1, ..., J−1
 *
 * L2 Core Concepts:
 *   - Padé approximation: matching moments at σ = ∞
 *   - Partial realization: realization from a finite sequence of Markov
 *     parameters (Ho-Kalman algorithm)
 *   - Shaō's bound: error ‖H − Ĥ‖∞ ≤ 2 Σᵢ₌ᵣ₊₁ⁿ σᵢ (singular values)
 *   - Multipoint Padé: matching moments at multiple distinct σᵢ
 *
 * L3 Mathematical Structures:
 *   - Moment generating function: H(s) = Σₖ₌₀^∞ ηₖ(∞) s⁻⁽ᵏ⁺¹⁾
 *   - Laurent expansion at σ: H(s) = Σₖ₌₀^∞ ηₖ(σ) (s−σ)ᵏ
 *   - Sylvester equation for moments:
 *       (σI−A) P_σ = B  ⇒  P_σ = (σI−A)⁻¹B
 *       gives η₀ = CP_σ, η₁ = −CAP_σ, ...
 *
 * L4 Fundamental Theorems:
 *   - **Grimme's Theorem (1997)**: Let V be a basis of Kₖ((σI−A)⁻¹, (σI−A)⁻¹B).
 *     Then the reduced model via Galerkin projection (Â=VᵀAV, B̂=VᵀB, Ĉ=CV)
 *     matches k moments of H(s) at s=σ.
 *     If σ=∞ (Krylov subspace of A⁻¹), matches 2k moments (Padé).
 *
 *   - **de Villemagne & Skelton (1987)**: Let V and W be bases of
 *     Kₖ(A⁻¹, A⁻¹B) and Kₖ(A⁻ᵀ, A⁻ᵀCᵀ). Petrov-Galerkin projection
 *     matches 2k moments (versus k for one-sided).
 *
 *   - **Moment Matching = Interpolation**:
 *     H(σᵢ) = Ĥ(σᵢ) ⇔ the 0th moments match
 *     H'(σᵢ) = Ĥ'(σᵢ) ⇔ the 0th and 1st moments match
 *     H⁽ʲ⁾(σᵢ) = Ĥ⁽ʲ⁾(σᵢ) ⇔ moments 0..j match
 *
 * Reference: Antoulas §11.1-11.3; Grimme (1997 PhD thesis, UIUC)
 * Courses: MIT 6.242, Stanford CME 302, ETH 227-0225
 */

#ifndef MOMENT_MATCHING_H
#define MOMENT_MATCHING_H

#include "interpolatory_reduction.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── Moment Computation ──────────────────────────────────────── */

/*
 * compute_moments_at_infinity
 *   Compute the first k+1 Markov parameters (moments at ∞):
 *     M₀ = D,  M₁ = CB,  M₂ = CAB,  M₃ = CA²B, ..., Mₖ = CAᵏ⁻¹B
 *
 *   For SISO: each Mᵢ is a scalar.
 *   For MIMO: each Mᵢ is a p×m matrix (stored row-major).
 *
 *   Complexity: O(k·n²) for dense A (k matrix-vector products).
 *
 *   Parameters:
 *     sys:       state-space realization
 *     k:         number of moments (computes M₀..Mₖ)
 *     moments:   output array of k+1 complex scalars (SISO) or
 *                matrices (MIMO — caller interprets appropriately)
 */
int compute_moments_at_infinity(const StateSpace* sys, int k,
                                 complex_t* moments);

/*
 * compute_moment_at_shift
 *   Compute the k-th moment of H(s) at a finite shift σ:
 *     ηₖ(σ) = C(σI−A)⁻⁽ᵏ⁺¹⁾B
 *
 *   Computed via repeated solves: solve (σI−A)v₀ = B,
 *   then iterate: solve (σI−A)vⱼ = vⱼ₋₁,  ηⱼ = C vⱼ.
 *
 *   Complexity: O(k·n³) for dense LU, O(k·n) for sparse.
 *
 *   The first moment (k=0) is just H(σ):
 *     η₀(σ) = C(σI−A)⁻¹B
 */
complex_t compute_moment_at_shift(const StateSpace* sys,
                                   complex_t sigma, int k);

/*
 * compute_moments_at_shift
 *   Compute all moments η₀..ηⱼ at shift σ in one pass.
 *   More efficient than calling compute_moment_at_shift j+1 times,
 *   as it reuses the Krylov sequence v₀, v₁, ..., vⱼ.
 *
 *   Returns: number of moments successfully computed.
 */
int compute_moments_at_shift(const StateSpace* sys, complex_t sigma,
                              int j, complex_t* moments);

/* ── Moment Matching Verification ────────────────────────────── */

/*
 * verify_moment_matching
 *   Verify that the reduced model Ĥ matches the first k moments
 *   of the original H at shift σ.
 *
 *   Returns the maximum absolute error among moments 0..k−1.
 *   < 1e-10 indicates exact match (within numerical precision).
 *
 *   Parameters:
 *     sys:      original system
 *     model:    reduced model
 *     sigma:    expansion point
 *     k:        number of moments to check
 *
 *   Returns: max |η̂ⱼ − ηⱼ| for j = 0..k-1.
 */
real_t verify_moment_matching(const StateSpace* sys,
                               const ReducedModel* model,
                               complex_t sigma, int k);

/*
 * verify_multipoint_matching
 *   Verify moment matching at multiple shifts with different orders.
 *
 *   Returns the max error across all (shift, moment) pairs.
 */
real_t verify_multipoint_matching(const StateSpace* sys,
                                   const ReducedModel* model,
                                   const complex_t* shifts,
                                   const int* orders,
                                   int n_shifts);

/* ── Partial Realization (Ho-Kalman) ─────────────────────────── */

/*
 * ho_kalman_realization
 *   Construct a minimal state-space realization from a sequence
 *   of Markov parameters M₀, M₁, ..., M₂ₖ via the Ho-Kalman algorithm.
 *
 *   Algorithm:
 *     1. Form block Hankel matrix H from M₁..M₂ₖ₋₁
 *     2. SVD: H = U Σ Vᵀ
 *     3. Truncate to rank r (largest r singular values)
 *     4. Construct (A,B,C) from U, Σ, V via shift structure
 *
 *   This is the classic partial realization / system identification
 *   method. For SISO, H is k×k; for MIMO, H is kp×km.
 *
 *   Complexity: O(k³) for SVD.
 *
 *   Parameters:
 *     markov_params:  sequence of 2k p×m Markov parameter matrices
 *     k:              Hankel block size
 *     m, p:           input/output dimensions
 *     sys_out:        output minimal realization (order ≤ k·min(p,m))
 *
 *   Returns: actual order of the realization.
 */
int ho_kalman_realization(const complex_t* markov_params, int k,
                           int m, int p, StateSpace* sys_out);

/*
 * moment_matching_error_bound
 *   Compute Shaō's ℋ∞ error bound for moment-matched reduced models:
 *
 *     ‖H − Ĥ‖_ℋ∞ ≤ 2 · Σ_{i=r+1}^{n} σᵢ
 *
 *   where σᵢ are the Hankel singular values of the original system.
 *   This provides an a priori error estimate for balanced truncation
 *   and, under some conditions, for moment-matched models.
 *
 *   Parameters:
 *     sys:  original system
 *     r:    reduced order
 *
 *   Returns: upper bound on ℋ∞ error, or -1 if computation fails.
 */
real_t moment_matching_error_bound(const StateSpace* sys, int r);

/*
 * compute_sylvester_residual
 *   Compute the Sylvester equation residual for moment matching:
 *     R = AV − VÂ − B B̂ᵀ  (or another formulation)
 *
 *   The Sylvester residual quantifies how well the projection subspace
 *   approximates an invariant subspace. Small residual → good matching.
 *
 *   Complexity: O(r·n²).
 */
real_t compute_sylvester_residual(const StateSpace* sys,
                                   const ReducedModel* model);

#ifdef __cplusplus
}
#endif

#endif /* MOMENT_MATCHING_H */
