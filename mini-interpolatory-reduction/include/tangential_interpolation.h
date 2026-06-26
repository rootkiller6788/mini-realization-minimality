/*
 * tangential_interpolation.h — Tangential Interpolation for MIMO Systems
 *
 * L1 Definitions:
 *   - Tangential interpolation: Instead of matching full transfer matrix
 *     H(σᵢ) ∈ ℂ^{p×m}, match only along selected input/output directions:
 *       r̂ᵢᵀ · H(σᵢ) = r̂ᵢᵀ · Ĥ(σᵢ)    (right tangential)
 *       H(σᵢ) · ℓ̂ᵢ = Ĥ(σᵢ) · ℓ̂ᵢ     (left tangential)
 *     where r̂ᵢ ∈ ℂᵐ (right tangent direction) and ℓ̂ᵢ ∈ ℂᵖ (left tangent direction).
 *
 *   - Bitangential interpolation: Combines left and right tangential
 *     interpolation at the same shift:
 *       ℓ̂ᵢᵀ · H'(σᵢ) · r̂ᵢ = ℓ̂ᵢᵀ · Ĥ'(σᵢ) · r̂ᵢ
 *
 * L2 Core Concepts:
 *   - Right tangential Krylov: vᵢ = (σᵢI−A)⁻¹B·r̂ᵢ
 *   - Left tangential Krylov:  wᵢ = (σᵢI−A)⁻ᵀCᵀ·ℓ̂ᵢ
 *   - MIMO moment: vector/matrix-valued moment matched along directions
 *   - Direction selection: how to choose r̂ᵢ and ℓ̂ᵢ optimally
 *
 * L3 Mathematical Structures:
 *   - Right interpolatory basis:
 *       V = [ (σ₁I−A)⁻¹B r̂₁ | (σ₂I−A)⁻¹B r̂₂ | ... | (σₖI−A)⁻¹B r̂ₖ ]
 *   - Left interpolatory basis:
 *       W = [ (σ₁I−A)⁻ᵀCᵀ ℓ̂₁ | (σ₂I−A)⁻ᵀCᵀ ℓ̂₂ | ... | (σₖI−A)⁻ᵀCᵀ ℓ̂ₖ ]
 *   - Tangential Sylvester equation:
 *       AV − VÂ − B B̂ᵀ = 0   (with appropriate dimensions)
 *
 * L4 Fundamental Theorems:
 *   - **Gallivan-Vandendorpe-Van Dooren (2004)**: Tangential interpolation
 *     conditions for MIMO model reduction. A reduced model of order r
 *     satisfying r tangential interpolation conditions matches the
 *     transfer function along those directions.
 *
 *   - **Bunse-Gerstner et al. (2010)**: Bitangential Hermite interpolation
 *     for H₂-optimal MIMO model reduction (tangential IRKA).
 *
 *   - **Gugercin-Antoulas-Beattie (2008)**: MIMO IRKA using tangential
 *     interpolation — at fixed points, reduced model satisfies
 *     MIMO Wilson conditions.
 *
 * Reference: Gallivan, Vandendorpe, Van Dooren — "Model reduction of
 *            MIMO systems via tangential interpolation" (Siam J. Mat. Anal. 2004)
 * Courses: MIT 6.242, Virginia Tech AOE 5984, ETH 227-0225
 */

#ifndef TANGENTIAL_INTERPOLATION_H
#define TANGENTIAL_INTERPOLATION_H

#include "interpolatory_reduction.h"
#include "irka.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── Tangential Direction Data ───────────────────────────────── */

typedef struct {
    complex_t* r_hat;      /* right tangent directions (m × n_shifts, col-major) */
    complex_t* l_hat;      /* left tangent directions  (p × n_shifts, col-major) */
    int        n_shifts;   /* number of interpolation points */
} TangentialData;

/*
 * tangential_data_alloc / free
 *   Allocate and release tangential direction data.
 */
TangentialData tangential_data_alloc(int n_shifts, int m, int p);
void            tangential_data_free(TangentialData* td);

/* ── Tangential Basis Construction ───────────────────────────── */

/*
 * build_right_tangential_basis
 *   Construct right tangential rational Krylov basis:
 *     V = [(σ₁I−A)⁻¹B·r̂₁ | ... | (σₖI−A)⁻¹B·r̂ₖ]
 *
 *   Each column requires solving (σᵢI−A)vᵢ = B·r̂ᵢ.
 *
 *   The resulting basis V (n × k) spans a subspace from which
 *   the reduced model interpolates the transfer function along
 *   directions r̂ᵢ at shifts σᵢ.
 *
 *   Complexity: O(k·n³) for k dense solves.
 *
 *   Parameters:
 *     sys:      original system
 *     shifts:   k complex interpolation points
 *     r_hat:    k right tangent direction vectors (m each, col-major)
 *     k:        number of interpolation points
 *     V:        output right basis (n × k), caller-allocated
 *
 *   Returns: 0 on success, -1 on error.
 */
int build_right_tangential_basis(const StateSpace* sys,
                                  const complex_t* shifts,
                                  const complex_t* r_hat,
                                  int k, Matrix* V);

/*
 * build_left_tangential_basis
 *   Construct left tangential rational Krylov basis:
 *     W = [(σ₁I−A)⁻ᵀCᵀ·ℓ̂₁ | ... | (σₖI−A)⁻ᵀCᵀ·ℓ̂ₖ]
 *
 *   Each column requires solving (σᵢI−A)ᵀwᵢ = Cᵀ·ℓ̂ᵢ.
 *
 *   Parameters:
 *     sys, shifts, l_hat, k:  as above
 *     W:        output left basis (n × k)
 */
int build_left_tangential_basis(const StateSpace* sys,
                                 const complex_t* shifts,
                                 const complex_t* l_hat,
                                 int k, Matrix* W);

/*
 * build_bitangential_basis
 *   Construct both right and left tangential bases and enforce
 *   biorthogonality: WᵀV = I.
 *
 *   Uses SVD-based biorthogonalization:
 *     1. Compute UΣZᵀ = WᵀV (SVD)
 *     2. V ← V·Z·Σ⁻½
 *     3. W ← W·U·Σ⁻½
 *
 *   Then: WᵀV = I and WᵀAV gives the reduced system matrix.
 *
 *   Complexity: O(k²·n + k³).
 */
int build_bitangential_basis(const StateSpace* sys,
                              const complex_t* shifts,
                              const complex_t* r_hat,
                              const complex_t* l_hat,
                              int k, Matrix* V, Matrix* W);

/* ── Tangential Model Reduction ───────────────────────────────── */

/*
 * tangential_reduce
 *   Perform tangential interpolatory model reduction.
 *
 *   Constructs right and left tangential bases, then computes
 *   the Petrov-Galerkin reduced model:
 *     Â = WᵀAV,  B̂ = WᵀB,  Ĉ = CV
 *
 *   The reduced model interpolates H(s) along the right directions
 *   r̂ᵢ at shifts σᵢ, and along the left directions ℓ̂ᵢ at σᵢ.
 *
 *   Parameters:
 *     sys, shifts, td: interpolation configuration
 *     model:            output reduced model (r = td.n_shifts)
 */
int tangential_reduce(const StateSpace* sys,
                       const complex_t* shifts,
                       const TangentialData* td,
                       ReducedModel* model);

/*
 * tangential_irka_reduce
 *   Tangential IRKA: H₂-optimal MIMO model reduction.
 *
 *   At each IRKA iteration, tangent directions are updated to be
 *   the left/right eigenvectors of the reduced model:
 *     r̂ᵢ = B̂ᵀ·x̂ᵢ   (right eigenvectors of Â)
 *     ℓ̂ᵢ = Ĉ·ŷᵢ    (left eigenvectors of Â)
 *
 *   At convergence, the Wilson conditions for MIMO are satisfied:
 *     H(−λ̂ᵢ)·B̂ᵀ x̂ᵢ = Ĥ(−λ̂ᵢ)·B̂ᵀ x̂ᵢ
 *     Ĉ ŷᵢ·H(−λ̂ᵢ)  = Ĉ ŷᵢ·Ĥ(−λ̂ᵢ)
 *     and bitangential Hermite conditions hold.
 *
 *   Parameters:
 *     sys, order, cfg, model, iter_used:  as in irka_reduce
 */
int tangential_irka_reduce(const StateSpace* sys, int order,
                            const IrkaConfig* cfg, ReducedModel* model,
                            int* iter_used);

/* ── Direction Selection Strategies ──────────────────────────── */

/*
 * select_dominant_directions
 *   Automatically select tangential directions from the SVD of
 *   the transfer function samples at given frequencies.
 *
 *   For each frequency σᵢ, compute the SVD of H(σᵢ):
 *     H(σᵢ) = Uᵢ Σᵢ Vᵢ*
 *
 *   Right directions r̂ᵢ = first column of Vᵢ (dominant input direction)
 *   Left directions  ℓ̂ᵢ = first column of Uᵢ (dominant output direction)
 *
 *   This focuses the reduction on the most energetic input/output
 *   directions at each frequency.
 *
 *   Complexity: O(k·min(p,m)³) for k SVDs.
 */
int select_dominant_directions(const StateSpace* sys,
                                const complex_t* shifts,
                                int k, TangentialData* td);

/*
 * select_randomized_directions
 *   Choose random tangent directions for exploration.
 *   Useful as a baseline or for initialization of iterative methods.
 */
void select_randomized_directions(int k, int m, int p,
                                   complex_t* r_hat, complex_t* l_hat);

/* ── MIMO Transfer Function Evaluation ───────────────────────── */

/*
 * transfer_function_evaluate_mimo
 *   Evaluate the full p×m transfer matrix at a complex frequency s.
 *
 *   Computes H(s) = C(sI−A)⁻¹B + D by solving n linear systems
 *   of size n (one per input column of B).
 *
 *   For large m, this is expensive; tangential methods avoid this
 *   by only evaluating along selected directions.
 *
 *   Complexity: O(m·n³) for dense solve.
 */
int transfer_function_evaluate_mimo(const StateSpace* sys,
                                     complex_t s,
                                     complex_t* H_mat);

/*
 * tangential_error_check
 *   Verify that the reduced model interpolates along the specified
 *   tangential directions: ‖r̂ᵢᵀ(H(σᵢ) − Ĥ(σᵢ))‖ < tol.
 *
 *   Returns max error across all shifts.
 */
real_t tangential_error_check(const StateSpace* sys,
                               const ReducedModel* model,
                               const complex_t* shifts,
                               const TangentialData* td);

#ifdef __cplusplus
}
#endif

#endif /* TANGENTIAL_INTERPOLATION_H */
