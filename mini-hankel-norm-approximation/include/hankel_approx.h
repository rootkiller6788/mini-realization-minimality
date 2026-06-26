/**
 * hankel_approx.h — Optimal Hankel norm approximation (Glover 1984)
 *
 * Given a stable linear system G(s) = C(sI-A)^{-1}B + D of order n,
 * find a reduced system G_r(s) of order r < n such that
 * ||G - G_r||_H is minimized.
 *
 * By the AAK (Adamjan-Arov-Krein) theorem, the optimal Hankel norm
 * approximation error is exactly σ_{r+1} (the (r+1)-st Hankel singular value).
 *
 * Glover (1984) gave a constructive state-space algorithm:
 *   1. Compute balanced realization
 *   2. Separate anti-stable part from all-pass dilation
 *   3. Construct the reduced-order model
 *
 * Key result: ||G - G_r||_H = σ_{r+1}
 *            ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k  (L∞ bound)
 *
 * References:
 *   - Glover, K. (1984). Int. J. Control, 39(6), 1115-1193.
 *   - Adamjan, Arov, Krein (1971). Math. USSR Sbornik, 15(1), 31-73.
 *   - Antoulas, A.C. (2005). Approximation of Large-Scale Dynamical Systems.
 *
 * Knowledge Level: L4 (Fundamental Theorem: AAK), L5 (Algorithm: Glover)
 */

#ifndef HANKEL_APPROX_H
#define HANKEL_APPROX_H

#include "hankel_operator.h"
#include <stddef.h>

/* ──── Reduced System ────────────────────────────────────────────────── */

/**
 * hankel_reduced_sys_t — Reduced-order system from Hankel norm approximation.
 *
 * The reduced system G_r(s) = C_r (sI - A_r)^{-1} B_r + D_r
 * has state dimension r.
 */
typedef struct {
    size_t r;          /* reduced order */
    size_t m;          /* input dimension (preserved) */
    size_t p;          /* output dimension (preserved) */
    double *A_r;       /* r×r system matrix, column-major */
    double *B_r;       /* r×m input matrix, column-major */
    double *C_r;       /* p×r output matrix, row-major */
    double *D_r;       /* p×m feedthrough matrix, row-major */
    double error_bound; /* ||G - G_r||_H = σ_{r+1} */
    double l_inf_bound; /* L∞ bound: ≤ 2 Σ_{k=r+1}^n σ_k */
} hankel_reduced_sys_t;

/**
 * glover_all_pass_t — All-pass dilation from Glover's construction.
 *
 * The error system G - G_r can be dilated to an all-pass system,
 * meaning (G - G_r)(s) has constant singular values on the imaginary axis.
 * This is a key structural property enabling the optimality proof.
 */
typedef struct {
    size_t k;           /* anti-stable dimension */
    double *A_a;        /* anti-stable A matrix, k×k */
    double *B_a;        /* anti-stable B matrix, k×m */
    double *C_a;        /* anti-stable C matrix, p×k */
    double *D_a;        /* all-pass D term, p×m */
} glover_all_pass_t;

/**
 * glover_decomp_t — Glover decomposition of the balanced system.
 *
 * The balanced system is decomposed into:
 *   - stable_r: first r states (kept)
 *   - anti_stable: middle k states (removed, used in error system)
 *   - stable_tail: remaining n-r-k states (negligible)
 *
 * The anti-stable part is transformed to have eigenvalues
 * outside the unit circle (|λ| > 1 in discrete-time).
 */
typedef struct {
    size_t r;           /* order of reduced model */
    size_t k;           /* multiplicity of σ_{r+1} */
    double *A_11;       /* r×r: stable part (kept) */
    double *A_12;       /* r×k: coupling */
    double *A_22;       /* k×k: anti-stable part */
    double *B_1;        /* r×m: input to kept states */
    double *B_2;        /* k×m: input to removed states */
    double *C_1;        /* p×r: output from kept states */
    double *C_2;        /* p×k: output from removed states */
} glover_decomp_t;

/* ──── Lifecycle ────────────────────────────────────────────────────── */

hankel_reduced_sys_t *hankel_reduced_sys_alloc(size_t r, size_t m, size_t p);
void hankel_reduced_sys_free(hankel_reduced_sys_t *sys);

glover_all_pass_t *glover_all_pass_alloc(size_t k, size_t m, size_t p);
void glover_all_pass_free(glover_all_pass_t *ap);

glover_decomp_t *glover_decomp_alloc(size_t n, size_t r, size_t k,
                                      size_t m, size_t p);
void glover_decomp_free(glover_decomp_t *gd);

/* ──── AAK Optimal Approximation ─────────────────────────────────────── */

/**
 * hankel_optimal_approx — Compute optimal Hankel norm approximation.
 *
 * Implements Glover's 1984 algorithm:
 *   1. Compute balanced realization via Gramians
 *   2. Compute Hankel singular values σ_1 ≥ ... ≥ σ_n
 *   3. Identify σ_{r+1} (target singular value)
 *   4. Decompose into stable (σ > σ_{r+1}), boundary (σ = σ_{r+1}),
 *      and tail (σ < σ_{r+1})
 *   5. Construct all-pass embedding for the boundary block
 *   6. Extract reduced system matrices
 *
 * @param op     Hankel operator of the full-order system (Gramians computed).
 * @param r      Desired reduced order.
 * @return       Reduced system, or NULL on error.
 *
 * Complexity: O(n³) dominated by SVD/eigenvalue computations.
 * Theorem (AAK/Glover): ||G - G_r||_H = σ_{r+1} (achieved).
 * Theorem (Glover L∞): ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k.
 */
hankel_reduced_sys_t *hankel_optimal_approx(const hankel_op_t *op, size_t r);

/**
 * hankel_optimal_approx_ct — Continuous-time version.
 */
hankel_reduced_sys_t *hankel_optimal_approx_ct(const hankel_op_ct_t *op,
                                                 size_t r);

/* ──── Error Bounds ──────────────────────────────────────────────────── */

/**
 * hankel_approx_error_bound — Compute the L∞ error bound.
 *
 * ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k
 *
 * This gives a guaranteed bound on the frequency-domain error.
 *
 * @param op  Hankel operator with computed singular values.
 * @param r   Reduced order.
 * @return    Upper bound on ||G - G_r||_∞.
 */
double hankel_approx_error_bound(const hankel_op_t *op, size_t r);

/* ──── Model Validation ──────────────────────────────────────────────── */

/**
 * hankel_approx_validate — Validate reduced model by comparing frequency responses.
 *
 * Computes the maximum singular value of G(jω) - G_r(jω) over a
 * frequency grid to verify the error bounds.
 *
 * @param op       Original system.
 * @param reduced  Reduced system.
 * @param omega    Frequency grid points (length n_omega).
 * @param n_omega  Number of frequency points.
 * @param error    Output: max σ_max(G(jω_k) - G_r(jω_k)).
 * @return         0 on success.
 */
int hankel_approx_validate(const hankel_op_t *op,
                           const hankel_reduced_sys_t *reduced,
                           const double *omega, size_t n_omega,
                           double *error);

/**
 * hankel_approx_freq_response — Compute frequency response G(jω).
 *
 * G(jω) = C (jωI - A)^{-1} B + D
 *
 * @param A      System matrix, n×n column-major.
 * @param B      Input matrix, n×m column-major.
 * @param C      Output matrix, p×n row-major.
 * @param D      Feedthrough, p×m row-major (can be NULL).
 * @param n      State dimension.
 * @param m,p    I/O dimensions.
 * @param omega  Frequency point.
 * @param G      Output: p×m complex frequency response, row-major.
 */
void hankel_approx_freq_response(const double *A, const double *B,
                                  const double *C, const double *D,
                                  size_t n, size_t m, size_t p,
                                  double omega,
                                  double complex *G);

#endif /* HANKEL_APPROX_H */
