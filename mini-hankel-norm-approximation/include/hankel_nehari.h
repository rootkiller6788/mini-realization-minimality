/**
 * hankel_nehari.h — Nehari problem and optimal H∞ approximation
 *
 * The Nehari problem: Given a causal (stable) transfer function G(s)
 * in H∞, find an anti-causal transfer function X(s) in H∞_{-} that
 * minimizes ||G - X||_∞.
 *
 * Nehari's Theorem (1957): min_{X ∈ H∞_{-}} ||G - X||_∞ = ||Γ_G||_H
 * where Γ_G is the Hankel operator of G.
 *
 * This is the fundamental connection between Hankel norm and H∞ distance.
 * The optimal anti-causal approximant is constructed from the
 * Schmidt vectors corresponding to the largest Hankel singular value.
 *
 * Extension (AAK): For a rank-r approximation:
 *   min_{rank(G_r) ≤ r} ||G - G_r||_H = σ_{r+1}(Γ_G)
 *
 * References:
 *   - Nehari, Z. (1957). "On bounded bilinear forms." Annals of Math., 65(1).
 *   - Adamjan, Arov, Krein (1971). Math. USSR Sbornik.
 *   - Francis, B.A. (1987). A Course in H∞ Control Theory. Springer.
 *   - Dym, H., Gohberg, I. (1982). "Extensions of matrix valued functions
 *     and block matrices." Indiana Univ. Math. J., 31(5), 733-765.
 *
 * Knowledge Level: L4 (Nehari Theorem), L5 (AAK Algorithm)
 */

#ifndef HANKEL_NEHARI_H
#define HANKEL_NEHARI_H

#include "hankel_operator.h"
#include <stddef.h>

/* ──── Anti-Causal System ───────────────────────────────────────────── */

/**
 * anticausal_sys_t — Anti-causal system (H∞_{-} element).
 *
 * An anti-causal system has all poles in the right half-plane
 * (continuous-time) or outside the unit circle (discrete-time).
 * It operates backward in time: output depends on future inputs.
 */
typedef struct {
    size_t k;          /* order */
    size_t m;          /* input dimension */
    size_t p;          /* output dimension */
    double *A_ac;      /* anti-causal A, k×k (anti-stable: all |λ| > 1 or Re(λ) > 0) */
    double *B_ac;      /* anti-causal B, k×m */
    double *C_ac;      /* anti-causal C, p×k */
    double *D_ac;      /* direct feedthrough, p×m */
} anticausal_sys_t;

/**
 * nehari_solution_t — Solution to the Nehari problem.
 *
 * Contains both the optimal Hankel norm distance and the
 * optimal anti-causal approximant.
 */
typedef struct {
    double distance;             /* ||G - X_opt||_∞ = σ_1 (Hankel norm) */
    anticausal_sys_t *X_opt;     /* optimal anti-causal approximant */
    double *sigma;               /* all Hankel singular values */
    size_t n_sigma;              /* number of singular values */
} nehari_solution_t;

/* ──── AAK Approximation ─────────────────────────────────────────────── */

/**
 * aak_approx_t — AAK approximation of rank r.
 *
 * G_r(s) is a rank-r approximation of G(s) in Hankel norm.
 * The error G - G_r has Hankel norm exactly σ_{r+1}.
 */
typedef struct {
    size_t r;              /* rank of approximation */
    double hankel_error;   /* ||G - G_r||_H = σ_{r+1} */
    double *A_r;           /* r×r system matrix, column-major */
    double *B_r;           /* r×m input matrix */
    double *C_r;           /* p×r output matrix */
    double *sigma_kept;    /* retained singular values, length r */
} aak_approx_t;

/* ──── Lifecycle ────────────────────────────────────────────────────── */

anticausal_sys_t *anticausal_sys_alloc(size_t k, size_t m, size_t p);
void anticausal_sys_free(anticausal_sys_t *ac);

nehari_solution_t *nehari_solution_alloc(size_t k, size_t n_sigma,
                                           size_t m, size_t p);
void nehari_solution_free(nehari_solution_t *ns);

aak_approx_t *aak_approx_alloc(size_t n_state, size_t r, size_t m, size_t p);
void aak_approx_free(aak_approx_t *aa);

/* ──── Nehari Problem Solver ────────────────────────────────────────── */

/**
 * nehari_solve — Solve the Nehari problem.
 *
 * Given a Hankel operator Γ, find the optimal anti-causal approximant
 * X_opt such that ||G - X_opt||_∞ is minimized.
 *
 * Algorithm:
 *   1. Compute Hankel singular values and Schmidt vectors of Γ
 *   2. The optimal distance is σ_max (largest HSV)
 *   3. Construct X_opt from the Schmidt pair (u_max, v_max)
 *   4. X_opt is anti-causal (all poles outside unit circle / RHP)
 *
 * @param op  Hankel operator of the causal system G.
 * @return    Nehari solution, or NULL on error.
 *
 * Theorem (Nehari): The returned distance equals the Hankel norm.
 * Theorem (Glover): X_opt has McMillan degree at most n-1.
 */
nehari_solution_t *nehari_solve(const hankel_op_t *op);

/**
 * nehari_solve_ct — Continuous-time Nehari problem.
 */
nehari_solution_t *nehari_solve_ct(const hankel_op_ct_t *op);

/* ──── Optimal Rank-r AAK Approximation ─────────────────────────────── */

/**
 * aak_approximate — Compute optimal rank-r Hankel norm approximation.
 *
 * Finds G_r of order r such that ||G - G_r||_H is minimized.
 * By AAK theorem: min ||G - G_r||_H = σ_{r+1}.
 *
 * This is the constructive version of the AAK theorem.
 *
 * @param op  Hankel operator of full system.
 * @param r   Desired rank.
 * @return    AAK approximation, or NULL on error.
 */
aak_approx_t *aak_approximate(const hankel_op_t *op, size_t r);

/**
 * aak_error_certificate — Compute the error system G - G_r.
 *
 * Verifies that ||G - G_r||_H = σ_{r+1} exactly.
 *
 * @param op  Original system operator.
 * @param aa  AAK approximation.
 * @return    Computed Hankel norm of error (should ≈ σ_{r+1}).
 */
double aak_error_certificate(const hankel_op_t *op,
                              const aak_approx_t *aa);

/* ──── Hankel Norm Properties ───────────────────────────────────────── */

/**
 * nehari_lower_bound — Compute lower bound for model reduction.
 *
 * For any reduced system G_r of order r:
 *   ||G - G_r||_∞ ≥ σ_{r+1} (the (r+1)-st Hankel singular value).
 *
 * This is a fundamental limitation: no reduced model can do better
 * than the Hankel norm bound.
 *
 * @param sigma  Hankel singular values, sorted descending.
 * @param n      Number of singular values.
 * @param r      Reduced order.
 * @return       Lower bound σ_{r+1} (or 0 if r >= n).
 */
double nehari_lower_bound(const double *sigma, size_t n, size_t r);

/**
 * nehari_upper_bound — Compute upper bound for balanced truncation.
 *
 * ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k
 *
 * @param sigma  Hankel singular values.
 * @param n      Number of values.
 * @param r      Reduced order.
 * @return       Upper bound.
 */
double nehari_upper_bound(const double *sigma, size_t n, size_t r);

#endif /* HANKEL_NEHARI_H */
