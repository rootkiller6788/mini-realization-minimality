/**
 * @file balanced_realization.h
 * @brief Balanced realization and truncation for model order reduction
 *
 * A balanced realization is one where the controllability and
 * observability Gramians are equal and diagonal:
 *
 *   W_c = W_o = Σ = diag(σ_1, σ_2, ..., σ_n)
 *
 * The σ_i are the Hankel singular values (HSVs) of the system.
 * They are similarity invariants and quantify the joint
 * controllability-observability of each state.
 *
 * Balanced Truncation (Moore, 1981):
 *  1. Compute balancing transformation T.
 *  2. Transform to balanced coordinates.
 *  3. Truncate states with small HSVs (σ_i < threshold).
 *
 * Properties of balanced truncation:
 *  - Preserves stability.
 *  - H∞ error bound: ||G - G_r||_∞ ≤ 2 ∑_{i=r+1}^n σ_i
 *
 * Reference: Moore, "Principal component analysis in linear systems:
 *            controllability, observability, and model reduction" (1981)
 * Reference: Glover, "All optimal Hankel-norm approximations of linear
 *            multivariable systems" (1984)
 * Reference: Antoulas, "Approximation of Large-Scale Dynamical
 *            Systems" (2005)
 *
 * Course alignment:
 *   MIT 6.242 - Advanced Control (balanced truncation)
 *   Stanford AA215A - Model reduction
 *   ETH 227-0220 - Large-scale control
 *   Cambridge 4F3 - Model order reduction
 */

#ifndef MINI_MINIMAL_REALIZATION_BALANCED_REALIZATION_H
#define MINI_MINIMAL_REALIZATION_BALANCED_REALIZATION_H

#include "state_space.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Result of balanced realization computation */
typedef struct {
    ss_model_t balanced;       /* System in balanced coordinates */
    matrix_t   T;              /* Balancing transformation matrix (n×n) */
    matrix_t   T_inv;          /* Inverse transformation */
    double    *hankel_sv;      /* Hankel singular values (length n) */
    size_t     n;              /* System order */
} balanced_result_t;

/* ---------------------------------------------------------------------------
 * Hankel singular values
 * ------------------------------------------------------------------------- */

/**
 * Compute the Hankel singular values of an LTI system.
 *
 * σ_i = √(λ_i(W_c W_o))
 *
 * where W_c and W_o are the controllability and observability Gramians.
 * The σ_i are similarity invariants (independent of coordinate choice).
 *
 * @param sys stable state-space model
 * @param hsv output array of Hankel singular values (length sys.n)
 * @return 0 on success
 */
int hankel_singular_values(const ss_model_t *sys, double *hsv);

/* ---------------------------------------------------------------------------
 * Balanced realization (Moore, 1981)
 * ------------------------------------------------------------------------- */

/**
 * Compute the balanced realization of a stable LTI system.
 *
 * Algorithm (square-root method, Laub et al. 1987):
 *  1. Compute Cholesky factors: W_c = L_c L_c^T, W_o = L_o L_o^T.
 *  2. Compute SVD: L_o^T L_c = U Σ V^T.
 *  3. Balancing transformation: T = L_c V Σ^{-1/2}, T^{-1} = Σ^{-1/2} U^T L_o^T.
 *  4. Transform system: A_b = T^{-1} A T, B_b = T^{-1} B, C_b = C T.
 *
 * The square-root method avoids explicit Gramian inversion and is
 * numerically superior.
 *
 * @param sys stable state-space model
 * @param result output balanced result (allocated by caller via
 *               balanced_result_alloc)
 * @return 0 on success, -1 if A is not Hurwitz
 */
int balanced_realization(const ss_model_t *sys, balanced_result_t *result);

/* ---------------------------------------------------------------------------
 * Balanced truncation (model order reduction)
 * ------------------------------------------------------------------------- */

/**
 * Reduce a stable system via balanced truncation to order r.
 *
 * Given a balanced realization, states corresponding to the smallest
 * n-r Hankel singular values are truncated.
 *
 * Error bound (Glover, 1984):
 *   ||G - G_r||_∞ ≤ 2 ∑_{i=r+1}^n σ_i
 *
 * @param sys stable state-space model (order n)
 * @param r desired reduced order (r < n)
 * @param reduced output reduced system (allocated by caller, order r)
 * @return 0 on success
 */
int balanced_truncation(const ss_model_t *sys, size_t r, ss_model_t *reduced);

/**
 * Balanced truncation with automatic order selection.
 * Truncates states with Hankel singular values < tol * σ_max.
 *
 * @param sys stable system
 * @param tol relative tolerance (e.g., 1e-6)
 * @param reduced output reduced system (allocated internally)
 * @param actual_order output: the resulting order
 * @return 0 on success
 */
int balanced_truncation_auto(const ss_model_t *sys, double tol,
                              ss_model_t *reduced, size_t *actual_order);

/* ---------------------------------------------------------------------------
 * Error computation
 * ------------------------------------------------------------------------- */

/**
 * Compute the H-infinity norm of the error between original and
 * reduced systems: ||G - G_r||_∞.
 *
 * Implementation uses the bisection method on the Hamiltonian matrix
 * associated with the error system.
 *
 * @return H-infinity norm, or -1 on error
 */
double error_hinf_norm(const ss_model_t *original, const ss_model_t *reduced);

/**
 * Compute the H2 norm of the error system.
 * @return H2 norm, or -1 on error
 */
double error_h2_norm(const ss_model_t *original, const ss_model_t *reduced);

/**
 * Verify the Glover bound: check that H∞ error ≤ 2 * sum(truncated HSVs).
 * @return 1 if bound holds, 0 otherwise
 */
int verify_glover_bound(const ss_model_t *original, const ss_model_t *reduced,
                        double tol);

/* ---------------------------------------------------------------------------
 * Allocation / deallocation
 * ------------------------------------------------------------------------- */

balanced_result_t balanced_result_alloc(size_t n);
void balanced_result_free(balanced_result_t *br);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_BALANCED_REALIZATION_H */
