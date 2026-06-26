/**
 * @file mor_balanced.h
 * @brief Balanced Truncation and Balanced Realization
 *
 * Knowledge:
 *   L1 (Definitions): Balanced realization, principal component analysis of systems
 *   L2 (Core Concepts): State coordinate transformations, balancing transformation
 *   L3 (Math Structures): Balancing transformation matrix T, diagonal Gramians
 *   L4 (Fundamental Laws): Moore's theorem on balanced realizations
 *   L5 (Algorithms): Balanced truncation algorithm, square-root method
 *
 * A realization (A,B,C,D) is called balanced if its controllability Gramian P
 * and observability Gramian Q are equal and diagonal:
 *   P = Q = Sigma = diag(sigma_1, ..., sigma_n)
 * where sigma_i are the Hankel singular values.
 *
 * Moore (1981) proved that every minimal, stable LTI system admits a
 * balanced realization via state transformation x_b = T x.
 *
 * References:
 *   - Moore, "Principal Component Analysis in Linear Systems", IEEE AC-26, 1981
 *   - Laub et al., "Computation of System Balancing Transformations", IEEE AC-32, 1987
 *   - Tombs & Postlethwaite, "Truncated Balanced Realization", IJC 46, 1987
 */

#ifndef MOR_BALANCED_H
#define MOR_BALANCED_H

#include "mor_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Balanced Realization Definition
 * =================================================================== */

/**
 * @brief Balanced realization descriptor
 *
 * A realization is balanced when P = Q = diag(sigma_1, ..., sigma_n).
 * The states are sorted by decreasing Hankel singular value, meaning
 * x_1 is the most jointly controllable/observable direction.
 */
typedef struct {
    LTISystem *sys;             /**< The balanced system (A_b, B_b, C_b, D) */
    double *T;                  /**< Balancing transformation, n x n        */
    double *T_inv;              /**< Inverse transformation, n x n          */
    HankelSingularValues *hsv;  /**< Hankel singular values                 */
    bool is_balanced;           /**< Verification flag                      */
} BalancedRealization;

/* ===================================================================
 * L2: Balancing Operations
 * =================================================================== */

/**
 * @brief Compute balancing transformation
 *
 * Algorithm (Laub et al. 1987, "Square-root method"):
 *   1. Compute Cholesky factors: P = L_c L_c^T, Q = L_o L_o^T
 *   2. SVD of product: L_o^T L_c = U Sigma V^T
 *   3. Balancing transformation: T = Sigma^{-1/2} U^T L_o^T
 *      (with T^{-1} = L_c V Sigma^{-1/2})
 *   4. Bypass explicit inversion using the square-root formulation
 *
 * Complexity: O(n^3) dominated by Cholesky + SVD.
 *
 * @param sys   Stable, minimal LTI system
 * @param bal   Output: balanced realization (caller frees with mor_balanced_free)
 * @return      0 on success, -1 if system not stable/minimal
 */
int mor_balance(const LTISystem *sys, BalancedRealization *bal);

/**
 * @brief Construct reduced model by balanced truncation
 *
 * After balancing, partition the system conformably with r:
 *   A = [A11 A12; A21 A22],  B = [B1; B2],  C = [C1 C2]
 * where A11 is r x r.
 *
 * The truncated (projected) reduced model is:
 *   A_r = A11,  B_r = B1,  C_r = C1,  D_r = D
 *
 * This corresponds to the projection:
 *   V = T^{-1} [I_r; 0],  W^T = [I_r 0] T
 * which is a Petrov-Galerkin projection W^T A V.
 *
 * @param bal   Balanced realization
 * @param r     Desired reduced order (1 <= r < n)
 * @param res   Output: reduction result with reduced system
 * @return      0 on success
 */
int mor_balanced_truncation(const BalancedRealization *bal, int r,
                            ReductionResult *res);

/**
 * @brief Balanced residualization (singular perturbation approximation)
 *
 * Instead of truncating x_2 = 0 (which sets dx_2/dt = 0 instantly),
 * residualization sets dx_2/dt = 0 as an algebraic constraint:
 *   0 = A21 x_1 + A22 x_2 + B2 u
 *   => x_2 = -A22^{-1} (A21 x_1 + B2 u)
 *
 * Reduced model:
 *   A_r = A11 - A12 A22^{-1} A21
 *   B_r = B1  - A12 A22^{-1} B2
 *   C_r = C1  - C2 A22^{-1} A21
 *   D_r = D   - C2 A22^{-1} B2
 *
 * This preserves steady-state gain: G_r(0) = G(0).
 *
 * @param bal   Balanced realization
 * @param r     Desired reduced order
 * @param res   Output: reduction result
 * @return      0 on success
 */
int mor_balanced_residualization(const BalancedRealization *bal, int r,
                                 ReductionResult *res);

/* ===================================================================
 * L4: Stability and Error Analysis
 * =================================================================== */

/**
 * @brief Check if truncated reduced model preserves stability
 *
 * Theorem (Pernebo-Silverman 1982):
 *   If the truncated HSVs satisfy sigma_r > sigma_{r+1}, then
 *   the reduced model A_r = A11 is stable.
 *
 * In balanced coordinates, if there is a gap in the HSV spectrum,
 * the truncated model is guaranteed stable.
 *
 * @param bal   Balanced realization
 * @param r     Reduced order
 * @return      true if stability is guaranteed
 */
bool mor_bt_stability_guaranteed(const BalancedRealization *bal, int r);

/**
 * @brief Frequency-weighted balanced truncation
 *
 * Minimizes ||W_o(s) (G(s) - G_r(s)) W_i(s)||_inf
 * where W_i, W_o are input/output weighting filters.
 *
 * Uses frequency-weighted Gramians P_w, Q_w defined by:
 *   P_w = 1/(2 pi) \int G_w(jw) B B^T G_w^*(jw) dw
 * where G_w(s) = (sI - A)^{-1}.
 *
 * @param sys       Original system
 * @param Wi        Input weighting system
 * @param Wo        Output weighting system
 * @param r         Reduced order
 * @param res       Output: reduction result
 * @return          0 on success
 */
int mor_frequency_weighted_bt(const LTISystem *sys,
                               const LTISystem *Wi, const LTISystem *Wo,
                               int r, ReductionResult *res);

/**
 * @brief Select reduced order based on HSV decay
 *
 * Common heuristics:
 *   - Energy criterion: keep r s.t. sum_{i=1}^r sigma_i / sum_{i=1}^n sigma_i >= threshold
 *   - Gap criterion: choose r where sigma_r / sigma_{r+1} is maximized
 *   - Absolute: sigma_r > epsilon * sigma_1
 *
 * Returns the recommended order based on the specified criterion.
 */
typedef enum {
    HSV_CRITERION_ENERGY,       /**< Cumulative energy threshold     */
    HSV_CRITERION_GAP,          /**< Maximum singular value gap      */
    HSV_CRITERION_ABSOLUTE,     /**< Absolute threshold on sigma_r   */
    HSV_CRITERION_DECAY_RATE    /**< Exponential decay rate change   */
} HSVCriterion;

int mor_hsv_select_order(const HankelSingularValues *hsv,
                         HSVCriterion criterion, double param);

/* ===================================================================
 * L5: Algorithmic Variants
 * =================================================================== */

/**
 * @brief Square-root balanced truncation (SRBT)
 *
 * Avoids explicit balancing transformation by directly computing
 * projection matrices V and W from Cholesky factors.
 *
 * The SRBT algorithm (Varga 1991):
 *   1. P = L_c L_c^T, Q = L_o L_o^T
 *   2. SVD: L_o^T L_c = [U1 U2] diag(Sigma1, Sigma2) [V1 V2]^T
 *   3. V = L_c V1 Sigma1^{-1/2}, W = L_o U1 Sigma1^{-1/2}
 *   4. A_r = W^T A V, B_r = W^T B, C_r = C V
 *
 * This is more numerically robust than explicitly forming T and T^{-1}.
 */
int mor_square_root_bt(const LTISystem *sys, int r, ReductionResult *res);

/**
 * @brief Compute the balancing-free square-root method (BFSR)
 *
 * Varga & Anderson (2001) refinement: directly computes
 * projection matrices without the Sigma^{-1/2} scaling,
 * improving numerical behavior when HSVs vary widely in magnitude.
 */
int mor_balancing_free_sr(const LTISystem *sys, int r, ReductionResult *res);

/** Free a balanced realization structure */
void mor_balanced_free(BalancedRealization *bal);

#ifdef __cplusplus
}
#endif

#endif /* MOR_BALANCED_H */
