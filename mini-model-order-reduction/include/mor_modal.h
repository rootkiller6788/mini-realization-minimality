/**
 * @file mor_modal.h
 * @brief Modal Truncation and Singular Perturbation Approximation
 *
 * Knowledge:
 *   L1 (Definitions): Modal coordinates, eigenvalue decomposition, fast/slow dynamics
 *   L2 (Core Concepts): Dominant pole retention, DC gain matching, time-scale separation
 *   L3 (Math Structures): Eigenvalue decomposition, block diagonal form
 *   L4 (Fundamental Laws): Asymptotic stability under modal truncation
 *   L5 (Algorithms): Modal truncation, singular perturbation, composite reduction
 *
 * Two complementary approaches:
 *
 * 1. MODAL TRUNCATION: Keep the r eigenvalues with largest "dominance measure"
 *    (e.g., smallest |Re(lambda)| for slow dynamics, or largest residue norm).
 *
 * 2. SINGULAR PERTURBATION: Split state into slow (x1) and fast (x2),
 *    set epsilon * dx2/dt = 0 to obtain algebraic relation for fast states.
 *
 * References:
 *   - Kokotovic, Khalil, O'Reilly, "Singular Perturbation Methods in Control", SIAM 1999
 *   - Varga, "On Modal Techniques for Model Reduction", 1995
 *   - Davison, "A Method for Simplifying Linear Dynamic Systems", IEEE AC-11, 1966
 */

#ifndef MOR_MODAL_H
#define MOR_MODAL_H

#include "mor_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Modal Data Structures
 * =================================================================== */

/**
 * @brief Eigenvalue decomposition of real matrix A
 *
 * For real matrices, eigenvalues occur in real form or
 * complex conjugate pairs. The real Schur form is used
 * for numerical stability:
 *   A = Q T Q^T
 * where Q is orthogonal and T is quasi-upper-triangular
 * (block diagonal with 1x1 blocks for real eigenvalues
 *  and 2x2 blocks for complex conjugate pairs).
 */
typedef struct {
    int n;                  /**< Order                                */
    double *eig_real;       /**< Real parts of eigenvalues, n         */
    double *eig_imag;       /**< Imaginary parts of eigenvalues, n    */
    double *eigvecs;        /**< Eigenvectors (real form), n x n      */
    bool *is_real;          /**< True for real eigenvalues            */
    int n_real;             /**< Number of real eigenvalues            */
    int n_complex_pairs;    /**< Number of complex conjugate pairs     */
} EigenDecomposition;

/**
 * @brief Modal dominance measure
 *
 * Various criteria to rank eigenvalues for modal truncation.
 */
typedef enum {
    MODAL_DOMINANCE_REAL_PART,      /**< Keep smallest |Re(lambda)|   */
    MODAL_DOMINANCE_DAMPING,        /**< Keep smallest damping ratio  */
    MODAL_DOMINANCE_RESIDUE,        /**< Keep largest residue norm    */
    MODAL_DOMINANCE_DC_GAIN,        /**< Keep largest DC contribution */
    MODAL_DOMINANCE_HANKEL          /**< Modal Hankel singular value  */
} ModalDominanceType;

/* ===================================================================
 * L2: Modal Truncation
 * =================================================================== */

/**
 * @brief Compute eigenvalue decomposition for modal analysis
 *
 * Uses the QR algorithm on the real Schur form of A.
 * Complex eigenvalues come in conjugate pairs, represented
 * in real block form.
 *
 * @param A    System matrix, n x n, row-major
 * @param n    Dimension
 * @param eig  Output: eigenvalue decomposition
 * @return     0 on success
 */
int mor_eigen_decompose(const double *A, int n, EigenDecomposition *eig);

/**
 * @brief Compute modal dominance measures
 *
 * For each eigenvalue lambda_i, compute:
 *   1. |Re(lambda_i)| — smaller means slower decay (dominant for transient)
 *   2. |lambda_i|    — smaller means lower frequency
 *   3. ||R_i||       — residue norm: R_i = C v_i w_i^T B (contribution to output)
 *   4. DC gain contribution — ||C v_i w_i^T B / lambda_i||
 *
 * Rank eigenvalues by the specified dominance measure.
 * Output ranked_indices[0] is the most dominant mode.
 *
 * @param eig       Eigenvalue decomposition
 * @param sys       Original system (for residue computation)
 * @param type      Dominance criterion
 * @param ranked    Output: indices sorted by dominance (most dominant first), length n
 * @return          0 on success
 */
int mor_modal_dominance(const EigenDecomposition *eig, const LTISystem *sys,
                        ModalDominanceType type, int *ranked);

/**
 * @brief Modal truncation: keep r most dominant modes
 *
 * 1. Compute eigenvalue decomposition of A: A = V Lambda V^{-1}
 * 2. Transform to modal coordinates: z = V^{-1} x
 * 3. Separate into retained (z1, r modes) and truncated (z2, n-r modes)
 * 4. Reduced model uses retained modes
 *
 * In modal coordinates:
 *   dz1/dt = Lambda1 z1 + Bm1 u
 *   y      = Cm1 z1 + D u
 *
 * where Lambda1 = diag(lambda_1, ..., lambda_r) in real block form.
 *
 * Stability: If all retained eigenvalues have Re(lambda) < 0,
 *   the reduced model is stable.
 * Accuracy: Good if truncated modes have fast dynamics (large |Re(lambda)|).
 *
 * @param sys    Original system
 * @param r      Reduced order
 * @param type   Dominance criterion
 * @param res    Output: reduction result
 * @return       0 on success
 */
int mor_modal_truncation(const LTISystem *sys, int r,
                         ModalDominanceType type, ReductionResult *res);

/**
 * @brief Dominant pole algorithm (DPA)
 *
 * Iteratively finds the r most dominant poles using Newton's method
 * on the transfer function. Dominance is measured by:
 *   |R_i| / |Re(lambda_i)|
 * where R_i is the residue of G(s) at pole lambda_i.
 *
 * This avoids computing all n eigenvalues when only r << n are needed.
 * Useful for large-scale systems.
 */
int mor_dominant_poles(const LTISystem *sys, int r,
                       double *poles_re, double *poles_im,
                       double *residues, int max_iter, double tol);

/* ===================================================================
 * L3: Singular Perturbation Approximation
 * =================================================================== */

/**
 * @brief Singular perturbation (residualization)
 *
 * Assumes the system has a two-time-scale structure:
 *   dx1/dt = A11 x1 + A12 x2 + B1 u   (slow)
 *   eps * dx2/dt = A21 x1 + A22 x2 + B2 u   (fast, eps << 1)
 *
 * Setting eps = 0 gives the quasi-steady-state:
 *   x2 = -A22^{-1} (A21 x1 + B2 u)
 *
 * Reduced slow subsystem:
 *   dx1/dt = (A11 - A12 A22^{-1} A21) x1 + (B1 - A12 A22^{-1} B2) u
 *   y      = (C1 - C2 A22^{-1} A21) x1 + (D - C2 A22^{-1} B2) u
 *
 * Key properties:
 *   - Preserves DC gain: G_r(0) = G(0)
 *   - Better low-frequency approximation than truncation
 *   - D_r != D (feedthrough changes)
 *
 * @param sys     Original system
 * @param r       Number of slow states to retain
 * @param method  Partitioning method for slow/fast states
 * @param res     Output: reduction result
 * @return        0 on success
 */
int mor_singular_perturbation(const LTISystem *sys, int r,
                               MORMethod method, ReductionResult *res);

/**
 * @brief Time-scale separation analysis
 *
 * Compute the condition number of the fast subsystem A22.
 * Large condition number -> stiff system, singular perturbation
 * is appropriate. Small condition number -> balanced truncation
 * may be better.
 *
 * Also computes the time-scale ratio:
 *   tau_slow / tau_fast = max|lambda_fast| / min|lambda_slow|
 *
 * @param sys   LTI system
 * @param r     Proposed number of slow states
 * @param ratio Output: time-scale ratio
 * @param cond  Output: condition number of fast A22 block
 * @return      0 on success
 */
int mor_timescale_separation(const LTISystem *sys, int r,
                              double *ratio, double *cond);

/* ===================================================================
 * L4: Theoretical Properties
 * =================================================================== */

/**
 * @brief Error analysis for singular perturbation
 *
 * For a system with explicit time-scale parameter epsilon:
 *   || x1(t) - x1_reduced(t) || = O(epsilon)  uniformly on [0, T]
 *
 * The approximation error in the slow manifold satisfies the
 * Tikhonov theorem conditions (Kokotovic et al. 1999).
 *
 * @param sys   Original system
 * @param res   Reduction result
 * @return      Approximation of the leading-order error coefficient
 */
double mor_singpert_error_coeff(const LTISystem *sys,
                                 const ReductionResult *res);

/**
 * @brief Stability of residualized model
 *
 * Theorem: If the original system is stable and A22 is Hurwitz
 * (fast dynamics are stable), then the reduced model obtained
 * by singular perturbation is also stable.
 *
 * The fast eigenvalues must have strictly larger magnitude
 * than the slow ones for the time-scale separation to be valid.
 */
bool mor_residualization_stable(const LTISystem *sys, int r);

/* ===================================================================
 * L5: Hybrid and Composite Methods
 * =================================================================== */

/**
 * @brief Composite reduction: modal + balanced
 *
 * 1. Use modal analysis to identify fast/slow partition
 * 2. Apply balanced truncation to the slow subsystem
 * 3. Apply singular perturbation to the fast subsystem (if needed)
 * 4. Combine results
 *
 * This is effective for systems with:
 *   - Well-separated time scales AND
 *   - Moderate state dimension in each scale
 */
int mor_composite_reduction(const LTISystem *sys, int r,
                             ReductionResult *res);

/**
 * @brief Structure-preserving modal reduction for second-order systems
 *
 * Second-order form: M q'' + D q' + K q = B_f u
 * This preserves the second-order structure in the reduced model,
 * important for structural dynamics (FEM models).
 *
 * The reduced model is also second-order:
 *   M_r q_r'' + D_r q_r' + K_r q_r = B_fr u
 *
 * @param M     Mass matrix, n x n
 * @param D     Damping matrix, n x n
 * @param K     Stiffness matrix, n x n
 * @param B_f   Force input matrix, n x m
 * @param C_q   Displacement output matrix, p x n
 * @param n     Dimension
 * @param m     Input dimension
 * @param p     Output dimension
 * @param r     Reduced order
 * @param Mr    Output: reduced mass matrix, r x r
 * @param Dr    Output: reduced damping matrix, r x r
 * @param Kr    Output: reduced stiffness matrix, r x r
 * @param B_fr  Output: reduced input matrix, r x m
 * @param C_qr  Output: reduced output matrix, p x r
 * @return      0 on success
 */
int mor_second_order_modal(const double *M, const double *D, const double *K,
                            const double *B_f, const double *C_q,
                            int n, int m, int p, int r,
                            double *Mr, double *Dr, double *Kr,
                            double *B_fr, double *C_qr);

/** Free eigenvalue decomposition */
void mor_eigen_decomp_free(EigenDecomposition *eig);

#ifdef __cplusplus
}
#endif

#endif /* MOR_MODAL_H */
