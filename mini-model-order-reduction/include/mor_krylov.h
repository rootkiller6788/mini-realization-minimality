/**
 * @file mor_krylov.h
 * @brief Krylov Subspace Methods for Model Order Reduction
 *
 * Knowledge:
 *   L1 (Definitions): Krylov subspace, moment matching, Arnoldi/Lanczos processes
 *   L2 (Core Concepts): Pade approximation, rational Krylov, shift-invariance
 *   L3 (Math Structures): Krylov basis V_k, Hessenberg matrix H_k
 *   L4 (Fundamental Laws): Moment matching theorem: r steps match 2r moments
 *   L5 (Algorithms): Arnoldi, Lanczos, rational Arnoldi, dual Arnoldi
 *
 * Moment Matching Theorem:
 *   If V_k spans K_k(A, B) and W_k spans K_k(A^T, C^T), then
 *   the reduced model G_r(s) = C_r (sI - A_r)^{-1} B_r matches
 *   the first 2k moments of G(s) = C (sI - A)^{-1} B.
 *
 * References:
 *   - Freund, "Model Reduction Methods Based on Krylov Subspaces", Acta Numerica 2003
 *   - Grimme, "Krylov Projection Methods for Model Reduction", PhD thesis, 1997
 *   - Gallivan et al., "Krylov Subspace Methods for Large-Scale MOR", 1994
 */

#ifndef MOR_KRYLOV_H
#define MOR_KRYLOV_H

#include "mor_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Krylov Subspace Definition
 * =================================================================== */

/**
 * @brief Block Krylov subspace
 *
 * K_k(A, R) = colspan{ R, A R, A^2 R, ..., A^{k-1} R }
 *
 * where A is n x n and R is n x m (block of starting vectors).
 * dim(K_k) <= k * m (with equality iff the vectors are linearly independent).
 */
typedef struct {
    int n;              /**< State space dimension                  */
    int m;              /**< Block size (number of columns in R)   */
    int k;              /**< Krylov order (number of block steps)  */
    double *V;          /**< Orthonormal basis, n x (k*m)          */
    double *H;          /**< Block Hessenberg matrix, (k*m) x (k*m)*/
    double *R;          /**< Starting block (residual), n x m       */
    bool *deflated;     /**< Deflation mask for rank-deficient case */
} KrylovBasis;

/* ===================================================================
 * L2: Core Krylov Methods
 * =================================================================== */

/**
 * @brief Block Arnoldi process
 *
 * Generates an orthonormal basis V for K_k(A, R) and the block
 * upper-Hessenberg matrix H = V^T A V.
 *
 * Algorithm (Block Arnoldi, Saad 1980):
 *   V_1 = qr(R)  (thin QR factorization of starting block)
 *   for j = 1, ..., k-1:
 *     W = A * V_j
 *     for i = 1, ..., j:
 *       H_{i,j} = V_i^T * W
 *       W = W - V_i * H_{i,j}
 *     end
 *     V_{j+1} * H_{j+1,j} = qr(W)  (QR of residual)
 *   end
 *
 * Deflation: If ||W|| is below tolerance, the process deflates
 * (reduces effective block size) rather than breaking down.
 *
 * Complexity: O(k^2 * n * m^2 + k * n^2 * m)
 *
 * @param A      System matrix, n x n
 * @param R      Starting block, n x m
 * @param n      State dimension
 * @param m      Block size
 * @param k      Number of Krylov steps
 * @param basis  Output: Krylov basis (caller-allocated)
 * @param tol    Deflation tolerance
 * @return       Number of non-deflated columns generated
 */
int mor_arnoldi_block(const double *A, const double *R, int n, int m, int k,
                      KrylovBasis *basis, double tol);

/**
 * @brief Lanczos process (symmetric systems)
 *
 * For symmetric A, the block Hessenberg becomes block tridiagonal.
 * This enables significant computational savings: only the last
 * block of basis vectors needs to be stored for orthogonalization.
 *
 * The Lanczos recurrence (block form):
 *   V_{j+1} Beta_{j+1} = A V_j - V_j Alpha_j - V_{j-1} Gamma_{j-1}^T
 *
 * Complexity: O(k * n^2 * m) vs O(k^2 * n * m^2) for Arnoldi.
 */
int mor_lanczos_block(const double *A, const double *R, int n, int m, int k,
                      KrylovBasis *basis, double tol);

/**
 * @brief Two-sided Lanczos (non-symmetric systems)
 *
 * Builds biorthogonal bases: W^T V = I
 * Left basis:  W_k spans K_k(A^T, L)  (L = C^T typically)
 * Right basis: V_k spans K_k(A, R)    (R = B)
 *
 * The reduced model matches 2k moments:
 *   C_r A_r^j B_r = C A^j B  for j = 0, ..., 2k-1
 *
 * Risk: Serious breakdown if w_j^T v_j = 0 (look-ahead required).
 */
int mor_lanczos_twosided(const double *A, const double *R, const double *L,
                         int n, int m, int p, int k,
                         double *V, double *W, double *T, double tol);

/* ===================================================================
 * L3: Rational Krylov Methods
 * =================================================================== */

/**
 * @brief Rational Krylov subspace
 *
 * K_k(A, R, sigma) = colspan{ (sigma_1 I - A)^{-1} R,
 *                              (sigma_2 I - A)^{-1} R, ... }
 *
 * Each shift sigma_j targets moment matching at a specific
 * frequency point. Rational Krylov generalizes standard Krylov
 * (which corresponds to sigma = infinity, i.e., expansion at s = infinity).
 *
 * The rational Arnoldi algorithm:
 *   v_1 = (sigma_1 I - A)^{-1} R / ||.||
 *   for j = 1, ..., k-1:
 *     w = (sigma_{j+1} I - A)^{-1} v_j
 *     Orthogonalize w against v_1, ..., v_j
 *     v_{j+1} = w / ||w||
 *   end
 */
int mor_rational_arnoldi(const double *A, const double *R,
                         const double *shifts, int n, int m, int k,
                         KrylovBasis *basis, double tol);

/**
 * @brief Iterative Rational Krylov Algorithm (IRKA)
 *
 * IRKA (Gugercin, Antoulas, Beattie 2008) is an H-2 optimal
 * reduction method. It iteratively updates the interpolation
 * points (shifts) to be the mirror images of the reduced model's
 * eigenvalues, converging to a local H-2 optimum.
 *
 * Algorithm:
 *   1. Choose initial shifts {sigma_j}
 *   2. Build V, W via rational Krylov with shifts
 *   3. Form A_r = W^T A V, compute eig(A_r) = {lambda_i}
 *   4. Update shifts: sigma_j = -lambda_j (mirror images for H-2 optimality)
 *   5. Repeat until convergence
 *
 * @param sys   Original system
 * @param r     Reduced order
 * @param res   Output: reduction result
 * @param max_iter  Maximum IRKA iterations
 * @param tol   Convergence tolerance on shift changes
 * @return      0 on success
 */
int mor_irka(const LTISystem *sys, int r, ReductionResult *res,
             int max_iter, double tol);

/* ===================================================================
 * L4: Moment Matching Theorem
 * =================================================================== */

/**
 * @brief Verify moment matching property
 *
 * The reduced model matches the first 2k moments of the original system:
 *   C_r A_r^j B_r = C A^j B   for j = 0, 1, ..., 2k-1
 *
 * where the moments are the negative Markov parameters:
 *   m_j = C A^{-(j+1)} B   (expansion around s = infinity)
 *
 * @param sys      Original system
 * @param reduced  Reduced system
 * @param k        Number of Krylov steps
 * @param tol      Comparison tolerance
 * @return         Number of moments matched within tolerance
 */
int mor_verify_moment_matching(const LTISystem *sys,
                               const LTISystem *reduced, int k, double tol);

/**
 * @brief Pade approximation via Krylov
 *
 * The reduced transfer function G_r(s) is a Pade approximant of G(s):
 * the Taylor series expansions around the expansion point match up to
 * order 2k (2k moments matched).
 */
typedef struct {
    int order;          /**< Approximation order                    */
    double *num;        /**< Numerator coefficients (order+1)       */
    double *den;        /**< Denominator coefficients (order+1)     */
    double expansion_pt;/**< Expansion point s0                      */
} PadeApproximant;

int mor_pade_via_krylov(const LTISystem *sys, int k, double s0,
                        PadeApproximant *pade);

/* ===================================================================
 * L5: Projection-based Reduction
 * =================================================================== */

/**
 * @brief Petrov-Galerkin projection
 *
 * Given projection matrices V (n x r) and W (n x r) with W^T V = I:
 *   A_r = W^T A V,  B_r = W^T B,  C_r = C V,  D_r = D
 *
 * This is the most general form of projection-based MOR.
 * - Galerkin: W = V (orthogonal projection)
 * - Petrov-Galerkin: W != V (oblique projection)
 */
int mor_petrov_galerkin(const LTISystem *sys,
                        const double *V, const double *W,
                        int n, int r, LTISystem *reduced);

/**
 * @brief One-sided Arnoldi model reduction
 *
 * Builds V = K_k(A, B) via Arnoldi, sets W = V.
 * Matches first k moments (Galerkin projection).
 */
int mor_arnoldi_reduction(const LTISystem *sys, int k, ReductionResult *res);

/**
 * @brief Two-sided Arnoldi model reduction
 *
 * Builds V from K_k(A, B) and W from K_k(A^T, C^T).
 * Matches first 2k moments (Petrov-Galerkin projection).
 */
int mor_arnoldi_twosided_reduction(const LTISystem *sys, int k,
                                    ReductionResult *res);

/** Free a Krylov basis structure */
void mor_krylov_basis_free(KrylovBasis *basis);

#ifdef __cplusplus
}
#endif

#endif /* MOR_KRYLOV_H */
