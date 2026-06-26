#ifndef SPR_SYMMETRY_H
#define SPR_SYMMETRY_H

#include "spr_core.h"

/* ==============================================================
 * spr_symmetry.h - Symmetry-Preserving Model Reduction
 *
 * Many physical systems possess symmetry structures:
 *   - Mechanical systems: M = M^T, K = K^T (reciprocity)
 *   - RLC circuits: symmetric admittance matrices
 *   - Discretized PDEs: symmetric stiffness/mass matrices
 *   - Interconnected systems: symmetric coupling
 *
 * Types of symmetry in dynamical systems:
 *   1. State-space symmetry: A = A^T, C = B^T (reciprocal)
 *   2. Skew-symmetry: A = -A^T (Hamiltonian, lossless)
 *   3. Block symmetry: A = [A11, A12; A12^T, A22]
 *   4. Circulant/Topelitz structures
 *   5. Symmetric second-order form: M,D,K all symmetric
 *
 * Structure-Preserving Problem:
 *   Given a symmetric system, find a reduced model that retains
 *   symmetry. Standard Galerkin projection V^T A V preserves
 *   symmetry if A = A^T, since (V^T A V)^T = V^T A^T V = V^T A V.
 *   But balanced truncation does NOT automatically preserve symmetry!
 *
 * Symmetry-preserving balanced truncation uses:
 *   - Symmetric basis construction
 *   - Simultaneous diagonalization of Gramians
 *   - Symmetry-aware truncation
 *
 * References:
 *   Antoulas (2005) Approximation of Large-Scale Dynamical Systems
 *   Benner, Quintana-Orti, Quintana-Orti (2004) Balanced truncation
 *     model reduction of large-scale dense systems on parallel computers
 *   Moore (1981) Principal component analysis in linear systems
 * ============================================================== */

/* --- Symmetry Type Classification --- */
typedef enum {
    SPR_SYM_NONE          = 0,
    SPR_SYM_FULL           = 1,  /* A = A^T */
    SPR_SYM_SKEW           = 2,  /* A = -A^T */
    SPR_SYM_RECIPROCAL     = 3,  /* A = A^T and C = B^T */
    SPR_SYM_BLOCK           = 4,  /* Block-symmetric */
    SPR_SYM_CIRCULANT      = 5,  /* Circulant matrix structure */
    SPR_SYM_PERMUTATION    = 6,  /* Invariant under permutation group */
    SPR_SYM_REFLECTION     = 7,  /* Reflective symmetry */
    SPR_SYM_CENTRO         = 8   /* Centrosymmetric: A[i,j] = A[n-i-1,n-j-1] */
} SPR_SymmetryType;

/* --- L4: Symmetry Preservation Theorems --- */

/* Theorem (Symmetry under Galerkin Projection):
 *   If A = A^T and V has full column rank, then A_r = V^T A V = A_r^T.
 *   If A = -A^T and W = V, then A_r = V^T A V = -A_r^T.
 *   The projected system inherits the symmetry property. */
bool spr_symmetry_preserved_galerkin(const SPR_Matrix *A, const SPR_Matrix *V,
                                      double tol);

/* Theorem (Symmetry under Balanced Truncation):
 *   Standard balanced truncation does NOT preserve symmetry.
 *   Symmetry-preserving balanced truncation requires:
 *     - Simultaneous diagonalization of Gramians with symmetry constraint
 *     - Special basis construction
 *   This function implements symmetry-preserving balanced truncation. */
SPR_ReducedModel* spr_symmetry_balanced_truncation(const SPR_System *sys,
                                                     int r,
                                                     SPR_SymmetryType sym_type);

/* --- L5: Symmetry-Preserving Reduction Algorithms --- */

/* Symmetric Lanczos / Arnoldi:
 *   For symmetric A, the standard Arnoldi reduces to Lanczos.
 *   The Krylov basis V_k is automatically orthogonal (no extra QR).
 *   A_r = V_k^T A V_k is tridiagonal and symmetric.
 *   O(r * n^2 / 2) complexity (half of standard Arnoldi).
 *   Reference: Parlett (1998) The Symmetric Eigenvalue Problem */
SPR_ReducedModel* spr_symmetry_lanczos(const SPR_System *sys, int r);

/* Symmetry-Preserving POD:
 *   When the system has symmetry, POD modes come in symmetric pairs.
 *   This function enforces that the retained modes respect the symmetry.
 *   Uses symmetry-adapted POD basis. */
SPR_ReducedModel* spr_symmetry_pod_reduce(const SPR_System *sys,
                                           const SPR_Matrix *snapshots,
                                           int r, SPR_SymmetryType sym_type);

/* Reciprocal System Reduction:
 *   For reciprocal systems (A = A^T, C = B^T, D = D^T),
 *   the transfer function is symmetric: G(s) = G^T(s).
 *   This function ensures the reduced model is also reciprocal.
 *   Uses the reciprocal transform: choose V such that V^T = W^T implies
 *   reduced reciprocal structure after truncation. */
SPR_ReducedModel* spr_reciprocal_reduce(const SPR_System *sys, int r);

/* Circulant Structure Preserving Reduction:
 *   For systems with circulant A (e.g., ring-coupled oscillators),
 *   the eigenvectors are the Fourier basis.
 *   Reduction picks the dominant Fourier modes.
 *   O(n log n) for the Fourier transform + O(r^3) for the reduced model. */
SPR_ReducedModel* spr_circulant_reduce(const SPR_System *sys, int r);

/* --- L6: Symmetry Detection and Verification --- */
SPR_SymmetryType spr_system_detect_symmetry(const SPR_System *sys, double tol);
bool             spr_circulant_check(const SPR_Matrix *A, double tol);
bool             spr_centrosymmetric_check(const SPR_Matrix *A, double tol);
bool             spr_block_symmetric_check(const SPR_Matrix *A,
                                            int block_size, double tol);

/* Construct symmetric projection basis */
SPR_Matrix* spr_symmetry_basis(const SPR_Matrix *A, int r,
                                SPR_SymmetryType sym_type);

/* Verify that a reduced model preserves symmetry */
bool spr_reduced_symmetry_check(const SPR_ReducedModel *rom,
                                 SPR_SymmetryType expected, double tol);

/* Compute symmetry group generators for the system */
void spr_symmetry_group_generators(const SPR_System *sys,
                                    int *n_generators,
                                    SPR_Matrix ***generators);

#endif /* SPR_SYMMETRY_H */
