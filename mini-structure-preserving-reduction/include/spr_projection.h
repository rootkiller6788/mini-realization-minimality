#ifndef SPR_PROJECTION_H
#define SPR_PROJECTION_H

#include "spr_core.h"

/* ==============================================================
 * spr_projection.h - Projection Methods for Model Reduction
 *
 * General Framework:
 *   Given a full-order system (E, A, B, C, D), choose projection
 *   matrices V (n x r) and W (n x r) with W^T V = I.
 *
 *   Petrov-Galerkin (oblique) projection:
 *     E_r = W^T E V, A_r = W^T A V, B_r = W^T B, C_r = C V, D_r = D
 *
 *   Galerkin (orthogonal) projection: W = V (W^T V = I).
 *
 *   The transfer function of the reduced model:
 *     G_r(s) = C_r (s E_r - A_r)^{-1} B_r + D_r
 *
 * Moment matching property:
 *   If V spans K_r((s0 E - A)^{-1} E, (s0 E - A)^{-1} B) and
 *   W spans K_r((s0 E - A)^{-T} E^T, (s0 E - A)^{-T} C^T),
 *   then G_r(s) matches the first r moments of G(s) at s = s0.
 *
 * References:
 *   Grimme (1997) Krylov projection methods for model reduction
 *   Freund (2003) Model reduction methods based on Krylov subspaces
 *   Gugercin, Antoulas, Beattie (2008) H2 model reduction for
 *     large-scale linear dynamical systems
 * ============================================================== */

/* --- Projection Method Types --- */
typedef enum {
    SPR_PROJ_GALERKIN        = 0,  /* W = V, orthogonal projection */
    SPR_PROJ_PETROV_GALERKIN = 1,  /* W != V, oblique projection */
    SPR_PROJ_MOMENT_MATCH    = 2,  /* Krylov subspace moment matching */
    SPR_PROJ_TANGENTIAL      = 3,  /* Tangential interpolation */
    SPR_PROJ_POD             = 4,  /* Proper Orthogonal Decomposition */
    SPR_PROJ_BALANCED        = 5,  /* Balanced truncation projection */
    SPR_PROJ_MODAL           = 6   /* Modal truncation (dominant eigenmodes) */
} SPR_ProjectionType;

/* --- L5: Projection Framework and Algorithms --- */

/* General Petrov-Galerkin projection:
 *   E_r = W^T E V, A_r = W^T A V, B_r = W^T B, C_r = C V
 *   Works for ANY V, W pair with W^T V nonsingular.
 *   The biorthogonalization step ensures W^T V = I.
 *   O(n^2 * r) complexity. */
SPR_ReducedModel* spr_projection_reduce(const SPR_System *sys,
                                         const SPR_Matrix *V,
                                         const SPR_Matrix *W,
                                         int r);

/* Galerkin projection (W = V):
 *   E_r = V^T E V, A_r = V^T A V, B_r = V^T B, C_r = C V
 *   Requires V^T V = I (orthonormal basis).
 *   Simple and preserves symmetry if A is symmetric. */
SPR_ReducedModel* spr_projection_galerkin(const SPR_System *sys,
                                           const SPR_Matrix *V, int r);

/* Krylov Subspace Projection (One-Sided Arnoldi):
 *   Builds V = orthonormal basis of K_r(A^{-1}, A^{-1} B) for s0 = 0
 *   or K_r((s0 I - A)^{-1}, (s0 I - A)^{-1} B) for general s0.
 *   One-sided Arnoldi: W = V (Galerkin). Matches r moments.
 *   O(r * n^2) complexity.
 *   Reference: Grimme (1997), Freund (2003) */
SPR_ReducedModel* spr_projection_arnoldi(const SPR_System *sys, int r,
                                          double s0);

/* Two-Sided Lanczos (Non-symmetric Lanczos / PVL):
 *   Builds V = basis of right Krylov subspace,
 *   W = basis of left Krylov subspace with W^T V = I (biorthonormal).
 *   Matches 2r moments (r from each side).
 *   O(r * n^2) but may break down (look-ahead Lanczos).
 *   Reference: Feldmann & Freund (1995) Pade via Lanczos */
SPR_ReducedModel* spr_projection_lanczos(const SPR_System *sys, int r,
                                          double s0);

/* Iterative Rational Krylov Algorithm (IRKA):
 *   Iteratively selects optimal interpolation points s_i to minimize
 *   the H2 error ||G - G_r||_{H2}.
 *   The optimality conditions (Meier & Luenberger, 1967):
 *     G(-s_i) = G_r(-s_i) and G'(-s_i) = G_r'(-s_i)
 *   at the mirror images of the reduced poles.
 *   IRKA converges to a local minimum of the H2 error.
 *   O(k * r * n^2) where k = number of iterations.
 *   Reference: Gugercin, Antoulas, Beattie (2008) */
SPR_ReducedModel* spr_projection_irka(const SPR_System *sys, int r,
                                       int max_iter, double tol);

/* Proper Orthogonal Decomposition (POD):
 *   1. Collect state/time snapshots X = [x(t1), x(t2), ..., x(tN)]
 *   2. Compute SVD of X = U S V^T
 *   3. V = first r columns of U (dominant POD modes)
 *   4. Apply Galerkin projection
 *   O(N * n^2 + n^3) for snapshot SVD.
 *   Data-driven: no need for A, B, C matrices (can use black-box).
 *   Reference: Sirovich (1987), Berkooz, Holmes, Lumley (1993) */
SPR_ReducedModel* spr_projection_pod(const SPR_System *sys,
                                      const SPR_Matrix *snapshots,
                                      int r);

/* Modal Truncation:
 *   Retains the r dominant eigenvalues (largest real part magnitude).
 *   Uses the eigen-basis: A V = V Lambda.
 *   The reduced model A_r = Lambda_r (diagonal), B_r = V_r^{-1} B.
 *   O(n^3) for full eigen-decomposition.
 *   Preserves eigenvalues, but NOT necessarily stability. */
SPR_ReducedModel* spr_projection_modal(const SPR_System *sys, int r);

/* Balanced Truncation (standard, structure-agnostic):
 *   1. Solve Lyapunov for Gramians: A P + P A^T + B B^T = 0,
 *                                   A^T Q + Q A + C^T C = 0
 *   2. Cholesky: P = L_c L_c^T, Q = L_o L_o^T
 *   3. SVD: L_o^T L_c = U S V^T
 *   4. Compute balanced basis V = L_c V1 S1^{-1/2}, W = L_o U1 S1^{-1/2}
 *   5. Truncate to r
 *   Error bound: ||G - G_r||_inf <= 2 sum_{i=r+1}^{n} sigma_i
 *   Reference: Moore (1981), Glover (1984) */
SPR_ReducedModel* spr_projection_balanced_truncation(const SPR_System *sys,
                                                      int r);

/* --- L6: Error Analysis and Bounds --- */

/* H-infinity error bound for balanced truncation:
 *   ||G - G_r||_inf <= 2 * (sigma_{r+1} + ... + sigma_n)
 *   where sigma_i are Hankel singular values.
 *   This bound is tight for SISO systems.
 *   Reference: Enns (1984), Glover (1984) */
double spr_error_bound_balanced(const SPR_GramianPair *gp, int r);

/* H2 error for IRKA optimal point:
 *   ||G - G_r||_{H2}^2 = sum of squared Hankel singular values
 *   of the error system.
 *   Reference: Gugercin et al. (2008) */
double spr_error_h2_estimate(const SPR_System *sys,
                              const SPR_ReducedModel *rom);

/* Frequency response error at a specific frequency:
 *   |G(j omega) - G_r(j omega)| */
void spr_error_freq_response(const SPR_System *sys,
                              const SPR_ReducedModel *rom,
                              double omega,
                              double *err_mag, double *err_phase);

/* --- Projection utility functions --- */
SPR_Matrix* spr_arnoldi_basis(const SPR_Matrix *A, const SPR_Matrix *B,
                               int r);
SPR_Matrix* spr_lanczos_basis(const SPR_Matrix *A, const SPR_Matrix *B,
                               const SPR_Matrix *C, int r);
void        spr_gram_schmidt(SPR_Matrix *V);
void        spr_biorthogonalize(SPR_Matrix *V, SPR_Matrix *W);

#endif /* SPR_PROJECTION_H */
