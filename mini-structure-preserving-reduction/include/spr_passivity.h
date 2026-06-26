#ifndef SPR_PASSIVITY_H
#define SPR_PASSIVITY_H

#include "spr_core.h"

/* ==============================================================
 * spr_passivity.h - Passivity-Preserving Model Reduction
 *
 * A system is passive if it does not generate energy. Formally,
 * there exists a storage function S(x) >= 0 such that:
 *   S(x(t)) - S(x(0)) <= integral_0^t y^T(s) u(s) ds
 *
 * For linear systems, passivity is equivalent to positive realness:
 *   G(s) is positive real if:
 *     (i)  G(s) analytic in Re(s) > 0
 *     (ii) G(s) + G(s)^H >= 0 for all Re(s) > 0
 *
 * The KYP (Kalman-Yakubovich-Popov) Lemma characterizes passivity:
 *   System (A,B,C,D) is passive iff there exists P=P^T>0 such that
 *     [A^T P + P A   P B - C^T ]
 *     [B^T P - C    -(D + D^T)] <= 0
 *
 * Structure-Preserving Problem:
 *   Given a passive system G(s), find a reduced-order model G_r(s)
 *   of order r such that G_r(s) is also passive.
 *   Standard balanced truncation does NOT preserve passivity!
 *
 * Solution: Positive-Real Balanced Truncation (PRBT):
 *   Uses the positive-real Gramians (Lur'e equations) instead of
 *   the standard controllability/observability Gramians.
 *
 * References:
 *   Phillips, Daniel, Silveira (2003) Guaranteed passive balancing
 *     transformations for model order reduction
 *   Antoulas (2005) A new result on passivity preserving model reduction
 *   Sorensen (2005) Passivity preserving model reduction via interpolation
 *   Reis & Stykel (2010) Positive real and bounded real balancing
 * ============================================================== */

/* --- L4: KYP Lemma Verification --- */

/* Solves the KYP (Kalman-Yakubovich-Popov) Linear Matrix Inequality.
 * Returns the storage function matrix P (if it exists).
 * The KYP LMI: [A^T P + P A, P B - C^T; B^T P - C, -(D+D^T)] <= 0
 * O(n^3). Returns P if passive, NULL otherwise. */
SPR_Matrix* spr_kyp_solve(const SPR_System *sys);

/* Checks if a linear system is passive (positive real).
 * Uses the KYP lemma via numerical solution of the LMI.
 * Also checks: all eigenvalues of A have negative real part,
 * D + D^T >= 0, and the KYP LMI is feasible. */
bool spr_system_is_passive_full(const SPR_System *sys, double tol);

/* --- L5: Passivity-Preserving Reduction Algorithms --- */

/* Positive-Real Balanced Truncation (PRBT):
 *   1. Solve the positive-real Lur'e equations:
 *      A X + X A^T + (B - X C^T) (D + D^T)^{-1} (B - X C^T)^T = 0
 *      A^T Y + Y A + (C^T - Y B) (D + D^T)^{-1} (C^T - Y B)^T = 0
 *      where D + D^T > 0 (strictly passive case).
 *   2. Compute Cholesky: X = L_x L_x^T, Y = L_y L_y^T
 *   3. SVD: L_y^T L_x = U S V^T
 *   4. Construct balancing transformation
 *   5. Truncate to order r
 *   O(n^3). The reduced model is GUARANTEED passive!
 *   Reference: Phillips et al. (2003), Antoulas (2005)
 *
 * L4 Theorem (Passivity Preservation of PRBT):
 *   If the original system is passive (positive real) and minimal,
 *   then the reduced system produced by PRBT is also passive. */
SPR_ReducedModel* spr_prbt_reduce(const SPR_System *sys, int r);

/* Spectral Zero-Based Interpolatory Passivity-Preserving Reduction:
 *   Matches the transfer function at the spectral zeros of the system.
 *   Spectral zeros: s such that Phi(s) = G(s) + G^T(-s) = 0.
 *   Interpolation at spectral zeros ensures passivity preservation.
 *   Uses iterative rational Krylov algorithm (IRKA) with passivity.
 *   O(r * n^2) per iteration.
 *   Reference: Sorensen (2005), Gugercin & Antoulas (2004) */
SPR_ReducedModel* spr_passivity_irka_reduce(const SPR_System *sys, int r,
                                              int max_iter);

/* Passivity-Preserving POD:
 *   1. Simulate original system to generate state snapshots
 *   2. Compute POD basis from snapshots
 *   3. Apply passivity-enforcing projection:
 *      Instead of V^T A V, use modified projection that ensures
 *      the reduced KYP LMI is satisfied.
 *   Reference: Rewienski & White (2003) */
SPR_ReducedModel* spr_passivity_pod_reduce(const SPR_System *sys,
                                            const SPR_Matrix *snapshots,
                                            int r);

/* Bounded-Real Balanced Truncation (BRBT):
 *   For systems with H_inf norm <= gamma.
 *   Uses bounded-real Gramians instead of standard Gramians.
 *   Preserves the bounded-real property (||G_r||_inf <= gamma).
 *   Important for robust control applications.
 *   Reference: Opdenacker & Jonckheere (1988) */
SPR_ReducedModel* spr_brbt_reduce(const SPR_System *sys, int r,
                                   double gamma);

/* --- L6: Passivity Verification and Error Analysis --- */

/* Check if a reduced model has preserved passivity */
bool spr_reduced_is_passive(const SPR_ReducedModel *rom, double tol);

/* Compute the passivity margin:
 *   margin = min_{omega} lambda_min(G(j omega) + G^H(j omega))
 *   If margin >= 0, the system is passive.
 *   If margin < 0, it is NOT passive (energy-generating). */
double spr_passivity_margin(const SPR_System *sys, int n_freq,
                             double w_min, double w_max);

/* Check KYP LMI feasibility (small-size systems, n <= 10) */
bool spr_kyp_feasibility_check(const SPR_Matrix *A, const SPR_Matrix *B,
                                const SPR_Matrix *C, const SPR_Matrix *D,
                                double tol);

#endif /* SPR_PASSIVITY_H */
