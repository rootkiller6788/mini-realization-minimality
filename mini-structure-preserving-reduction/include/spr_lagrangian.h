#ifndef SPR_LAGRANGIAN_H
#define SPR_LAGRANGIAN_H

#include "spr_core.h"

/* ==============================================================
 * spr_lagrangian.h - Lagrangian Structure-Preserving Reduction
 *
 * Second-order dynamical systems derived from Lagrangian mechanics:
 *   d/dt (dL/dq') - dL/dq = F_ext
 *
 * For linear systems with quadratic Lagrangian L = 1/2 q'^T M q' - 1/2 q^T K q:
 *   M q'' + D q' + K q = F u
 *   y = Cq q + Cv q'
 *
 * where M > 0 (mass), D >= 0 (damping), K >= 0 (stiffness).
 *
 * Structure preservation means:
 *   - The reduced system maintains second-order form
 *   - M_r, D_r, K_r inherit definiteness from M, D, K
 *   - Symmetry of M, D, K is preserved
 *
 * Key insight: By choosing the projection V such that
 *   M_r = V^T M V, D_r = V^T D V, K_r = V^T K V,
 * the reduced system automatically inherits:
 *   - Symmetry of M, D, K
 *   - Positive definiteness if V has full column rank
 *   - Stability if the original is stable
 *
 * References:
 *   Meyer & Srinivasan (1996) Balancing and model reduction
 *     for second-order form linear systems
 *   Chahlaoui et al. (2006) Model reduction of second-order systems
 *   Benner et al. (2017) Structure-preserving model reduction
 *     for second-order systems
 * ============================================================== */

/* --- Second-Order System API --- */
SPR_SO_System* spr_so_create(const char *name, int n2, int m, int p);
void           spr_so_free(SPR_SO_System *so);
SPR_SO_System* spr_so_copy(const SPR_SO_System *so);
void           spr_so_print(const SPR_SO_System *so);

/* --- Convert between second-order and first-order (state-space) forms --- */
SPR_System* spr_so_to_first_order(const SPR_SO_System *so);
SPR_SO_System* spr_first_order_to_so(const SPR_System *sys);

/* --- Canonical second-order systems --- */
SPR_SO_System* spr_so_mass_spring_chain(const char *name, int n2,
                                          double m, double d, double k);
SPR_SO_System* spr_so_euler_bernoulli_beam(const char *name, int n_elements,
                                             double L, double EI, double rho_A);
SPR_SO_System* spr_so_building_3dof(const char *name,
                                      const double *m_floor,
                                      const double *k_floor,
                                      const double *d_floor);

/* --- L4: Fundamental Theorem ---
 * Theorem (Structural Invariance under Galerkin Projection):
 *   Let (M, D, K, F) be a second-order system with M=M^T>0, D=D^T>=0, K=K^T>=0.
 *   Let V be any matrix with full column rank.
 *   Then the reduced system (M_r=VT*M*V, D_r=VT*D*V, K_r=VT*K*V, F_r=VT*F)
 *   satisfies M_r=M_r^T>0, D_r=D_r^T>=0, K_r=K_r^T>=0.
 *
 * L4: Theorem (Stability Preservation):
 *   If the original SO system is asymptotically stable and V has full column
 *   rank, then the reduced SO system is also asymptotically stable.
 * --- */

/* --- L5: Structure-Preserving Reduction Algorithms for SO Systems --- */

/* Structure-preserving Galerkin projection:
 *   M_r = V^T M V, D_r = V^T D V, K_r = V^T K V, F_r = V^T F
 *   Cq_r = Cq V, Cv_r = Cv V
 * V can be from: POD modes, moment matching basis, or balanced basis.
 * O(r * n2^2) complexity.
 */
SPR_ReducedModel* spr_so_galerkin_reduce(const SPR_SO_System *so,
                                          const SPR_Matrix *V, int r);

/* Second-Order Balanced Truncation (SOBT):
 *   1. Convert SO to first-order (size 2*n2)
 *   2. Compute Gramians P, Q of first-order system
 *   3. Compute balanced basis from P and Q
 *   4. Truncate to order r
 *   5. Recover second-order form
 * O(n^3) where n = 2*n2. Preserves second-order structure.
 * Reference: Meyer & Srinivasan (1996)
 */
SPR_ReducedModel* spr_so_balanced_truncation(const SPR_SO_System *so, int r);

/* Second-Order Arnoldi (SOAR):
 *   Generates an orthonormal basis V for the second-order Krylov subspace
 *   K_r(-K^{-1}*D, -K^{-1}*M, K^{-1}*F)
 * O(r * n2^2 * m) complexity. Moment matching at s = 0.
 * Reference: Bai & Su (2005) SOAR: A Second-order Arnoldi Method
 */
SPR_ReducedModel* spr_so_arnoldi(const SPR_SO_System *so, int r);

/* Second-Order POD:
 *   Uses Proper Orthogonal Decomposition on snapshot data from the
 *   second-order system. Snapshots can be [q(t_i); q'(t_i)] or just q(t_i).
 *   The resulting basis V preserves second-order structure when using
 *   structure-preserving projection.
 */
SPR_ReducedModel* spr_so_pod_reduce(const SPR_SO_System *so,
                                     const SPR_Matrix *snapshots,
                                     int r);

/* --- L6: Verification Tools --- */
bool spr_so_check_symmetry(const SPR_SO_System *so, double tol);
bool spr_so_check_positivity(const SPR_SO_System *so, double tol);
bool spr_so_is_stable(const SPR_SO_System *so);
double spr_so_natural_frequencies(const SPR_SO_System *so, double *omega,
                                   int max_freq);
double spr_so_rayleigh_quotient(const SPR_SO_System *so, const SPR_Vector *v);
double spr_so_energy(const SPR_SO_System *so, const double *q, const double *qdot);

/* Compute the transfer function G(s) = (Cq + s*Cv) * (s^2*M + s*D + K)^{-1} * F */
void spr_so_transfer_eval(const SPR_SO_System *so, double s_real, double s_imag,
                           double *G_real, double *G_imag);

#endif /* SPR_LAGRANGIAN_H */
