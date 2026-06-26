#ifndef SPR_PORT_HAMILTONIAN_H
#define SPR_PORT_HAMILTONIAN_H

#include "spr_core.h"

/* ==============================================================
 * spr_port_hamiltonian.h - Port-Hamiltonian Structure-Preserving Reduction
 *
 * Port-Hamiltonian (PH) systems unify energy-based modeling:
 *   dx/dt = (J(x) - R(x)) grad H(x) + g(x) u
 *   y     = g(x)^T grad H(x)
 *
 * For linear PH systems with quadratic Hamiltonian H(x) = 1/2 x^T Q x:
 *   dx/dt = (J - R) Q x + B u
 *   y     = B^T Q x
 *
 * where:
 *   J = -J^T  (skew-symmetric, power-preserving interconnection)
 *   R = R^T >= 0 (symmetric pos-semidef, dissipation)
 *   Q = Q^T > 0  (symmetric pos-def, energy matrix)
 *
 * The energy balance: dH/dt = -x^T Q R Q x + y^T u
 *   => Passive with storage function H(x) = 1/2 x^T Q x
 *
 * Structure preservation for PH reduction:
 *   - The reduced J_r must remain skew-symmetric
 *   - The reduced R_r must remain symmetric positive semidefinite
 *   - The reduced Q_r must remain symmetric positive definite
 *   => The reduced system is again a PH system!
 *
 * Structure-preserving projection:
 *   Given V with full column rank, define W = V (V^T Q V)^{-1} V^T Q.
 *   Then the reduced PH system is:
 *     x_r' = (J_r - R_r) Q_r x_r + B_r u
 *     y    = B_r^T Q_r x_r
 *   where J_r = V^T J V, R_r = V^T R V, Q_r = V^T Q V, B_r = V^T B.
 *
 * References:
 *   Polyuga & van der Schaft (2010) Structure preserving model
 *     reduction of port-Hamiltonian systems
 *   van der Schaft & Jeltsema (2014) Port-Hamiltonian Systems Theory
 *   Gugercin, Polyuga, Beattie, van der Schaft (2012) Structure-
 *     preserving tangential interpolation for PH systems
 *   Wolf, Lohmann, Eid, Kotyczka (2010) Passivity and structure
 *     preserving order reduction for PH systems
 * ============================================================== */

/* --- PH System API --- */
SPR_PH_System* spr_ph_create(const char *name, int n, int m);
void           spr_ph_free(SPR_PH_System *ph);
SPR_PH_System* spr_ph_copy(const SPR_PH_System *ph);
void           spr_ph_print(const SPR_PH_System *ph);

/* --- Convert between PH and standard state-space --- */
SPR_System*    spr_ph_to_first_order(const SPR_PH_System *ph);
SPR_PH_System* spr_first_order_to_ph(const SPR_System *sys);

/* --- L4: Fundamental Theorems --- */

/* Theorem (Passivity of PH Systems):
 *   Every linear PH system with Q = Q^T > 0, R = R^T >= 0 is passive.
 *   Proof: dH/dt = y^T u - x^T Q R Q x <= y^T u.
 * This function verifies the passivity inequality numerically. */
bool spr_ph_verify_passivity(const SPR_PH_System *ph, double tol);

/* Theorem (Energy Conservation in Lossless Case):
 *   If R = 0 (no dissipation), then dH/dt = y^T u.
 *   The Hamiltonian is a conserved quantity when u = 0. */
double spr_ph_hamiltonian(const SPR_PH_System *ph, const double *x);

/* --- L5: Structure-Preserving PH Reduction Algorithms --- */

/* PH Structure-Preserving Balanced Truncation:
 *   1. Compute the PH-specific Gramians:
 *      P_ph solves: (J-R)Q P_ph + P_ph Q (J-R)^T + B B^T = 0
 *      Q_ph solves: (J-R)^T Q Q_ph + Q_ph Q (J-R) + Q B B^T Q = 0
 *   2. Transform to "balanced" PH coordinates
 *   3. Truncate states with small Hankel singular values
 *   O(n^3). Preserves J_r = -J_r^T, R_r = R_r^T >= 0, Q_r = Q_r^T > 0.
 *   Reference: Polyuga & van der Schaft (2010) */
SPR_ReducedModel* spr_ph_balanced_truncation(const SPR_PH_System *ph, int r);

/* PH Structure-Preserving Galerkin Projection:
 *   J_r = V^T J V, R_r = V^T R V, Q_r = V^T Q V, B_r = V^T B
 *   The reduced system is guaranteed to be a PH system because:
 *   J_r^T = V^T J^T V = -V^T J V = -J_r  (preserves skew-symmetry)
 *   R_r^T = V^T R^T V = V^T R V = R_r    (preserves symmetry)
 *   R_r >= 0 if original R >= 0          (preserves semidefiniteness)
 *   Q_r > 0 if Q > 0 and V full col rank (preserves positive def) */
SPR_ReducedModel* spr_ph_galerkin_reduce(const SPR_PH_System *ph,
                                          const SPR_Matrix *V, int r);

/* PH Structure-Preserving Moment Matching:
 *   Uses tangential interpolation to match transfer function moments
 *   at specified interpolation points while preserving PH structure.
 *   The basis V is constructed from the Krylov subspace:
 *     K_r((J-R)Q, B)
 *   Reference: Gugercin et al. (2012) */
SPR_ReducedModel* spr_ph_moment_matching(const SPR_PH_System *ph, int r);

/* Symplectic Lanczos for PH systems:
 *   A specialized Lanczos process that preserves the symplectic
 *   structure of the Hamiltonian matrix. Essential for PH systems
 *   as the eigenvalues of (J-R)Q come in pairs {lambda, -lambda}.
 *   Reference: Benner & Fassbender (1997) */
SPR_ReducedModel* spr_ph_symplectic_lanczos(const SPR_PH_System *ph, int r);

/* --- L6: Verification Tools --- */
bool spr_ph_check_structure(const SPR_PH_System *ph, double tol);
bool spr_ph_is_lossless(const SPR_PH_System *ph, double tol);
double spr_ph_compute_energy_balance(const SPR_PH_System *ph,
                                      const double *x, const double *u,
                                      const double *y, double dt);

/* --- Canonical PH system constructors --- */
SPR_PH_System* spr_ph_lc_circuit(const char *name, int n,
                                   double L, double C);
SPR_PH_System* spr_ph_mass_spring(const char *name, int n,
                                    double m, double k, double d);
SPR_PH_System* spr_ph_two_mass_oscillator(const char *name,
                                            double m1, double m2,
                                            double k, double d);

#endif /* SPR_PORT_HAMILTONIAN_H */
