/**
 * @file controllability.h
 * @brief Controllability analysis for LTI state-space systems
 *
 * A system (A,B) is controllable if for any initial state x0 and
 * any final state xf, there exists an input u(t) that transfers
 * the state from x0 to xf in finite time.
 *
 * Kalman Rank Condition (1960):
 *   (A,B) is controllable iff rank(C) = n, where
 *   C = [B  AB  A^2B  ...  A^(n-1)B]  is the controllability matrix.
 *
 * PBH (Popov-Belevitch-Hautus) test:
 *   (A,B) controllable iff rank([λI-A  B]) = n for all eigenvalues λ of A.
 *
 * Controllability Gramian (continuous-time):
 *   W_c(t) = ∫_0^t e^{Aτ} B B^T e^{A^Tτ} dτ
 *   W_c = lim_{t→∞} W_c(t) solves A W_c + W_c A^T + B B^T = 0
 *
 * Reference: Kalman, "On the general theory of control systems" (1960)
 * Reference: Kailath, "Linear Systems" (1980), Chapter 2.4
 *
 * Course alignment:
 *   MIT 6.241 - Dynamic Systems and Control (controllability, PBH)
 *   Stanford ENGR 205 - Introduction to Control Design (Gramians)
 *   Cambridge 4F2 - Control Systems (Kalman rank condition)
 *   ETH 227-0216 - Control Systems II (stabilizability)
 */

#ifndef MINI_MINIMAL_REALIZATION_CONTROLLABILITY_H
#define MINI_MINIMAL_REALIZATION_CONTROLLABILITY_H

#include "state_space.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * Controllability matrix
 * ------------------------------------------------------------------------- */

/**
 * Build the controllability matrix C = [B AB A^2B ... A^(n-1)B].
 * C has dimensions (n × n*m). Caller must allocate C with these dimensions.
 *
 * Thm (Kalman 1960): rank(C) = n iff (A,B) is completely controllable.
 *
 * @param A system matrix (n×n)
 * @param B input matrix (n×m)
 * @param C output controllability matrix (n × n*m), pre-allocated
 * @return 0 on success
 */
int controllability_matrix(const matrix_t *A, const matrix_t *B, matrix_t *C);

/**
 * Check controllability via Kalman rank condition.
 * Complexity: O(n^3 * m) for matrix building, O(n^3) for rank.
 *
 * @return 1 if controllable, 0 if not
 */
int is_controllable(const matrix_t *A, const matrix_t *B, double tol);

/**
 * Check controllability via PBH (Popov-Belevitch-Hautus) eigenvector test.
 * (A,B) is controllable iff rank([λI - A, B]) = n for all eigenvalues λ.
 *
 * This implementation checks each eigenvalue directly.
 * @return 1 if controllable, 0 if not
 */
int is_controllable_pbh(const matrix_t *A, const matrix_t *B, double tol);

/**
 * Compute the controllability staircase form (Luenberger, 1967).
 * Identifies controllable and uncontrollable subspaces via repeated
 * orthogonalization of the controllability matrix columns.
 *
 * Returns the dimension of the controllable subspace n_c ≤ n.
 *
 * @param A system matrix (n×n), modified in-place to staircase form
 * @param B input matrix (n×m), modified in-place
 * @return dimension of controllable subspace
 */
size_t controllable_subspace_dim(const matrix_t *A, const matrix_t *B, double tol);

/* ---------------------------------------------------------------------------
 * Controllability Gramian
 * ------------------------------------------------------------------------- */

/**
 * Compute the infinite-horizon controllability Gramian W_c by solving
 * the Lyapunov equation: A W_c + W_c A^T + B B^T = 0.
 *
 * For a stable A, W_c is the unique solution.
 * W_c quantifies the minimum control energy to reach a state.
 *
 * @param A stable system matrix (n×n)
 * @param B input matrix (n×m)
 * @param Wc output Gramian (n×n), pre-allocated
 * @return 0 on success, -1 if A is not Hurwitz
 */
int controllability_gramian(const matrix_t *A, const matrix_t *B, matrix_t *Wc);

/**
 * Compute the finite-horizon controllability Gramian:
 *   W_c(T) = ∫_0^T e^{Aτ} B B^T e^{A^Tτ} dτ
 *
 * Uses numerical quadrature (Simpson's rule) on the matrix exponential.
 *
 * @param A system matrix (n×n)
 * @param B input matrix (n×m)
 * @param T time horizon
 * @param n_steps number of integration steps (>0, even recommended)
 * @param Wc output Gramian (n×n), pre-allocated
 * @return 0 on success
 */
int controllability_gramian_finite(const matrix_t *A, const matrix_t *B,
                                    double T, size_t n_steps, matrix_t *Wc);

/**
 * Compute minimum energy to steer from x0 (at t=0) to xf (at t=T).
 *   energy = (xf - e^{AT} x0)^T W_c(T)^{-1} (xf - e^{AT} x0)
 *
 * @return minimum energy, or INFINITY if unreachable
 */
double min_control_energy(const matrix_t *A, const matrix_t *B,
                          const double *x0, const double *xf,
                          double T, size_t n_steps);

/* ---------------------------------------------------------------------------
 * Controllability indices and canonical forms
 * ------------------------------------------------------------------------- */

/**
 * Compute the controllability indices (Kronecker invariants).
 * For a multi-input system with m inputs, the indices μ_1,...,μ_m
 * satisfy ∑ μ_i = n_c (the controllable subspace dimension).
 *
 * These indices determine the dimensions of the controller canonical form.
 *
 * @param A system matrix (n×n)
 * @param B input matrix (n×m)
 * @param indices output array of length m
 * @return sum of indices (controllable dimension)
 */
size_t controllability_indices(const matrix_t *A, const matrix_t *B,
                                size_t *indices);

/**
 * Transform a controllable SISO system to controller canonical form:
 *   A_c = T A T^{-1}, B_c = T B, C_c = C T^{-1}
 * where (A_c, B_c) has the structure:
 *   A_c = companion form with characteristic polynomial coeffs in last row
 *   B_c = [0, ..., 0, 1]^T
 *
 * @return 0 on success, -1 if not controllable
 */
int to_controller_canonical(const ss_model_t *sys, ss_model_t *canonical);

/* ---------------------------------------------------------------------------
 * Stabilizability
 * ------------------------------------------------------------------------- */

/**
 * Check if (A,B) is stabilizable: all uncontrollable eigenvalues have
 * negative real parts (continuous-time) or magnitude < 1 (discrete-time).
 *
 * A system is stabilizable iff there exists K such that A-BK is stable.
 *
 * @return 1 if stabilizable, 0 if not
 */
int is_stabilizable(const matrix_t *A, const matrix_t *B, double tol,
                    size_t max_iter);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_CONTROLLABILITY_H */
