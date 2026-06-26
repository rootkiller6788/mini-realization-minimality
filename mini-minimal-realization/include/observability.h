/**
 * @file observability.h
 * @brief Observability analysis for LTI state-space systems
 *
 * A system (A,C) is observable if the initial state x(0) can be uniquely
 * determined from knowledge of u(t) and y(t) over a finite interval [0,T].
 *
 * Kalman Rank Condition (dual to controllability):
 *   (A,C) observable iff rank(O) = n, where
 *   O = [C; CA; CA^2; ...; CA^(n-1)]  is the observability matrix.
 *
 * PBH test:
 *   (A,C) observable iff rank([λI-A; C]) = n for all eigenvalues λ of A.
 *
 * Observability Gramian (continuous-time):
 *   W_o = ∫_0^∞ e^{A^Tτ} C^T C e^{Aτ} dτ
 *   solves A^T W_o + W_o A + C^T C = 0
 *
 * Reference: Kalman, "Mathematical description of linear dynamical
 *            systems" (1963)
 * Reference: Chen, "Linear System Theory and Design" (1999), Chapter 4
 *
 * Course alignment:
 *   MIT 6.241 - Observability, duality with controllability
 *   Stanford ENGR 205 - Luenberger observer design
 *   ETH 227-0216 - Detectability and output feedback
 *   Caltech CDS 110b - Kalman filtering foundations
 */

#ifndef MINI_MINIMAL_REALIZATION_OBSERVABILITY_H
#define MINI_MINIMAL_REALIZATION_OBSERVABILITY_H

#include "state_space.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * Observability matrix
 * ------------------------------------------------------------------------- */

/**
 * Build the observability matrix O = [C; CA; CA^2; ...; CA^(n-1)].
 * O has dimensions (n*p × n). Caller must allocate O with these dimensions.
 *
 * Thm (Kalman 1963): rank(O) = n iff (A,C) is completely observable.
 *
 * @param A system matrix (n×n)
 * @param C output matrix (p×n)
 * @param O output observability matrix (n*p × n), pre-allocated
 * @return 0 on success
 */
int observability_matrix(const matrix_t *A, const matrix_t *C, matrix_t *O);

/**
 * Check observability via Kalman rank condition.
 * @return 1 if observable, 0 if not
 */
int is_observable(const matrix_t *A, const matrix_t *C, double tol);

/**
 * Check observability via PBH eigenvector test.
 * @return 1 if observable, 0 if not
 */
int is_observable_pbh(const matrix_t *A, const matrix_t *C, double tol);

/**
 * Compute the dimension of the observable subspace via staircase reduction.
 */
size_t observable_subspace_dim(const matrix_t *A, const matrix_t *C, double tol);

/* ---------------------------------------------------------------------------
 * Observability Gramian
 * ------------------------------------------------------------------------- */

/**
 * Compute the infinite-horizon observability Gramian W_o by solving
 * the Lyapunov equation: A^T W_o + W_o A + C^T C = 0.
 *
 * For a stable A, W_o is the unique solution.
 * W_o quantifies the output energy from an initial state.
 *
 * @param A stable system matrix (n×n)
 * @param C output matrix (p×n)
 * @param Wo output Gramian (n×n), pre-allocated
 * @return 0 on success, -1 if A is not Hurwitz
 */
int observability_gramian(const matrix_t *A, const matrix_t *C, matrix_t *Wo);

/**
 * Compute the finite-horizon observability Gramian:
 *   W_o(T) = ∫_0^T e^{A^Tτ} C^T C e^{Aτ} dτ
 * @return 0 on success
 */
int observability_gramian_finite(const matrix_t *A, const matrix_t *C,
                                  double T, size_t n_steps, matrix_t *Wo);

/**
 * Recover the initial state x(0) from output measurements y(t) and
 * input u(t) over [0,T], using the observability Gramian.
 *
 * @return 0 on success, -1 if not observable
 */
int state_reconstruct(const ss_model_t *sys, const double *y, const double *u,
                       double T, size_t n_steps, double *x0_est);

/* ---------------------------------------------------------------------------
 * Observability indices and canonical forms
 * ------------------------------------------------------------------------- */

/**
 * Compute the observability indices for a multi-output system.
 * @param indices output array of length p
 * @return sum of indices (observable dimension)
 */
size_t observability_indices(const matrix_t *A, const matrix_t *C,
                              size_t *indices);

/**
 * Transform a SISO observable system to observer canonical form.
 * @return 0 on success, -1 if not observable
 */
int to_observer_canonical(const ss_model_t *sys, ss_model_t *canonical);

/* ---------------------------------------------------------------------------
 * Detectability
 * ------------------------------------------------------------------------- */

/**
 * Check if (A,C) is detectable: all unobservable eigenvalues are stable.
 * A system is detectable iff there exists L such that A-LC is stable.
 * @return 1 if detectable, 0 if not
 */
int is_detectable(const matrix_t *A, const matrix_t *C, double tol,
                  size_t max_iter);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_OBSERVABILITY_H */
