/**
 * @file hankel_realization.h
 * @brief Ho-Kalman algorithm for state-space realization from Markov parameters
 *
 * The Ho-Kalman algorithm (1966) constructs a minimal state-space
 * realization from the impulse response (Markov parameters) of an
 * LTI system.
 *
 * Given Markov parameters h_k = C A^{k-1} B for k = 1,2,...,2N:
 *
 *  1. Form the Hankel matrix H_{ij} = h_{i+j-1}
 *  2. Factor H = O * C (observability × controllability)
 *  3. Extract (A,B,C,D) from the factor matrices
 *
 * This algorithm is fundamental to system identification and
 * is also known as Kung's algorithm when combined with SVD for
 * noise reduction.
 *
 * Theorem (Ho-Kalman, 1966): A sequence {h_k} has a finite-dimensional
 * state-space realization iff the Hankel matrix has finite rank.
 * The minimal order equals rank(H).
 *
 * Reference: Ho & Kalman, "Effective construction of linear
 *            state-variable models from input/output functions" (1966)
 * Reference: Kung, "A new identification and model reduction algorithm
 *            via singular value decompositions" (1978)
 * Reference: Antoulas, "Approximation of Large-Scale Dynamical
 *            Systems" (2005), Chapter 7
 *
 * Course alignment:
 *   MIT 6.241 - Realization theory (Ho-Kalman)
 *   Stanford AA203 - System identification
 *   ETH 227-0216 - Subspace methods
 *   Cambridge 4F2 - Realization from I/O data
 */

#ifndef MINI_MINIMAL_REALIZATION_HANKEL_REALIZATION_H
#define MINI_MINIMAL_REALIZATION_HANKEL_REALIZATION_H

#include "state_space.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * Hankel matrix
 * ------------------------------------------------------------------------- */

/**
 * Build a Hankel matrix from a sequence of Markov parameters.
 *
 * H(i,j) = markov[i+j]  for i = 0..n_rows-1, j = 0..n_cols-1
 *
 * The Hankel matrix is the product of the observability and
 * controllability matrices: H = O * C.
 *
 * @param markov array of Markov parameters (length >= n_rows + n_cols - 1)
 * @param n_rows number of block-rows
 * @param n_cols number of block-columns
 * @param H output Hankel matrix (n_rows × n_cols), pre-allocated
 * @return 0 on success
 */
int hankel_build(const double *markov, size_t n_rows, size_t n_cols,
                 matrix_t *H);

/**
 * Build a block-Hankel matrix for MIMO systems.
 * Each Markov parameter is a p×m matrix.
 *
 * @param markov array of Markov parameter matrices (length >= n_rows+n_cols-1)
 * @param n_rows number of block-rows
 * @param n_cols number of block-columns
 * @param p output dimension
 * @param m input dimension
 * @param H output block-Hankel (p*n_rows × m*n_cols)
 * @return 0 on success
 */
int hankel_build_mimo(const matrix_t *markov, size_t n_rows, size_t n_cols,
                       size_t p, size_t m, matrix_t *H);

/* ---------------------------------------------------------------------------
 * Ho-Kalman algorithm
 * ------------------------------------------------------------------------- */

/**
 * Result of the Ho-Kalman realization algorithm.
 */
typedef struct {
    ss_model_t sys;         /* Realized state-space model */
    size_t     order;       /* Realization order */
    matrix_t   H;           /* Hankel matrix used */
    size_t     hankel_rows; /* Hankel matrix block-rows */
    size_t     hankel_cols; /* Hankel matrix block-columns */
} hokalman_result_t;

/**
 * Ho-Kalman algorithm: construct a minimal realization from Markov
 * parameters (SISO case).
 *
 * Algorithm steps:
 *  1. Build Hankel matrix from Markov parameters.
 *  2. Perform rank-revealing factorization via SVD or RRQR.
 *     For SISO: use submatrices H₁₁ and H₂₁.
 *  3. Extract (A,B,C,D) from factors.
 *
 * Requires 2N Markov parameters to realize a system of order N.
 * The algorithm determines the order automatically from the rank
 * of the Hankel matrix.
 *
 * @param markov Markov parameters h₁, h₂, ... (length 2*max_order)
 * @param max_order maximum expected order
 * @param tol rank determination tolerance
 * @param result output realization result (allocated by caller via
 *               hokalman_result_alloc)
 * @return 0 on success
 */
int hokalman_siso(const double *markov, size_t max_order, double tol,
                  hokalman_result_t *result);

/**
 * Ho-Kalman for MIMO systems using block-Hankel matrices.
 *
 * @param markov array of Markov parameter matrices (p×m), length 2*max_order
 * @param max_order maximum expected order per block
 * @param p output dimension, m input dimension
 * @param tol rank tolerance
 * @param result output
 * @return 0 on success
 */
int hokalman_mimo(const matrix_t *markov, size_t max_order,
                  size_t p, size_t m, double tol,
                  hokalman_result_t *result);

/**
 * Allocate a hokalman_result_t for an order n, m inputs, p outputs.
 */
hokalman_result_t hokalman_result_alloc(size_t n, size_t m, size_t p);

/**
 * Free hokalman result.
 */
void hokalman_result_free(hokalman_result_t *res);

/* ---------------------------------------------------------------------------
 * Markov parameter extraction
 * ------------------------------------------------------------------------- */

/**
 * Compute the first K Markov parameters of a state-space system.
 * h_k = D if k=0, else C A^{k-1} B.
 *
 * @param sys state-space model
 * @param K number of Markov parameters to compute
 * @param markov output array of length K (each p×m for MIMO, flat for SISO)
 * @return 0 on success
 */
int markov_parameters(const ss_model_t *sys, size_t K, double *markov);

/**
 * Compute Markov parameters for MIMO systems.
 * @param markov output array of matrices (length K)
 * @return 0 on success
 */
int markov_parameters_mimo(const ss_model_t *sys, size_t K, matrix_t *markov);

/* ---------------------------------------------------------------------------
 * Eigensystem Realization Algorithm (ERA)
 * ------------------------------------------------------------------------- */

/**
 * ERA (Juang & Pappa, 1985): a Ho-Kalman variant using SVD for
 * robust realization from noisy impulse response data.
 *
 * Algorithm:
 *  1. Build Hankel matrices H(0) and H(1).
 *  2. SVD: H(0) = U Σ V^T.
 *  3. Truncate to desired order r: U_r, Σ_r, V_r.
 *  4. Compute: A = Σ_r^{-1/2} U_r^T H(1) V_r Σ_r^{-1/2}
 *              B = Σ_r^{1/2} V_r^T E_m
 *              C = E_p^T U_r Σ_r^{1/2}
 *
 * where E_m extracts the first m columns, E_p extracts the first p rows.
 *
 * This is the workhorse algorithm for system identification from
 * impulse response data with noise.
 *
 * @param markov Markov parameters (flat, SISO)
 * @param n_mp number of Markov parameters
 * @param order desired realization order
 * @param result output
 * @return 0 on success
 */
int era_siso(const double *markov, size_t n_mp, size_t order,
             hokalman_result_t *result);

/**
 * ERA for MIMO systems.
 */
int era_mimo(const matrix_t *markov, size_t n_mp, size_t order,
             size_t p, size_t m, hokalman_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_HANKEL_REALIZATION_H */
