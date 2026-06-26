/**
 * hankel_gramians.h — Controllability and observability Gramians
 *
 * Gramians are fundamental to model reduction. They measure how much
 * "energy" is required to reach a state (controllability Gramian P)
 * and how much "energy" is produced by a state (observability Gramian Q).
 *
 * Discrete-time Lyapunov equations:
 *   A P A^T - P + B B^T = 0   (controllability Gramian)
 *   A^T Q A - Q + C^T C = 0   (observability Gramian)
 *
 * Continuous-time Lyapunov equations:
 *   A P + P A^T + B B^T = 0   (controllability Gramian)
 *   A^T Q + Q A + C^T C = 0   (observability Gramian)
 *
 * The product PQ has eigenvalues = σ_k² (squared Hankel singular values).
 *
 * References:
 *   - Bartels, R.H., Stewart, G.W. (1972). "Solution of the matrix
 *     equation AX + XB = C." Comm. ACM, 15(9), 820-826.
 *   - Hammarling, S.J. (1982). "Numerical solution of the stable,
 *     non-negative definite Lyapunov equation." IMA JNA, 2(3), 303-323.
 *   - Penzl, T. (1998). "A cyclic low-rank Smith method for large
 *     sparse Lyapunov equations." SIMAX, 21(4), 1401-1418.
 *
 * Knowledge Level: L1-L5
 */

#ifndef HANKEL_GRAMIANS_H
#define HANKEL_GRAMIANS_H

#include <stddef.h>

/* ──── Gramian Structure ────────────────────────────────────────────── */

/**
 * gramian_t — A single Gramian (P or Q).
 *
 * Symmetric positive (semi-)definite matrix of size n×n.
 */
typedef struct {
    size_t n;        /* state dimension */
    double *data;    /* n×n symmetric matrix, column-major lower-triangular
                        full n×n storage for easier LAPACK-style access */
} gramian_t;

/**
 * gramian_pair_t — Pair of controllability and observability Gramians.
 */
typedef struct {
    size_t n;
    gramian_t *P;   /* controllability Gramian */
    gramian_t *Q;   /* observability Gramian */
} gramian_pair_t;

/**
 * gramian_prod_t — Product of Gramians and its eigendecomposition.
 *
 * The eigenvalues of PQ are σ_k² (squared Hankel singular values).
 * The eigenvectors relate to balanced basis directions.
 */
typedef struct {
    size_t n;
    double *sigma_sq;    /* eigenvalues of PQ (σ_k²), sorted descending */
    double *eigvec_PQ;   /* eigenvectors of PQ, n×n column-major */
    double *sqrt_P;      /* Cholesky factor or matrix sqrt of P, n×n */
    double *sqrt_Q;      /* Cholesky factor or matrix sqrt of Q, n×n */
} gramian_prod_t;

/* ──── Lifecycle ────────────────────────────────────────────────────── */

gramian_t *gramian_alloc(size_t n);
void gramian_free(gramian_t *G);
gramian_pair_t *gramian_pair_alloc(size_t n);
void gramian_pair_free(gramian_pair_t *gp);
gramian_prod_t *gramian_prod_alloc(size_t n);
void gramian_prod_free(gramian_prod_t *gp);

/* ──── Discrete-Time Lyapunov Solvers ────────────────────────────────── */

/**
 * gramian_solve_lyap_d — Solve discrete Lyapunov: A X A^T - X + W = 0.
 *
 * Uses Bartels-Stewart algorithm:
 *   1. Compute real Schur decomposition A = U T U^T
 *   2. Transform: T Y T^T - Y + U^T W U = 0
 *   3. Solve by back-substitution on quasi-triangular T
 *   4. Recover: X = U Y U^T
 *
 * @param A  System matrix, n×n column-major.
 * @param W  Right-hand side (e.g., B B^T or C^T C), n×n column-major.
 * @param n  State dimension.
 * @param X  Output Gramian, n×n column-major (caller allocated).
 * @return   0 on success, -1 if A unstable, -2 on singular solve.
 *
 * Reference: Bartels & Stewart (1972)
 */
int gramian_solve_lyap_d(const double *A, const double *W, size_t n,
                          double *X);

/**
 * gramian_solve_lyap_d_transpose — Solve A^T X A - X + W = 0.
 */
int gramian_solve_lyap_d_transpose(const double *A, const double *W,
                                    size_t n, double *X);

/* ──── Continuous-Time Lyapunov Solvers ─────────────────────────────── */

/**
 * gramian_solve_lyap_c — Solve continuous Lyapunov: A X + X A^T + W = 0.
 *
 * Uses Bartels-Stewart for continuous-time:
 *   1. Schur: A = U T U^H (complex Schur for non-symmetric A)
 *   2. Transform and solve triangular system
 *   3. Recover X
 *
 * @param A  System matrix, n×n column-major.
 * @param W  Right-hand side, n×n column-major.
 * @param n  State dimension.
 * @param X  Output Gramian, n×n column-major.
 * @return   0 on success.
 */
int gramian_solve_lyap_c(const double *A, const double *W, size_t n,
                          double *X);

/**
 * gramian_solve_lyap_c_transpose — Solve A^T X + X A + W = 0.
 */
int gramian_solve_lyap_c_transpose(const double *A, const double *W,
                                    size_t n, double *X);

/* ──── Gramian Computation ──────────────────────────────────────────── */

/**
 * gramian_controllability_d — Compute discrete-time controllability Gramian.
 *
 * Solves A P A^T - P + B B^T = 0.
 *
 * @param A  System matrix, n×n.
 * @param B  Input matrix, n×m.
 * @param n  State dimension.
 * @param m  Input dimension.
 * @param P  Output Gramian, n×n (caller allocated).
 * @return   0 on success.
 */
int gramian_controllability_d(const double *A, const double *B,
                               size_t n, size_t m, double *P);

/**
 * gramian_observability_d — Compute discrete-time observability Gramian.
 *
 * Solves A^T Q A - Q + C^T C = 0.
 */
int gramian_observability_d(const double *A, const double *C,
                             size_t n, size_t p, double *Q);

/**
 * gramian_controllability_c — Compute continuous-time controllability Gramian.
 *
 * Solves A P + P A^T + B B^T = 0.
 */
int gramian_controllability_c(const double *A, const double *B,
                               size_t n, size_t m, double *P);

/**
 * gramian_observability_c — Compute continuous-time observability Gramian.
 *
 * Solves A^T Q + Q A + C^T C = 0.
 */
int gramian_observability_c(const double *A, const double *C,
                             size_t n, size_t p, double *Q);

/* ──── Gramian Product ──────────────────────────────────────────────── */

/**
 * gramian_product_eigen — Compute eigenvalues/eigenvectors of PQ.
 *
 * Forms the product P*Q and computes its eigendecomposition.
 * The eigenvalues are σ_k² (squared Hankel singular values).
 *
 * @param P   Controllability Gramian, n×n.
 * @param Q   Observability Gramian, n×n.
 * @param n   State dimension.
 * @param gpr Output: sigma_sq (length n), eigvec_PQ (n×n).
 * @return    0 on success.
 */
int gramian_product_eigen(const double *P, const double *Q, size_t n,
                           gramian_prod_t *gpr);

/**
 * gramian_cholesky — Compute lower-triangular Cholesky factor L of S.
 *
 * S = L L^T, L is lower-triangular.
 * S must be symmetric positive (semi-)definite.
 *
 * @param S  Input matrix, n×n column-major.
 * @param n  Dimension.
 * @param L  Output lower Cholesky factor (n×n, only lower triangle used).
 * @return   0 on success, -1 if S not positive definite.
 */
int gramian_cholesky(const double *S, size_t n, double *L);

/**
 * gramian_sqrtm — Compute principal matrix square root S^{1/2}.
 *
 * Uses Schur method: S = U T U^T, then sqrt(T) via recurrence,
 * then sqrt(S) = U sqrt(T) U^T.
 *
 * @param S      Symmetric positive definite matrix, n×n.
 * @param n      Dimension.
 * @param sqrtS  Output square root, n×n.
 * @return       0 on success.
 */
int gramian_sqrtm(const double *S, size_t n, double *sqrtS);

#endif /* HANKEL_GRAMIANS_H */
