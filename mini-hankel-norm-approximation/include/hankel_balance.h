/**
 * hankel_balance.h — Balanced realizations for Hankel norm approximation
 *
 * A balanced realization is one where the controllability and observability
 * Gramians are equal and diagonal: P = Q = Σ = diag(σ_1, ..., σ_n).
 *
 * The diagonal entries σ_k are the Hankel singular values.
 * In balanced coordinates, each state is equally controllable and observable.
 * States with small Hankel singular values contribute little to the
 * input-output behavior and can be truncated.
 *
 * Key property: Hankel singular values are invariant under
 * state-space similarity transformations.
 *
 * The balancing transformation T is obtained from:
 *   P = R R^T  (Cholesky)
 *   R^T Q R = U Σ² U^T  (SVD)
 *   T = R U Σ^{-1/2}
 *
 * Then the balanced realization is (T^{-1}AT, T^{-1}B, CT).
 *
 * References:
 *   - Moore, B.C. (1981). "Principal component analysis in linear systems."
 *     IEEE TAC, 26(1), 17-32.
 *   - Laub, A.J., Heath, M.T., Paige, C.C., Ward, R.C. (1987).
 *     "Computation of system balancing transformations."
 *     IEEE TAC, 32(2), 115-122.
 *   - Glover, K. (1984). Int. J. Control, 39(6), 1115-1193, §3.
 *
 * Knowledge Level: L1-L5
 */

#ifndef HANKEL_BALANCE_H
#define HANKEL_BALANCE_H

#include <stddef.h>

/* ──── Balanced Realization ─────────────────────────────────────────── */

/**
 * balanced_real_t — Balanced realization of a linear system.
 *
 * In balanced coordinates, P = Q = Σ (diagonal).
 */
typedef struct {
    size_t n;          /* state dimension */
    size_t m;          /* input dimension */
    size_t p;          /* output dimension */
    double *A_bal;     /* balanced A, n×n column-major */
    double *B_bal;     /* balanced B, n×m column-major */
    double *C_bal;     /* balanced C, p×n row-major */
    double *sigma;     /* Hankel singular values (diagonal entries), length n */
    double *T;         /* balancing transformation, n×n: x_bal = T x */
    double *T_inv;     /* inverse transformation, n×n */
} balanced_real_t;

/**
 * balanced_trunc_t — Truncated balanced realization.
 *
 * Keeps the first r states corresponding to the largest r
 * Hankel singular values.  This is balanced truncation (BT).
 */
typedef struct {
    size_t r;          /* reduced order */
    size_t m;          /* input dimension */
    size_t p;          /* output dimension */
    double *A_trunc;   /* truncated A, r×r column-major */
    double *B_trunc;   /* truncated B, r×m column-major */
    double *C_trunc;   /* truncated C, p×r row-major */
    double *sigma_trunc; /* kept singular values, length r */
    double l2_error_bound; /* ||G - G_r||_∞ ≤ Σ_{k=r+1}^n σ_k (balanced truncation) */
    double *sigma_discarded; /* discarded singular values, length n-r */
} balanced_trunc_t;

/* ──── Square-Root Method ───────────────────────────────────────────── */

/**
 * square_root_balance_t — Square-root balanced realization data.
 *
 * The square-root method (Laub et al. 1987) avoids explicitly forming
 * the product PQ, improving numerical stability.
 *
 * Algorithm:
 *   P = L_c L_c^T  (Cholesky of controllability Gramian)
 *   Q = L_o L_o^T  (Cholesky of observability Gramian)
 *   L_o^T L_c = U Σ V^T  (SVD)
 *   T = L_c V Σ^{-1/2}
 *   T^{-1} = Σ^{-1/2} U^T L_o^T
 */
typedef struct {
    size_t n;
    double *Lc;        /* Cholesky factor of P, n×n lower-triangular */
    double *Lo;        /* Cholesky factor of Q, n×n lower-triangular */
    double *U;         /* left singular vectors of Lo^T * Lc */
    double *V;         /* right singular vectors */
    double *sigma;     /* singular values = Hankel singular values */
    double *T;         /* balancing transformation */
    double *T_inv;     /* inverse transformation */
} square_root_balance_t;

/* ──── Lifecycle ────────────────────────────────────────────────────── */

balanced_real_t *balanced_real_alloc(size_t n, size_t m, size_t p);
void balanced_real_free(balanced_real_t *br);

balanced_trunc_t *balanced_trunc_alloc(size_t n, size_t r, size_t m, size_t p,
                                         const double *sigma);
void balanced_trunc_free(balanced_trunc_t *bt);

square_root_balance_t *square_root_balance_alloc(size_t n);
void square_root_balance_free(square_root_balance_t *srb);

/* ──── Balancing Algorithm ───────────────────────────────────────────── */

/**
 * hankel_balance — Compute balanced realization.
 *
 * Given state-space (A,B,C) and Gramians (P,Q), compute
 * the transformation T that puts the system in balanced coordinates.
 *
 * @param A   System matrix, n×n column-major.
 * @param B   Input matrix, n×m column-major.
 * @param C   Output matrix, p×n row-major.
 * @param P   Controllability Gramian, n×n.
 * @param Q   Observability Gramian, n×n.
 * @param n   State dimension.
 * @param m   Input dimension.
 * @param p   Output dimension.
 * @param br  Output: balanced realization.
 * @return    0 on success.
 *
 * Reference: Moore (1981), Laub et al. (1987)
 */
int hankel_balance(const double *A, const double *B, const double *C,
                   const double *P, const double *Q,
                   size_t n, size_t m, size_t p,
                   balanced_real_t *br);

/**
 * hankel_balance_square_root — Square-root balancing.
 *
 * Uses the numerically superior square-root method.
 */
int hankel_balance_square_root(const double *A, const double *B,
                                const double *C,
                                const double *P, const double *Q,
                                size_t n, size_t m, size_t p,
                                square_root_balance_t *srb);

/* ──── Balanced Truncation ──────────────────────────────────────────── */

/**
 * hankel_balanced_truncation — Truncate balanced realization.
 *
 * Discards states r..n-1 corresponding to the smallest Hankel singular values.
 *
 * @param br     Balanced realization (full order n).
 * @param r      Desired reduced order.
 * @param bt     Output: truncated realization (caller allocated).
 * @return       0 on success.
 *
 * Error bound (Enns 1984, Glover 1984):
 *   ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k
 */
int hankel_balanced_truncation(const balanced_real_t *br, size_t r,
                                balanced_trunc_t *bt);

/**
 * hankel_singular_values_from_gramians — Extract HSV from Gramians.
 *
 * Computes Hankel singular values from P and Q via eigenvalue
 * decomposition of PQ or SVD of L_o^T L_c.
 *
 * @param P      Controllability Gramian, n×n.
 * @param Q      Observability Gramian, n×n.
 * @param n      State dimension.
 * @param sigma  Output: Hankel singular values (length n), descending.
 * @return       0 on success.
 */
int hankel_singular_values_from_gramians(const double *P, const double *Q,
                                          size_t n, double *sigma);

/**
 * hankel_decay_rate — Estimate decay rate of Hankel singular values.
 *
 * Fits the decay σ_k ≈ σ_1 * exp(-β k) or σ_k ≈ C * k^{-α}.
 *
 * @param sigma  Hankel singular values (length n).
 * @param n      Number of values.
 * @param alpha  Output: power-law exponent (if power-law fit).
 * @param beta   Output: exponential rate (if exponential fit).
 * @return       Best-fit model: 0 = exponential, 1 = power-law, -1 = unknown.
 */
int hankel_decay_rate(const double *sigma, size_t n, double *alpha, double *beta);

#endif /* HANKEL_BALANCE_H */
