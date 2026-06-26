/**
 * hankel_operator.h — Hankel operator and its properties
 *
 * The Hankel operator Γ maps past inputs to future outputs.
 * In state-space: Γ = O C (observability × controllability maps).
 * The Hankel norm ||Γ||_H = σ_max(Γ) is the maximum Hankel singular value.
 *
 * Key properties:
 *   - Γ is compact iff the system is stable (all |λ(A)| < 1 discrete-time,
 *     or Re(λ(A)) < 0 continuous-time).
 *   - The Hankel singular values are the singular values of the
 *     product L_c^{1/2} L_o L_c^{1/2} where L_c, L_o are Gramians.
 *   - Schmidt decomposition of Γ yields balanced basis.
 *
 * References:
 *   - Glover, K. (1984). Int. J. Control, 39(6), 1115-1193.
 *   - Partington, J.R. (1988). An Introduction to Hankel Operators. LMS.
 *   - Peller, V.V. (2003). Hankel Operators and Their Applications. Springer.
 *   - Zhou, Doyle, Glover (1996). Robust and Optimal Control, Ch. 8.
 *
 * Knowledge Level: L1-L3
 */

#ifndef HANKEL_OPERATOR_H
#define HANKEL_OPERATOR_H

#include "hankel_matrix.h"
#include <stddef.h>

/* ──── Hankel Operator in State-Space ────────────────────────────────── */

/**
 * hankel_op_t — Hankel operator in state-space representation.
 *
 * For a discrete-time stable system:
 *   x_{k+1} = A x_k + B u_k
 *   y_k     = C x_k
 *
 * The Hankel operator Γ: ℓ²(-∞,0] → ℓ²[1,∞) maps past inputs to future outputs.
 * Its matrix representation in the standard basis is:
 *   Γ = [C B       C A B       C A^2 B     ...]
 *       [C A B     C A^2 B     C A^3 B     ...]
 *       [C A^2 B   C A^3 B     C A^4 B     ...]
 *       [  ...       ...         ...       ...]
 *
 * This is the same form as a block-Hankel matrix of Markov parameters.
 */
typedef struct {
    size_t n;          /* state dimension */
    size_t m;          /* input dimension */
    size_t p;          /* output dimension */
    double *A;         /* system matrix, n×n column-major */
    double *B;         /* input matrix, n×m column-major */
    double *C;         /* output matrix, p×n row-major */
    double *P;         /* controllability Gramian, n×n (solves A P A^T - P + B B^T = 0) */
    double *Q;         /* observability Gramian, n×n (solves A^T Q A - Q + C^T C = 0) */
} hankel_op_t;

/**
 * hankel_op_ct_t — Hankel operator in continuous-time.
 *
 * For ẋ = A x + B u, y = C x, the Hankel operator maps
 * L²(-∞,0] → L²[0,∞).  The Gramians satisfy:
 *   A P + P A^T + B B^T = 0   (controllability)
 *   A^T Q + Q A + C^T C = 0   (observability)
 */
typedef struct {
    size_t n, m, p;
    double *A, *B, *C;
    double *P;     /* controllability Gramian (continuous Lyapunov) */
    double *Q;     /* observability Gramian */
} hankel_op_ct_t;

/* ──── Schmidt Decomposition ────────────────────────────────────────── */

/**
 * schmidt_pair_t — A Schmidt pair (σ, u, v) of the Hankel operator.
 *
 * Γ v = σ u,   Γ^* u = σ v
 * where Γ^* is the adjoint Hankel operator.
 * Singular vectors u (left/future) and v (right/past).
 */
typedef struct {
    double sigma;       /* singular value */
    double *u;          /* left singular vector (future output), length p*depth */
    double *v;          /* right singular vector (past input), length m*depth */
} schmidt_pair_t;

/**
 * schmidt_decomp_t — Schmidt decomposition of a Hankel operator.
 *
 * Γ = Σ_{k=0}^{r-1} σ_k u_k ⊗ v_k
 * where r = rank(Γ), σ_0 ≥ σ_1 ≥ ... ≥ σ_{r-1} > 0.
 */
typedef struct {
    size_t r;            /* rank (number of non-zero Hankel singular values) */
    schmidt_pair_t *pairs; /* array of r Schmidt pairs */
} schmidt_decomp_t;

/* ──── Lifecycle ────────────────────────────────────────────────────── */

hankel_op_t *hankel_op_alloc(size_t n, size_t m, size_t p);
void hankel_op_free(hankel_op_t *op);

hankel_op_ct_t *hankel_op_ct_alloc(size_t n, size_t m, size_t p);
void hankel_op_ct_free(hankel_op_ct_t *op);

schmidt_decomp_t *schmidt_decomp_alloc(size_t r);
void schmidt_decomp_free(schmidt_decomp_t *sd);

/* ──── Hankel Operator Norm ─────────────────────────────────────────── */

/**
 * hankel_op_norm — Compute the Hankel norm via power iteration on Gramian product.
 *
 * ||Γ||_H = sqrt(λ_max(P Q)) = σ_max
 * where P = controllability Gramian, Q = observability Gramian.
 * Uses power iteration on the matrix P Q.
 *
 * @param op      Hankel operator with Gramians P, Q computed.
 * @param n_iter  Number of power iterations (default: 100).
 * @param tol     Convergence tolerance.
 * @return        Hankel norm (maximum Hankel singular value).
 */
double hankel_op_norm(const hankel_op_t *op, int n_iter, double tol);

/**
 * hankel_op_norm_ct — Hankel norm for continuous-time system.
 */
double hankel_op_norm_ct(const hankel_op_ct_t *op, int n_iter, double tol);

/* ──── Hankel Singular Values ───────────────────────────────────────── */

/**
 * hankel_op_singular_values — Compute all Hankel singular values.
 *
 * σ_k = sqrt(λ_k(P Q)), where λ_k(P Q) are eigenvalues sorted descending.
 * These are invariant under state-space transformation (similarity).
 *
 * @param op       Hankel operator with Gramians.
 * @param sigma    Output array of length n (caller allocated).
 * @return         0 on success.
 *
 * Reference: Glover (1984), Lemma 2.1.
 */
int hankel_op_singular_values(hankel_op_t *op, double *sigma);

/**
 * hankel_op_singular_values_ct — Continuous-time HSV.
 */
int hankel_op_singular_values_ct(hankel_op_ct_t *op, double *sigma);

/* ──── Schmidt Decomposition ────────────────────────────────────────── */

/**
 * hankel_op_schmidt — Compute Schmidt decomposition from SVD of PQ.
 *
 * Decomposes Γ into its rank-1 components:
 *   Γ = Σ σ_k u_k ⊗ v_k
 *
 * @param op  Hankel operator (Gramians must be computed).
 * @param sd  Output Schmidt decomposition (caller allocated with desired rank).
 * @return    0 on success.
 */
int hankel_op_schmidt(hankel_op_t *op, schmidt_decomp_t *sd);

/**
 * hankel_op_truncate — Truncate Hankel operator to first r singular values.
 *
 * Γ_r = Σ_{k=0}^{r-1} σ_k u_k ⊗ v_k
 * This is the optimal rank-r approximation in Hankel norm by AAK theorem.
 *
 * @param op  Hankel operator.
 * @param r   Desired rank.
 * @return    Truncated operator (newly allocated), or NULL on error.
 */
hankel_op_t *hankel_op_truncate(const hankel_op_t *op, size_t r);

/**
 * hankel_op_approximation_error — Compute ||Γ - Γ_r||_H = σ_r.
 *
 * By the AAK theorem, the optimal error is exactly σ_r.
 */
double hankel_op_approximation_error(const hankel_op_t *op, size_t r);

/* ──── Nehari Problem ───────────────────────────────────────────────── */

/**
 * hankel_nehari_distance — Compute distance from a transfer function
 * to the space of anti-causal (H^∞_{-}) functions.
 *
 * d(G, H^∞_{-}) = ||Γ_G|| = σ_1 (Hankel norm)
 *
 * This is Nehari's theorem: the Hankel norm equals the distance
 * to anti-causal systems in L∞ norm.
 *
 * @param op  Hankel operator of the causal system G.
 * @return    Nehari distance = Hankel norm.
 */
double hankel_nehari_distance(const hankel_op_t *op);

#endif /* HANKEL_OPERATOR_H */
