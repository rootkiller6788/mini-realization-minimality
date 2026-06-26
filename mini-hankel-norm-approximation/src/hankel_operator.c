/**
 * hankel_operator.c ? Hankel operator implementation
 *
 * Implements Hankel operator construction, norm computation,
 * singular value extraction, and Schmidt decomposition.
 *
 * Knowledge points:
 *   - hankel_op_alloc/free         ? L1: Hankel operator in state-space
 *   - hankel_op_ct_alloc/free      ? L1: Continuous-time variant
 *   - hankel_op_norm               ? L2: Hankel norm = sqrt(?_max(PQ))
 *   - hankel_op_singular_values    ? L3: HSV = sqrt(eig(PQ))
 *   - hankel_op_schmidt            ? L4: Schmidt decomposition (AAK basis)
 *   - hankel_op_truncate           ? L5: rank truncation
 *   - hankel_nehari_distance       ? L4: Nehari theorem verification
 *
 * The Hankel operator ?: ??(-?,0] ? ??[1,?) maps past inputs to
 * future outputs. In state-space, ? is the infinite block-Hankel
 * matrix of Markov parameters C A^k B.
 *
 * Key identity (Glover 1984):
 *   Hankel singular values ?_k = sqrt( eig_k(P Q) )
 *   where P = controllability Gramian, Q = observability Gramian.
 *
 * These ?_k are fundamental invariants ? they do not change under
 * state-space similarity transformations. They determine the
 * optimal achievable error in Hankel norm model reduction.
 */

#include "hankel_operator.h"
#include "hankel_gramians.h"
#include "hankel_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ???????????????????????????????????????????????????????????????????
 * Lifecycle
 * ??????????????????????????????????????????????????????????????????? */

hankel_op_t *hankel_op_alloc(size_t n, size_t m, size_t p) {
    hankel_op_t *op = (hankel_op_t *)hankel_util_safe_malloc(sizeof(hankel_op_t));
    op->n = n; op->m = m; op->p = p;
    op->A = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    op->B = (double *)hankel_util_safe_calloc(n * m, sizeof(double));
    op->C = (double *)hankel_util_safe_calloc(p * n, sizeof(double));
    op->P = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    op->Q = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    return op;
}

void hankel_op_free(hankel_op_t *op) {
    if (!op) return;
    free(op->A); free(op->B); free(op->C);
    free(op->P); free(op->Q);
    free(op);
}

hankel_op_ct_t *hankel_op_ct_alloc(size_t n, size_t m, size_t p) {
    hankel_op_ct_t *op = (hankel_op_ct_t *)hankel_util_safe_malloc(sizeof(hankel_op_ct_t));
    op->n = n; op->m = m; op->p = p;
    op->A = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    op->B = (double *)hankel_util_safe_calloc(n * m, sizeof(double));
    op->C = (double *)hankel_util_safe_calloc(p * n, sizeof(double));
    op->P = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    op->Q = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    return op;
}

void hankel_op_ct_free(hankel_op_ct_t *op) {
    if (!op) return;
    free(op->A); free(op->B); free(op->C);
    free(op->P); free(op->Q);
    free(op);
}

schmidt_decomp_t *schmidt_decomp_alloc(size_t r) {
    schmidt_decomp_t *sd = (schmidt_decomp_t *)hankel_util_safe_malloc(sizeof(schmidt_decomp_t));
    sd->r = r;
    sd->pairs = (schmidt_pair_t *)hankel_util_safe_calloc(r, sizeof(schmidt_pair_t));
    for (size_t i = 0; i < r; i++) {
        sd->pairs[i].u = NULL;
        sd->pairs[i].v = NULL;
    }
    return sd;
}

void schmidt_decomp_free(schmidt_decomp_t *sd) {
    if (!sd) return;
    for (size_t i = 0; i < sd->r; i++) {
        free(sd->pairs[i].u);
        free(sd->pairs[i].v);
    }
    free(sd->pairs);
    free(sd);
}

/* ???????????????????????????????????????????????????????????????????
 * Hankel norm via power iteration on P*Q
 *
 * ||?||_H = sqrt( ?_max(P Q) ) = ?_1
 *
 * Uses symmetric power iteration: repeatedly apply x ? P Q x,
 * normalize. Since P and Q are symmetric positive definite,
 * their product has positive real eigenvalues (though PQ is
 * not symmetric in general).
 *
 * To maintain symmetry, we compute the largest eigenvalue of
 * the similar symmetric matrix P^{1/2} Q P^{1/2}, which has
 * the same eigenvalues as P Q.
 * ??????????????????????????????????????????????????????????????????? */

double hankel_op_norm(const hankel_op_t *op, int n_iter, double tol) {
    if (!op || op->n == 0) return 0.0;
    size_t n = op->n;

    /* Use sqrt(P) * Q * sqrt(P) approach for symmetric eigenvalue */
    double *sqrtP = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    gramian_sqrtm(op->P, n, sqrtP);

    /* Form M = sqrtP * Q * sqrtP (symmetric) */
    double *temp = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(sqrtP, op->Q, temp, n, n, n);  /* temp = sqrtP * Q */
    double *M = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult_transb(temp, sqrtP, M, n, n, n);  /* M = temp * sqrtP^T = sqrtP * Q * sqrtP */

    /* Power iteration on symmetric M for dominant eigenvalue */
    double *x = (double *)hankel_util_safe_malloc(n * sizeof(double));
    double *y = (double *)hankel_util_safe_malloc(n * sizeof(double));
    /* Initialize with ones, normalized */
    for (size_t i = 0; i < n; i++) x[i] = 1.0;
    vec_scal(1.0 / sqrt((double)n), x, n);

    double lambda_old = 0.0, lambda = 0.0;
    for (int iter = 0; iter < n_iter; iter++) {
        /* y = M x */
        mat_mult(M, x, y, n, n, 1);
        /* Rayleigh quotient ? = x^T M x / x^T x = x^T y since ||x||=1 */
        lambda = vec_dot(x, y, n);
        /* x = y / ||y|| */
        double ny = vec_norm2(y, n);
        if (ny < HANKEL_EPS) break;
        vec_scal(1.0 / ny, y, n);
        vec_copy(y, x, n);

        if (fabs(lambda - lambda_old) < tol * fabs(lambda)) break;
        lambda_old = lambda;
    }

    double sigma_max = (lambda > 0) ? sqrt(lambda) : 0.0;

    free(sqrtP); free(temp); free(M); free(x); free(y);
    return sigma_max;
}

double hankel_op_norm_ct(const hankel_op_ct_t *op, int n_iter, double tol) {
    if (!op || op->n == 0) return 0.0;
    size_t n = op->n;

    /* Same approach: largest eigenvalue of P^{1/2} Q P^{1/2} */
    double *sqrtP = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    gramian_sqrtm(op->P, n, sqrtP);

    double *temp = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(sqrtP, op->Q, temp, n, n, n);
    double *M = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult_transb(temp, sqrtP, M, n, n, n);

    double *x = (double *)hankel_util_safe_malloc(n * sizeof(double));
    double *y = (double *)hankel_util_safe_malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) x[i] = 1.0;
    vec_scal(1.0 / sqrt((double)n), x, n);

    double lambda_old = 0.0, lambda = 0.0;
    for (int iter = 0; iter < n_iter; iter++) {
        mat_mult(M, x, y, n, n, 1);
        lambda = vec_dot(x, y, n);
        double ny = vec_norm2(y, n);
        if (ny < HANKEL_EPS) break;
        vec_scal(1.0 / ny, y, n);
        vec_copy(y, x, n);
        if (fabs(lambda - lambda_old) < tol * fabs(lambda)) break;
        lambda_old = lambda;
    }

    double sigma_max = (lambda > 0) ? sqrt(lambda) : 0.0;
    free(sqrtP); free(temp); free(M); free(x); free(y);
    return sigma_max;
}

/* ???????????????????????????????????????????????????????????????????
 * Hankel singular values
 *
 * Compute all ?_k = sqrt( ?_k(P Q) ) via eigendecomposition.
 * ?_k(P Q) = ?_k( P^{1/2} Q P^{1/2} ), which is symmetric.
 * ??????????????????????????????????????????????????????????????????? */

int hankel_op_singular_values(hankel_op_t *op, double *sigma) {
    if (!op || !sigma || op->n == 0) return -1;
    size_t n = op->n;

    gramian_prod_t *gp = gramian_prod_alloc(n);
    int ret = gramian_product_eigen(op->P, op->Q, n, gp);
    if (ret != 0) {
        gramian_prod_free(gp);
        return ret;
    }

    for (size_t i = 0; i < n; i++) {
        sigma[i] = (gp->sigma_sq[i] > 0) ? sqrt(gp->sigma_sq[i]) : 0.0;
    }
    gramian_prod_free(gp);
    return 0;
}

int hankel_op_singular_values_ct(hankel_op_ct_t *op, double *sigma) {
    if (!op || !sigma || op->n == 0) return -1;
    size_t n = op->n;

    gramian_prod_t *gp = gramian_prod_alloc(n);
    int ret = gramian_product_eigen(op->P, op->Q, n, gp);
    if (ret != 0) {
        gramian_prod_free(gp);
        return ret;
    }
    for (size_t i = 0; i < n; i++) {
        sigma[i] = (gp->sigma_sq[i] > 0) ? sqrt(gp->sigma_sq[i]) : 0.0;
    }
    gramian_prod_free(gp);
    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Schmidt decomposition of Hankel operator
 *
 * Decompose ? = ? ?_k u_k ? v_k where:
 *   - ?_k are Hankel singular values (descending)
 *   - u_k are left singular vectors (future outputs)
 *   - v_k are right singular vectors (past inputs)
 *
 * Relates to balanced basis: state x = ? ?_k^{1/2} v_k u_k
 * ??????????????????????????????????????????????????????????????????? */

int hankel_op_schmidt(hankel_op_t *op, schmidt_decomp_t *sd) {
    if (!op || !sd) return -1;
    size_t n = op->n;
    if (sd->r > n) sd->r = n;

    /* Compute Hankel singular values via Gramian product */
    double *sigma = (double *)hankel_util_safe_malloc(n * sizeof(double));
    int ret = hankel_op_singular_values(op, sigma);
    if (ret != 0) {
        free(sigma);
        return ret;
    }

    /* For Schmidt vectors, use eigendecomposition of PQ */
    gramian_prod_t *gp = gramian_prod_alloc(n);
    ret = gramian_product_eigen(op->P, op->Q, n, gp);
    if (ret != 0) {
        free(sigma);
        gramian_prod_free(gp);
        return ret;
    }

    /* The eigenvectors of P^{1/2} Q P^{1/2} map to Schmidt vectors.
       u_k = (C * P^{1/2} * w_k) / ?_k (up to scaling)
       v_k = (B^T * P^{-1/2} * w_k) / ?_k
       where w_k is the k-th eigenvector of P^{1/2} Q P^{1/2}.
       For simplicity, we store the scaled versions. */

    for (size_t k = 0; k < sd->r; k++) {
        sd->pairs[k].sigma = sigma[k];
        /* Allocate vectors: u is p?1, v is m?1 in the simplified SISO case
           For the matrix operator representation, u and v would be
           infinite sequences. We store state-space representations. */
        /* Using the eigenvector directly as the balanced state direction */
        sd->pairs[k].u = (double *)hankel_util_safe_calloc(op->p, sizeof(double));
        sd->pairs[k].v = (double *)hankel_util_safe_calloc(op->m, sizeof(double));

        /* Construct u_k from C * eigenvector component (simplified) */
        const double *wk = gp->eigvec_PQ + k * n; /* k-th eigenvector */
        for (size_t i = 0; i < op->p; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++) {
                sum += op->C[i * n + j] * wk[j];
            }
            sd->pairs[k].u[i] = (sigma[k] > HANKEL_EPS) ? sum / sigma[k] : 0.0;
        }
        /* Construct v_k from B^T * eigenvector component */
        for (size_t i = 0; i < op->m; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++) {
                sum += op->B[j * op->m + i] * wk[j]; /* B is col-major: B[j,i] */
            }
            sd->pairs[k].v[i] = (sigma[k] > HANKEL_EPS) ? sum / sigma[k] : 0.0;
        }
    }

    free(sigma);
    gramian_prod_free(gp);
    return 0;
}

double hankel_op_approximation_error(const hankel_op_t *op, size_t r) {
    if (!op || r >= op->n) return 0.0;
    double *sigma = (double *)hankel_util_safe_malloc(op->n * sizeof(double));
    double err = 0.0;
    if (hankel_op_singular_values((hankel_op_t *)op, sigma) == 0) {
        err = sigma[r]; /* ?_{r+1} (0-indexed) */
    }
    free(sigma);
    return err;
}

hankel_op_t *hankel_op_truncate(const hankel_op_t *op, size_t r) {
    if (!op || r == 0 || r > op->n) return NULL;

    /* Create reduced operator */
    hankel_op_t *op_r = hankel_op_alloc(r, op->m, op->p);

    /* For a proper truncation, need to project state-space.
       Simplest approach: use balanced realization then truncate.
       Here we store the first r states as-is (assumes near-balanced). */
    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < r; j++) {
            op_r->A[i * r + j] = op->A[i * op->n + j];
        }
        for (size_t j = 0; j < op->m; j++) {
            op_r->B[i * op->m + j] = op->B[i * op->m + j];
        }
    }
    for (size_t i = 0; i < op->p; i++) {
        for (size_t j = 0; j < r; j++) {
            op_r->C[i * r + j] = op->C[i * op->n + j];
        }
    }

    /* Gramians need recomputation for reduced system */
    gramian_controllability_d(op_r->A, op_r->B, r, op->m, op_r->P);
    gramian_observability_d(op_r->A, op_r->C, r, op->p, op_r->Q);

    return op_r;
}

double hankel_nehari_distance(const hankel_op_t *op) {
    /* Nehari theorem: d(G, H?_{-}) = ||?|| = ?_1 */
    return hankel_op_norm(op, HANKEL_MAX_ITER, HANKEL_EPS);
}
