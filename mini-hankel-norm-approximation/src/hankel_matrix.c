/**
 * hankel_matrix.c ? Hankel matrix implementation
 *
 * Implements construction, manipulation, and decomposition of
 * Hankel matrices from Markov parameters and state-space data.
 *
 * Each function implements an independent knowledge point:
 *   - hankel_dense_alloc/free     ? L1: Hankel matrix storage
 *   - hankel_from_markov          ? L2: Ho-Kalman realization basis
 *   - hankel_from_state_space     ? L3: state-space to Hankel mapping
 *   - hankel_matvec               ? L5: structured matrix-vector product
 *   - hankel_frobenius            ? L3: norm computation on structured matrices
 *   - hankel_rank                 ? L2: numerical rank = system order
 *   - hankel_schur_decompose      ? L5: Schur algorithm
 *   - hankel_svd                  ? L5: Golub-Kahan bidiagonalization
 *   - hankel_eigenvalues          ? L3: spectral analysis
 *   - hankel_block_to_2d          ? L3: block-to-dense conversion
 */

#include "hankel_matrix.h"
#include "hankel_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ???????????????????????????????????????????????????????????????????
 * Lifecycle
 * ??????????????????????????????????????????????????????????????????? */

hankel_dense_t *hankel_dense_alloc(size_t rows, size_t cols) {
    hankel_dense_t *H = (hankel_dense_t *)hankel_util_safe_malloc(sizeof(hankel_dense_t));
    H->rows = rows;
    H->cols = cols;
    size_t gen_len = rows + cols - 1;
    H->gen = (double *)hankel_util_safe_calloc(gen_len, sizeof(double));
    return H;
}

void hankel_dense_free(hankel_dense_t *H) {
    if (!H) return;
    free(H->gen);
    free(H);
}

hankel_dense_t *hankel_dense_copy(const hankel_dense_t *H) {
    if (!H) return NULL;
    hankel_dense_t *C = hankel_dense_alloc(H->rows, H->cols);
    size_t gen_len = H->rows + H->cols - 1;
    memcpy(C->gen, H->gen, gen_len * sizeof(double));
    return C;
}

hankel_block_t *hankel_block_alloc(size_t block_rows, size_t block_cols,
                                    size_t p, size_t m) {
    hankel_block_t *Hb = (hankel_block_t *)hankel_util_safe_malloc(sizeof(hankel_block_t));
    Hb->block_rows = block_rows;
    Hb->block_cols = block_cols;
    Hb->p = p;
    Hb->m = m;
    size_t n_blocks = block_rows + block_cols - 1;
    Hb->data = (double *)hankel_util_safe_calloc(n_blocks * p * m, sizeof(double));
    return Hb;
}

void hankel_block_free(hankel_block_t *Hb) {
    if (!Hb) return;
    free(Hb->data);
    free(Hb);
}

hankel_schur_t *hankel_schur_alloc(size_t n) {
    hankel_schur_t *S = (hankel_schur_t *)hankel_util_safe_malloc(sizeof(hankel_schur_t));
    S->n = n;
    S->Q = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    S->T = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    return S;
}

void hankel_schur_free(hankel_schur_t *S) {
    if (!S) return;
    free(S->Q);
    free(S->T);
    free(S);
}

hankel_svd_t *hankel_svd_alloc(size_t m, size_t n, size_t r) {
    hankel_svd_t *svd = (hankel_svd_t *)hankel_util_safe_malloc(sizeof(hankel_svd_t));
    svd->m = m;
    svd->n = n;
    svd->r = r;
    svd->U = (double *)hankel_util_safe_calloc(m * r, sizeof(double));
    svd->S = (double *)hankel_util_safe_calloc(r, sizeof(double));
    svd->Vt = (double *)hankel_util_safe_calloc(r * n, sizeof(double));
    return svd;
}

void hankel_svd_free(hankel_svd_t *svd) {
    if (!svd) return;
    free(svd->U);
    free(svd->S);
    free(svd->Vt);
    free(svd);
}

/* ???????????????????????????????????????????????????????????????????
 * Construction from Markov parameters
 *
 * Given h_k = C A^k B for k = 0,1,...,N-1, the Hankel matrix is:
 *   H = [h_0   h_1   h_2  ... h_{c-1}      ]
 *       [h_1   h_2   h_3  ... h_{c}         ]
 *       [h_2   h_3   h_4  ... h_{c+1}       ]
 *       [ ...   ...   ...  ...  ...          ]
 *       [h_{r-1} h_r ...    h_{r+c-2}        ]
 *
 * where r = rows, c = cols.
 * By Ho-Kalman (1966), if r and c are sufficiently large,
 * rank(H) = order of minimal realization.
 * ??????????????????????????????????????????????????????????????????? */

hankel_dense_t *hankel_from_markov(const double *markov, size_t n_par,
                                    size_t rows, size_t cols) {
    if (!markov || n_par == 0 || rows == 0 || cols == 0) return NULL;
    size_t needed = rows + cols - 1;
    hankel_dense_t *H = hankel_dense_alloc(rows, cols);
    for (size_t k = 0; k < needed && k < n_par; k++) {
        H->gen[k] = markov[k];
    }
    /* Remaining entries (if not enough Markov parameters) stay zero */
    return H;
}

hankel_block_t *hankel_from_state_space(const double *A, const double *B,
                                         const double *C,
                                         size_t n, size_t m, size_t p,
                                         size_t depth) {
    if (!A || !B || !C || n == 0 || m == 0 || p == 0 || depth == 0) return NULL;
    /* The number of Markov parameter blocks = 2*depth - 1 */
    hankel_block_t *Hb = hankel_block_alloc(depth, depth, p, m);

    /* Compute Markov parameters: M_k = C A^k B for k = 0..2*depth-2 */
    /* M_0 = C B */
    double *AkB = (double *)hankel_util_safe_malloc(n * m * sizeof(double));
    double *Mk   = (double *)hankel_util_safe_malloc(p * m * sizeof(double));

    /* A^0 B = B */
    memcpy(AkB, B, n * m * sizeof(double));

    for (size_t k = 0; k < 2 * depth - 1; k++) {
        /* Mk = C * (A^k B) */
        /* Mk is p?m row-major, C is p?n row-major, AkB is n?m col-major
           Mk[i][j] = ?_{l=0}^{n-1} C[i][l] * AkB[l][j] */
        for (size_t i = 0; i < p; i++) {
            for (size_t j = 0; j < m; j++) {
                double sum = 0.0;
                for (size_t l = 0; l < n; l++) {
                    sum += C[i * n + l] * AkB[l * m + j];
                }
                Mk[i * m + j] = sum;
            }
        }
        /* Store in block */
        memcpy(Hb->data + k * p * m, Mk, p * m * sizeof(double));

        /* Compute A^{k+1} B = A * (A^k B) */
        if (k < 2 * depth - 2) {
            double *next_AkB = (double *)hankel_util_safe_malloc(n * m * sizeof(double));
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < m; j++) {
                    double sum = 0.0;
                    for (size_t l = 0; l < n; l++) {
                        sum += A[i * n + l] * AkB[l * m + j];
                    }
                    next_AkB[i * m + j] = sum;
                }
            }
            memcpy(AkB, next_AkB, n * m * sizeof(double));
            free(next_AkB);
        }
    }
    free(AkB);
    free(Mk);
    return Hb;
}

hankel_dense_t *hankel_to_dense(const hankel_block_t *Hb) {
    if (!Hb || Hb->p == 0 || Hb->m == 0) return NULL;
    /* For SISO approximation, use element (0,0) of each block */
    size_t r = Hb->block_rows;
    size_t c = Hb->block_cols;
    hankel_dense_t *H = hankel_dense_alloc(r, c);
    for (size_t k = 0; k < r + c - 1; k++) {
        /* H_{i,j} = data[k][0][0] where k = i+j */
        H->gen[k] = Hb->data[k * Hb->p * Hb->m];
    }
    return H;
}

hankel_dense_t *hankel_from_sequence(const double *seq, size_t seq_len, size_t n) {
    if (!seq || seq_len < 2 * n - 1 || n == 0) return NULL;
    hankel_dense_t *H = hankel_dense_alloc(n, n);
    memcpy(H->gen, seq, (2 * n - 1) * sizeof(double));
    return H;
}

/* ???????????????????????????????????????????????????????????????????
 * Element access and operations
 * ??????????????????????????????????????????????????????????????????? */

double hankel_get(const hankel_dense_t *H, size_t i, size_t j) {
    if (!H || i >= H->rows || j >= H->cols) return 0.0;
    return H->gen[i + j];
}

void hankel_set(hankel_dense_t *H, size_t i, size_t j, double val) {
    if (!H || i >= H->rows || j >= H->cols) return;
    H->gen[i + j] = val;
}

void hankel_matvec(const hankel_dense_t *H, const double *x, double *y) {
    if (!H || !x || !y) return;
    size_t r = H->rows;
    size_t c = H->cols;
    /* y_i = ?_{j=0}^{c-1} gen[i+j] * x_j */
    for (size_t i = 0; i < r; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < c; j++) {
            sum += H->gen[i + j] * x[j];
        }
        y[i] = sum;
    }
}

double hankel_frobenius(const hankel_dense_t *H) {
    if (!H) return 0.0;
    double sum_sq = 0.0;
    size_t n = H->rows + H->cols - 1;
    size_t r = H->rows;
    size_t c = H->cols;
    /* For anti-diagonal k (0..r+c-2), multiplicity = min(k+1, r, c, r+c-1-k) */
    for (size_t k = 0; k < n; k++) {
        size_t mult;
        if (k < r && k < c) {
            mult = k + 1;
        } else if (k >= r && k >= c) {
            mult = n - k;
        } else if (k >= r) {
            mult = r;
        } else {
            mult = c;
        }
        /* Cap at min dimensions */
        size_t cap = (r < c) ? r : c;
        if (mult > cap) mult = cap;
        if (k >= r) mult = (n - k < cap) ? n - k : cap;
        sum_sq += (double)mult * H->gen[k] * H->gen[k];
    }
    return sqrt(sum_sq);
}

double hankel_trace(const hankel_dense_t *H) {
    if (!H || H->rows != H->cols) return 0.0;
    double tr = 0.0;
    size_t n = H->rows;
    for (size_t i = 0; i < n; i++) {
        tr += H->gen[2 * i];
    }
    return tr;
}

size_t hankel_rank(const hankel_dense_t *H, double tol) {
    if (!H) return 0;
    /* Estimate rank via SVD */
    size_t min_dim = (H->rows < H->cols) ? H->rows : H->cols;
    hankel_svd_t *svd = hankel_svd_alloc(H->rows, H->cols, min_dim);
    int ret = hankel_svd(H, svd);
    if (ret != 0 || svd->S[0] < HANKEL_EPS) {
        hankel_svd_free(svd);
        return 0;
    }
    double thresh = svd->S[0] * tol;
    size_t rank = 0;
    for (size_t i = 0; i < min_dim; i++) {
        if (svd->S[i] > thresh) rank++;
        else break;
    }
    hankel_svd_free(svd);
    return rank;
}

void hankel_shift(hankel_dense_t *H) {
    if (!H) return;
    size_t n = H->rows + H->cols - 2; /* new generator length */
    for (size_t k = 0; k < n; k++) {
        H->gen[k] = H->gen[k + 1];
    }
    /* Shrink dimensions if wanted. Here we just shift values. */
    if (H->rows > 0) H->rows--;
    if (H->cols > 0) H->cols--;
}

/* ???????????????????????????????????????????????????????????????????
 * Schur decomposition of Hankel matrix
 *
 * Uses Francis double-shift QR on the dense representation.
 * Converts Hankel ? dense ? Schur.
 * ??????????????????????????????????????????????????????????????????? */

int hankel_schur_decompose(const hankel_dense_t *H, hankel_schur_t *out) {
    if (!H || !out || H->rows != H->cols) return -1;
    size_t n = H->rows;

    /* Convert to dense column-major */
    double *dense = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++) {
            dense[j * n + i] = H->gen[i + j];
        }
    }

    mat_copy(dense, out->T, n, n);
    mat_set_identity(out->Q, n);
    int ret = mat_schur(out->T, out->Q, n);
    free(dense);
    return ret;
}

/* ???????????????????????????????????????????????????????????????????
 * SVD of Hankel matrix
 *
 * Converts to dense, then uses Golub-Reinsch bidiagonalization.
 * ??????????????????????????????????????????????????????????????????? */

int hankel_svd(const hankel_dense_t *H, hankel_svd_t *svd) {
    if (!H || !svd) return -1;
    size_t m = H->rows;
    size_t n = H->cols;
    size_t r = (m < n) ? m : n;

    double *dense = (double *)hankel_util_safe_malloc(m * n * sizeof(double));
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < m; i++) {
            dense[j * m + i] = H->gen[i + j];
        }
    }

    /* mat_svd expects FULL-sized U (m×m) and Vt (n×n), not thin.
     * Allocate full buffers to avoid heap corruption, then copy thin parts. */
    size_t minmn = (m < n) ? m : n;
    double *U_full  = (double *)hankel_util_safe_malloc(m * m * sizeof(double));
    double *S_full  = (double *)hankel_util_safe_malloc(minmn * sizeof(double));
    double *Vt_full = (double *)hankel_util_safe_malloc(n * n * sizeof(double));

    int ret = mat_svd(dense, m, n, U_full, S_full, Vt_full);

    if (ret == 0) {
        /* Copy thin SVD: U is m×r, Vt is r×n */
        for (size_t j = 0; j < r; j++)
            memcpy(svd->U + j * m, U_full + j * m, m * sizeof(double));
        memcpy(svd->S, S_full, r * sizeof(double));
        for (size_t j = 0; j < r; j++)
            memcpy(svd->Vt + j * n, Vt_full + j * n, n * sizeof(double));
        svd->r = r;
    }
    free(dense);
    free(U_full);
    free(S_full);
    free(Vt_full);
    return ret;
}

/* ???????????????????????????????????????????????????????????????????
 * Eigenvalues of square Hankel
 * ??????????????????????????????????????????????????????????????????? */

int hankel_eigenvalues(const hankel_dense_t *H, double *eig_r, double *eig_i) {
    if (!H || !eig_r || !eig_i || H->rows != H->cols) return -1;
    size_t n = H->rows;

    /* Use Schur decomposition for stability */
    hankel_schur_t *S = hankel_schur_alloc(n);
    int ret = hankel_schur_decompose(H, S);
    if (ret != 0) {
        hankel_schur_free(S);
        return ret;
    }
    mat_schur_eigenvalues(S->T, n, eig_r, eig_i);
    hankel_schur_free(S);
    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Block Hankel operations
 * ??????????????????????????????????????????????????????????????????? */

const double *hankel_block_get_markov(const hankel_block_t *Hb, size_t k) {
    if (!Hb || k >= Hb->block_rows + Hb->block_cols - 1) return NULL;
    return Hb->data + k * Hb->p * Hb->m;
}

void hankel_block_to_2d(const hankel_block_t *Hb, double *dense) {
    if (!Hb || !dense) return;
    size_t r = Hb->block_rows;
    size_t c = Hb->block_cols;
    size_t p = Hb->p;
    size_t m = Hb->m;
    /* Output: (r*p) ? (c*m) column-major */
    size_t out_rows = r * p;
    size_t out_cols = c * m;

    /* Zero out first */
    memset(dense, 0, out_rows * out_cols * sizeof(double));

    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < c; j++) {
            size_t k = i + j;
            const double *block = Hb->data + k * p * m;
            /* Place p?m block at position (i*p .. i*p+p-1, j*m .. j*m+m-1) */
            for (size_t ii = 0; ii < p; ii++) {
                for (size_t jj = 0; jj < m; jj++) {
                    /* column-major: dense[col * out_rows + row] */
                    size_t row = i * p + ii;
                    size_t col = j * m + jj;
                    dense[col * out_rows + row] = block[ii * m + jj];
                }
            }
        }
    }
}

int hankel_shiftsvd(const hankel_dense_t *H, hankel_svd_t *svd) {
    if (!H || !svd) return -1;
    /* Create shifted Hankel */
    hankel_dense_t *Hshift = hankel_dense_copy(H);
    hankel_shift(Hshift);
    int ret = hankel_svd(Hshift, svd);
    hankel_dense_free(Hshift);
    return ret;
}

double hankel_compare_norm(const hankel_dense_t *H1, const hankel_dense_t *H2,
                           int n_iter, double tol) {
    if (!H1 || !H2) return -1.0;
    size_t m = (H1->rows < H2->rows) ? H1->rows : H2->rows;
    size_t n = (H1->cols < H2->cols) ? H1->cols : H2->cols;
    if (m == 0 || n == 0) return 0.0;

    /* Build dense difference */
    double *diff = (double *)hankel_util_safe_malloc(m * n * sizeof(double));
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < m; i++) {
            double v1 = hankel_get(H1, i, j);
            double v2 = hankel_get(H2, i, j);
            diff[j * m + i] = v1 - v2;
        }
    }
    double *u = (double *)hankel_util_safe_calloc(m, sizeof(double));
    double *v = (double *)hankel_util_safe_calloc(n, sizeof(double));
    double norm = mat_norm_2(diff, m, n, n_iter, tol, u, v);
    free(diff);
    free(u);
    free(v);
    return norm;
}
