/**
 * @file state_space.c
 * @brief State-space model data structures and basic operations - implementation
 *
 * Implements matrix algebra (dense, column-major), Gaussian elimination,
 * eigenvalue computation (QR/Hessenberg), Lyapunov equation solver,
 * state-space model operations, polynomial arithmetic, and numerical
 * simulation (RK4).
 *
 * All algorithms are O(n^3) or better where feasible. Condition numbers
 * and numerical stability are considered via partial pivoting.
 *
 * Reference: Golub & Van Loan, "Matrix Computations" (2013)
 * Reference: Kailath, "Linear Systems" (1980)
 * Reference: Higham, "Functions of Matrices" (2008)
 */

#include "state_space.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * 1. Matrix allocation / deallocation
 * ========================================================================= */

matrix_t matrix_alloc(size_t rows, size_t cols) {
    matrix_t mat;
    mat.rows = rows;
    mat.cols = cols;
    mat.ld   = rows;
    mat.owned = 1;
    mat.data = (double *)calloc(rows * cols, sizeof(double));
    if (!mat.data) { mat.rows = mat.cols = mat.ld = 0; }
    return mat;
}

matrix_t matrix_view(double *data, size_t rows, size_t cols, size_t ld) {
    matrix_t mat;
    mat.data = data; mat.rows = rows; mat.cols = cols;
    mat.ld = ld; mat.owned = 0;
    return mat;
}

void matrix_free(matrix_t *mat) {
    if (mat && mat->owned && mat->data) { free(mat->data); mat->data = NULL; }
    if (mat) { mat->rows = mat->cols = mat->ld = 0; mat->owned = 0; }
}

matrix_t matrix_copy(const matrix_t *src) {
    matrix_t dst = matrix_alloc(src->rows, src->cols);
    if (!dst.data) return dst;
    for (size_t j = 0; j < src->cols; j++)
        for (size_t i = 0; i < src->rows; i++)
            matrix_set(&dst, i, j, matrix_get(src, i, j));
    return dst;
}

void matrix_zero(matrix_t *A) {
    if (!A || !A->data) return;
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++)
            matrix_set(A, i, j, 0.0);
}

/* =========================================================================
 * 2. Matrix arithmetic
 * ========================================================================= */

int matrix_add(const matrix_t *A, const matrix_t *B, matrix_t *C) {
    if (A->rows != B->rows || A->cols != B->cols ||
        C->rows != A->rows || C->cols != A->cols) return -1;
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++)
            matrix_set(C, i, j, matrix_get(A, i, j) + matrix_get(B, i, j));
    return 0;
}

int matrix_sub(const matrix_t *A, const matrix_t *B, matrix_t *C) {
    if (A->rows != B->rows || A->cols != B->cols ||
        C->rows != A->rows || C->cols != A->cols) return -1;
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++)
            matrix_set(C, i, j, matrix_get(A, i, j) - matrix_get(B, i, j));
    return 0;
}

int matrix_mul(const matrix_t *A, const matrix_t *B, matrix_t *C) {
    if (A->cols != B->rows || C->rows != A->rows || C->cols != B->cols)
        return -1;
    matrix_zero(C);
    for (size_t j = 0; j < B->cols; j++) {
        for (size_t k = 0; k < A->cols; k++) {
            double b_kj = matrix_get(B, k, j);
            if (fabs(b_kj) < 1e-30) continue;
            for (size_t i = 0; i < A->rows; i++) {
                double cur = matrix_get(C, i, j);
                matrix_set(C, i, j, cur + matrix_get(A, i, k) * b_kj);
            }
        }
    }
    return 0;
}

void matrix_scale(matrix_t *A, double alpha) {
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++)
            matrix_set(A, i, j, matrix_get(A, i, j) * alpha);
}

int matrix_transpose(const matrix_t *A, matrix_t *B) {
    if (B->rows != A->cols || B->cols != A->rows) return -1;
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++)
            matrix_set(B, j, i, matrix_get(A, i, j));
    return 0;
}

double matrix_frobenius_norm(const matrix_t *A) {
    double sum = 0.0;
    for (size_t j = 0; j < A->cols; j++)
        for (size_t i = 0; i < A->rows; i++) {
            double v = matrix_get(A, i, j); sum += v * v;
        }
    return sqrt(sum);
}

int matrix_set_identity(matrix_t *A) {
    if (A->rows != A->cols) return -1;
    matrix_zero(A);
    for (size_t i = 0; i < A->rows; i++) matrix_set(A, i, i, 1.0);
    return 0;
}

/* =========================================================================
 * 3. Gaussian elimination with partial pivoting (rank, solve, invert)
 * ========================================================================= */

size_t matrix_rank(const matrix_t *A, double tol) {
    matrix_t R = matrix_copy(A);
    if (!R.data) return 0;
    size_t m = R.rows, n = R.cols, rank = 0, col = 0;
    for (size_t row = 0; row < m && col < n; col++) {
        size_t pivot = row;
        double maxval = fabs(matrix_get(&R, row, col));
        for (size_t i = row + 1; i < m; i++) {
            double v = fabs(matrix_get(&R, i, col));
            if (v > maxval) { maxval = v; pivot = i; }
        }
        if (maxval < tol) continue;
        if (pivot != row) {
            for (size_t j = col; j < n; j++) {
                double tmp = matrix_get(&R, row, j);
                matrix_set(&R, row, j, matrix_get(&R, pivot, j));
                matrix_set(&R, pivot, j, tmp);
            }
        }
        double pv = matrix_get(&R, row, col);
        for (size_t i = row + 1; i < m; i++) {
            double factor = matrix_get(&R, i, col) / pv;
            if (fabs(factor) < tol) continue;
            for (size_t j = col; j < n; j++) {
                matrix_set(&R, i, j,
                    matrix_get(&R, i, j) - factor * matrix_get(&R, row, j));
            }
        }
        rank++; row++;
    }
    matrix_free(&R);
    return rank;
}

int matrix_solve(matrix_t *A, matrix_t *b, matrix_t *x) {
    size_t n = A->rows;
    if (A->cols != n || b->rows != n || b->cols != 1 ||
        x->rows != n || x->cols != 1) return -1;
    for (size_t col = 0; col < n; col++) {
        size_t pivot = col;
        double maxv = fabs(matrix_get(A, col, col));
        for (size_t i = col + 1; i < n; i++) {
            double v = fabs(matrix_get(A, i, col));
            if (v > maxv) { maxv = v; pivot = i; }
        }
        if (maxv < 1e-15) return -1;
        if (pivot != col) {
            for (size_t j = col; j < n; j++) {
                double t = matrix_get(A, col, j);
                matrix_set(A, col, j, matrix_get(A, pivot, j));
                matrix_set(A, pivot, j, t);
            }
            double tb = matrix_get(b, col, 0);
            matrix_set(b, col, 0, matrix_get(b, pivot, 0));
            matrix_set(b, pivot, 0, tb);
        }
        for (size_t i = col + 1; i < n; i++) {
            double factor = matrix_get(A, i, col) / matrix_get(A, col, col);
            if (fabs(factor) < 1e-15) continue;
            for (size_t j = col; j < n; j++) {
                matrix_set(A, i, j,
                    matrix_get(A, i, j) - factor * matrix_get(A, col, j));
            }
            matrix_set(b, i, 0,
                matrix_get(b, i, 0) - factor * matrix_get(b, col, 0));
        }
    }
    for (int i = (int)n - 1; i >= 0; i--) {
        double sum = matrix_get(b, i, 0);
        for (size_t j = i + 1; j < n; j++)
            sum -= matrix_get(A, i, j) * matrix_get(x, j, 0);
        matrix_set(x, i, 0, sum / matrix_get(A, i, i));
    }
    return 0;
}

int matrix_invert(matrix_t *A, matrix_t *inv) {
    size_t n = A->rows;
    if (A->cols != n || inv->rows != n || inv->cols != n) return -1;
    matrix_set_identity(inv);
    for (size_t col = 0; col < n; col++) {
        size_t pivot = col;
        double maxv = fabs(matrix_get(A, col, col));
        for (size_t i = col + 1; i < n; i++) {
            double v = fabs(matrix_get(A, i, col));
            if (v > maxv) { maxv = v; pivot = i; }
        }
        if (maxv < 1e-15) return -1;
        if (pivot != col) {
            for (size_t j = 0; j < n; j++) {
                double ta = matrix_get(A, col, j);
                matrix_set(A, col, j, matrix_get(A, pivot, j));
                matrix_set(A, pivot, j, ta);
                double ti = matrix_get(inv, col, j);
                matrix_set(inv, col, j, matrix_get(inv, pivot, j));
                matrix_set(inv, pivot, j, ti);
            }
        }
        double pv = matrix_get(A, col, col);
        for (size_t j = 0; j < n; j++) {
            matrix_set(A, col, j, matrix_get(A, col, j) / pv);
            matrix_set(inv, col, j, matrix_get(inv, col, j) / pv);
        }
        for (size_t i = 0; i < n; i++) {
            if (i == col) continue;
            double factor = matrix_get(A, i, col);
            if (fabs(factor) < 1e-15) continue;
            for (size_t j = 0; j < n; j++) {
                matrix_set(A, i, j,
                    matrix_get(A, i, j) - factor * matrix_get(A, col, j));
                matrix_set(inv, i, j,
                    matrix_get(inv, i, j) - factor * matrix_get(inv, col, j));
            }
        }
    }
    return 0;
}

/* =========================================================================
 * 4. Hessenberg reduction for eigenvalue computation
 * ========================================================================= */

static void hessenberg_reduce(matrix_t *A) {
    size_t n = A->rows;
    if (n <= 2) return;
    for (size_t k = 0; k < n - 2; k++) {
        double xnorm = 0.0;
        for (size_t i = k + 1; i < n; i++) {
            double v = matrix_get(A, i, k); xnorm += v * v;
        }
        xnorm = sqrt(xnorm);
        if (xnorm < 1e-15) continue;
        double alpha = matrix_get(A, k + 1, k);
        double sign_a = (alpha > 0) ? 1.0 : -1.0;
        double *v = (double *)malloc((n - k - 1) * sizeof(double));
        v[0] = 1.0;
        double denom = alpha + sign_a * xnorm;
        if (fabs(denom) < 1e-15) { free(v); continue; }
        for (size_t i = k + 2; i < n; i++)
            v[i - k - 1] = matrix_get(A, i, k) / denom;
        double vsq = 1.0;
        for (size_t i = 1; i < n - k - 1; i++) vsq += v[i] * v[i];
        double tau = 2.0 / vsq;
        /* Left multiply: A = (I - tau v v^T) A */
        for (size_t j = k; j < n; j++) {
            double dot = matrix_get(A, k + 1, j);
            for (size_t i = 2; i < n - k; i++)
                dot += v[i - 1] * matrix_get(A, k + i, j);
            dot *= tau;
            matrix_set(A, k + 1, j, matrix_get(A, k + 1, j) - dot);
            for (size_t i = 2; i < n - k; i++)
                matrix_set(A, k + i, j,
                    matrix_get(A, k + i, j) - dot * v[i - 1]);
        }
        /* Right multiply: A = A (I - tau v v^T) */
        for (size_t i = 0; i < n; i++) {
            double dot = matrix_get(A, i, k + 1);
            for (size_t j = 2; j < n - k; j++)
                dot += matrix_get(A, i, k + j) * v[j - 1];
            dot *= tau;
            matrix_set(A, i, k + 1, matrix_get(A, i, k + 1) - dot);
            for (size_t j = 2; j < n - k; j++)
                matrix_set(A, i, k + j,
                    matrix_get(A, i, k + j) - dot * v[j - 1]);
        }
        free(v);
    }
}

/* Single-shift QR step on upper Hessenberg matrix */
static int qr_shift_step(matrix_t *H, size_t n) {
    if (n < 2) return 1;
    double shift = matrix_get(H, n - 1, n - 1);
    for (size_t i = 0; i < n; i++)
        matrix_set(H, i, i, matrix_get(H, i, i) - shift);
    /* Givens rotations to restore Hessenberg form */
    for (size_t k = 0; k < n - 1; k++) {
        double a = matrix_get(H, k, k);
        double b = matrix_get(H, k + 1, k);
        double r = sqrt(a * a + b * b);
        if (r < 1e-15) continue;
        double c = a / r, s = b / r;
        /* Apply rotation to columns k..n-1 */
        for (size_t j = k; j < n; j++) {
            double h1 = c * matrix_get(H, k, j) + s * matrix_get(H, k + 1, j);
            double h2 = -s * matrix_get(H, k, j) + c * matrix_get(H, k + 1, j);
            matrix_set(H, k, j, h1);
            matrix_set(H, k + 1, j, h2);
        }
        /* Apply rotation to rows 0..k+1 */
        for (size_t i = 0; i <= k + 1 && i < n; i++) {
            double h1 = c * matrix_get(H, i, k) + s * matrix_get(H, i, k + 1);
            double h2 = -s * matrix_get(H, i, k) + c * matrix_get(H, i, k + 1);
            matrix_set(H, i, k, h1);
            matrix_set(H, i, k + 1, h2);
        }
    }
    for (size_t i = 0; i < n; i++)
        matrix_set(H, i, i, matrix_get(H, i, i) + shift);
    return 0;
}

/* Extract eigenvalues from quasi-triangular Hessenberg form */
static void extract_eigenvalues(const matrix_t *H, double *real, double *imag) {
    size_t n = H->rows, i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(matrix_get(H, i + 1, i)) > 1e-14) {
            double a = matrix_get(H, i, i);
            double b = matrix_get(H, i, i + 1);
            double c = matrix_get(H, i + 1, i);
            double d = matrix_get(H, i + 1, i + 1);
            double tr = a + d, det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            real[i] = tr / 2.0;
            imag[i] = (disc >= 0) ? 0.0 : sqrt(-disc) / 2.0;
            real[i + 1] = real[i];
            imag[i + 1] = -imag[i];
            i += 2;
        } else {
            real[i] = matrix_get(H, i, i);
            imag[i] = 0.0;
            i++;
        }
    }
}

int matrix_eigenvalues(matrix_t *A, double *eig_real, double *eig_imag,
                       size_t max_iter) {
    size_t n = A->rows;
    if (A->cols != n) return -1;
    matrix_t H = matrix_copy(A);
    if (!H.data) return -1;
    hessenberg_reduce(&H);
    for (size_t iter = 0; iter < max_iter; iter++) {
        int converged = 1;
        for (size_t i = n - 1; i > 0; i--) {
            double sub = fabs(matrix_get(&H, i, i - 1));
            if (sub > 1e-14 * (fabs(matrix_get(&H, i - 1, i - 1))
                               + fabs(matrix_get(&H, i, i)))) {
                converged = 0; break;
            }
        }
        if (converged) break;
        qr_shift_step(&H, n);
    }
    extract_eigenvalues(&H, eig_real, eig_imag);
    matrix_free(&H);
    return 0;
}

int matrix_is_hurwitz(const matrix_t *A, double tol, size_t max_iter) {
    size_t n = A->rows;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    int ret = matrix_eigenvalues(&Ac, er, ei, max_iter);
    matrix_free(&Ac);
    if (ret != 0) { free(er); free(ei); return -1; }
    int hurwitz = 1;
    for (size_t i = 0; i < n; i++) {
        if (er[i] > -tol) { hurwitz = 0; break; }
    }
    free(er); free(ei);
    return hurwitz;
}

int matrix_is_schur(const matrix_t *A, double tol, size_t max_iter) {
    size_t n = A->rows;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    int ret = matrix_eigenvalues(&Ac, er, ei, max_iter);
    matrix_free(&Ac);
    if (ret != 0) { free(er); free(ei); return -1; }
    int schur = 1;
    for (size_t i = 0; i < n; i++) {
        double mag = sqrt(er[i] * er[i] + ei[i] * ei[i]);
        if (mag > 1.0 - tol) { schur = 0; break; }
    }
    free(er); free(ei);
    return schur;
}

/* =========================================================================
 * 5. Lyapunov equation solver (Kronecker product method)
 *    Solves: A P + P A^T + Q = 0  (continuous-time)
 *    Solves: A P A^T - P + Q = 0  (discrete-time)
 * ========================================================================= */

int lyapunov_solve_ct(const matrix_t *A, const matrix_t *Q, matrix_t *P) {
    size_t n = A->rows;
    if (A->cols != n || Q->rows != n || Q->cols != n ||
        P->rows != n || P->cols != n) return -1;
    size_t n2 = n * n;
    matrix_t M = matrix_alloc(n2, n2);
    matrix_t b = matrix_alloc(n2, 1);
    matrix_t x = matrix_alloc(n2, 1);
    if (!M.data || !b.data || !x.data) {
        matrix_free(&M); matrix_free(&b); matrix_free(&x); return -1;
    }
    /* M = I?A + A?I (Kronecker sum) */
    matrix_zero(&M);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            /* I?A: contributes A to diagonal blocks */
            if (i == j) {
                for (size_t r = 0; r < n; r++) {
                    for (size_t c = 0; c < n; c++) {
                        size_t row = i * n + r, col = j * n + c;
                        double v = matrix_get(&M, row, col) + matrix_get(A, r, c);
                        matrix_set(&M, row, col, v);
                    }
                }
            }
            /* A?I: contributes A(i,j)*I to block (i,j) */
            double a_ij = matrix_get(A, i, j);
            if (fabs(a_ij) > 1e-30) {
                for (size_t k = 0; k < n; k++) {
                    size_t row = i * n + k, col = j * n + k;
                    double v = matrix_get(&M, row, col) + a_ij;
                    matrix_set(&M, row, col, v);
                }
            }
        }
    }
    /* b = -vec(Q) */
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(&b, j * n + i, 0, -matrix_get(Q, i, j));
    int ret = matrix_solve(&M, &b, &x);
    /* Un-vectorize: P(i,j) = vec(P)_{j*n+i} */
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(P, i, j, matrix_get(&x, j * n + i, 0));
    matrix_free(&M); matrix_free(&b); matrix_free(&x);
    return ret;
}

int lyapunov_solve_dt(const matrix_t *A, const matrix_t *Q, matrix_t *P) {
    size_t n = A->rows;
    if (A->cols != n || Q->rows != n || Q->cols != n ||
        P->rows != n || P->cols != n) return -1;
    size_t n2 = n * n;
    matrix_t M = matrix_alloc(n2, n2);
    matrix_t b = matrix_alloc(n2, 1);
    matrix_t x = matrix_alloc(n2, 1);
    if (!M.data || !b.data || !x.data) {
        matrix_free(&M); matrix_free(&b); matrix_free(&x); return -1;
    }
    /* M = A?A - I */
    matrix_set_identity(&M);
    matrix_scale(&M, -1.0);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double a_ij = matrix_get(A, i, j);
            if (fabs(a_ij) < 1e-30) continue;
            for (size_t r = 0; r < n; r++) {
                for (size_t c = 0; c < n; c++) {
                    size_t row = i * n + r, col = j * n + c;
                    double v = matrix_get(&M, row, col) + a_ij * matrix_get(A, r, c);
                    matrix_set(&M, row, col, v);
                }
            }
        }
    }
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(&b, j * n + i, 0, -matrix_get(Q, i, j));
    int ret = matrix_solve(&M, &b, &x);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(P, i, j, matrix_get(&x, j * n + i, 0));
    matrix_free(&M); matrix_free(&b); matrix_free(&x);
    return ret;
}

/* =========================================================================
 * 6. State-space model operations
 * ========================================================================= */

ss_model_t ss_model_alloc(size_t n, size_t m, size_t p) {
    ss_model_t sys;
    sys.n = n; sys.m = m; sys.p = p; sys.is_dt = 0;
    sys.A = matrix_alloc(n, n);
    sys.B = matrix_alloc(n, m);
    sys.C = matrix_alloc(p, n);
    sys.D = matrix_alloc(p, m);
    return sys;
}

void ss_model_free(ss_model_t *sys) {
    if (!sys) return;
    matrix_free(&sys->A); matrix_free(&sys->B);
    matrix_free(&sys->C); matrix_free(&sys->D);
    sys->n = sys->m = sys->p = 0;
}

/* Leverrier-Faddeev algorithm for SISO tf conversion */
int ss_to_tf_siso(const ss_model_t *sys, polynomial_t *num, polynomial_t *den) {
    if (sys->m != 1 || sys->p != 1) return -1;
    size_t n = sys->n;
    /* Leverrier: compute characteristic polynomial coefficients a[k] */
    double *a = (double *)calloc(n + 1, sizeof(double));
    a[n] = 1.0;  /* monic */
    matrix_t I_mat = matrix_alloc(n, n);
    matrix_set_identity(&I_mat);
    matrix_t Ak = matrix_copy(&I_mat);
    matrix_t tmp = matrix_alloc(n, n);
    for (size_t k = 1; k <= n; k++) {
        matrix_mul(&sys->A, &Ak, &tmp);
        double tr = 0.0;
        for (size_t i = 0; i < n; i++) tr += matrix_get(&tmp, i, i);
        a[n - k] = -tr / (double)k;
        /* A_k = A * A_{k-1} + a_{n-k} * I */
        matrix_t aI = matrix_copy(&I_mat);
        matrix_scale(&aI, a[n - k]);
        matrix_t sum = matrix_alloc(n, n);
        matrix_add(&tmp, &aI, &sum);
        matrix_t sw = Ak; Ak = sum; sum = sw;
        matrix_free(&aI); matrix_free(&sum);
    }
    /* Denominator: descending coefficients */
    for (size_t i = 0; i <= n; i++) den->coeff[i] = a[n - i];
    /* Numerator via Markov parameters */
    double *h = (double *)malloc((n + 1) * sizeof(double));
    h[0] = matrix_get(&sys->D, 0, 0);
    matrix_t A_pow = matrix_copy(&I_mat);
    matrix_t A_next = matrix_alloc(n, n);
    for (size_t k = 1; k <= n; k++) {
        matrix_t AkB = matrix_alloc(n, 1);
        matrix_mul(&A_pow, &sys->B, &AkB);
        matrix_t hk = matrix_alloc(1, 1);
        matrix_mul(&sys->C, &AkB, &hk);
        h[k] = matrix_get(&hk, 0, 0);
        matrix_free(&AkB); matrix_free(&hk);
        if (k < n) {
            matrix_mul(&A_pow, &sys->A, &A_next);
            matrix_t sw = A_pow; A_pow = A_next; A_next = sw;
        }
    }
    /* num(s) = ?_{k=0}^{n} h_0 a[k] + ?_{k=1}^n h[k] shifts */
    double *num_asc = (double *)calloc(n + 1, sizeof(double));
    for (size_t d = 0; d <= n; d++) {
        num_asc[d] = h[0] * a[d];
        for (size_t k = 1; k <= n; k++) {
            if (d + k <= n) num_asc[d] += h[k] * a[d + k];
        }
    }
    for (size_t i = 0; i <= n; i++) num->coeff[i] = num_asc[n - i];
    free(a); free(h); free(num_asc);
    matrix_free(&I_mat); matrix_free(&Ak); matrix_free(&tmp);
    matrix_free(&A_pow); matrix_free(&A_next);
    return 0;
}

/* Matrix exponential via Taylor series + scaling & squaring */
void matrix_exp_taylor(const matrix_t *A, double t, matrix_t *expAt) {
    size_t n = A->rows;
    double normA = 0.0;
    for (size_t i = 0; i < n; i++) {
        double rs = 0.0;
        for (size_t j = 0; j < n; j++) rs += fabs(matrix_get(A, i, j));
        if (rs > normA) normA = rs;
    }
    int scale = (normA * fabs(t) > 1.0) ?
        (int)ceil(log2(normA * fabs(t))) + 1 : 0;
    double ts = t / (double)(1 << scale);
    matrix_t As = matrix_copy(A);
    matrix_scale(&As, ts);
    matrix_t I_mat = matrix_alloc(n, n);
    matrix_set_identity(&I_mat);
    matrix_t result = matrix_copy(&I_mat);
    matrix_t term = matrix_copy(&I_mat);
    matrix_t next = matrix_alloc(n, n);
    for (int k = 1; k <= 25; k++) {
        matrix_mul(&term, &As, &next);
        /* term = next / k */
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(&term, i, j, matrix_get(&next, i, j) / (double)k);
        /* result += term */
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(&result, i, j,
                    matrix_get(&result, i, j) + matrix_get(&term, i, j));
    }
    /* Squaring */
    matrix_t sq = matrix_alloc(n, n);
    for (int s = 0; s < scale; s++) {
        matrix_mul(&result, &result, &sq);
        matrix_t sw = result; result = sq; sq = sw;
    }
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(expAt, i, j, matrix_get(&result, i, j));
    matrix_free(&As); matrix_free(&I_mat);
    matrix_free(&result); matrix_free(&term);
    matrix_free(&next); matrix_free(&sq);
}

double ss_impulse_response(const ss_model_t *sys, double t) {
    if (sys->m != 1 || sys->p != 1) return 0.0;
    size_t n = sys->n;
    matrix_t expAt  = matrix_alloc(n, n);
    matrix_t expAB  = matrix_alloc(n, 1);
    matrix_t result = matrix_alloc(1, 1);
    matrix_exp_taylor(&sys->A, t, &expAt);
    matrix_mul(&expAt, &sys->B, &expAB);
    matrix_mul(&sys->C, &expAB, &result);
    double h = matrix_get(&result, 0, 0);
    if (t == 0.0) h += matrix_get(&sys->D, 0, 0);
    matrix_free(&expAt); matrix_free(&expAB); matrix_free(&result);
    return h;
}

int ss_simulate_rk4(const ss_model_t *sys, const double *x0,
                    const double *u, double t0, double tf,
                    size_t n_steps, matrix_t *x_out, matrix_t *y_out) {
    size_t n = sys->n, m = sys->m, p = sys->p;
    if (x_out->rows != n_steps + 1 || x_out->cols != n) return -1;
    if (y_out->rows != n_steps + 1 || y_out->cols != p) return -1;
    double dt = (tf - t0) / (double)n_steps;
    double *x = (double *)malloc(n * sizeof(double));
    double *k1 = (double *)malloc(n * sizeof(double));
    double *k2 = (double *)malloc(n * sizeof(double));
    double *k3 = (double *)malloc(n * sizeof(double));
    double *k4 = (double *)malloc(n * sizeof(double));
    double *xt = (double *)malloc(n * sizeof(double));
    memcpy(x, x0, n * sizeof(double));
    for (size_t i = 0; i < n; i++) matrix_set(x_out, 0, i, x[i]);
    for (size_t jj = 0; jj < p; jj++) {
        double yj = 0.0;
        for (size_t ii = 0; ii < n; ii++) yj += matrix_get(&sys->C, jj, ii) * x[ii];
        for (size_t ii = 0; ii < m; ii++) yj += matrix_get(&sys->D, jj, ii) * u[ii];
        matrix_set(y_out, 0, jj, yj);
    }
    for (size_t step = 0; step < n_steps; step++) {
        const double *uc = u + step * m;
        const double *un = u + (step + 1) * m;
        /* k1 = f(x, uc) */
        for (size_t i = 0; i < n; i++) {
            double d = 0.0;
            for (size_t j = 0; j < n; j++) d += matrix_get(&sys->A, i, j) * x[j];
            for (size_t j = 0; j < m; j++) d += matrix_get(&sys->B, i, j) * uc[j];
            k1[i] = d;
        }
        for (size_t i = 0; i < n; i++) xt[i] = x[i] + 0.5 * dt * k1[i];
        /* k2 */
        for (size_t i = 0; i < n; i++) {
            double d = 0.0;
            for (size_t j = 0; j < n; j++) d += matrix_get(&sys->A, i, j) * xt[j];
            for (size_t j = 0; j < m; j++) d += matrix_get(&sys->B, i, j) * 0.5 * (uc[j] + un[j]);
            k2[i] = d;
        }
        for (size_t i = 0; i < n; i++) xt[i] = x[i] + 0.5 * dt * k2[i];
        /* k3 */
        for (size_t i = 0; i < n; i++) {
            double d = 0.0;
            for (size_t j = 0; j < n; j++) d += matrix_get(&sys->A, i, j) * xt[j];
            for (size_t j = 0; j < m; j++) d += matrix_get(&sys->B, i, j) * 0.5 * (uc[j] + un[j]);
            k3[i] = d;
        }
        for (size_t i = 0; i < n; i++) xt[i] = x[i] + dt * k3[i];
        /* k4 */
        for (size_t i = 0; i < n; i++) {
            double d = 0.0;
            for (size_t j = 0; j < n; j++) d += matrix_get(&sys->A, i, j) * xt[j];
            for (size_t j = 0; j < m; j++) d += matrix_get(&sys->B, i, j) * un[j];
            k4[i] = d;
        }
        for (size_t i = 0; i < n; i++)
            x[i] += dt / 6.0 * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
        for (size_t i = 0; i < n; i++) matrix_set(x_out, step + 1, i, x[i]);
        for (size_t jj = 0; jj < p; jj++) {
            double yj = 0.0;
            for (size_t ii = 0; ii < n; ii++) yj += matrix_get(&sys->C, jj, ii) * x[ii];
            for (size_t ii = 0; ii < m; ii++) yj += matrix_get(&sys->D, jj, ii) * un[ii];
            matrix_set(y_out, step + 1, jj, yj);
        }
    }
    free(x); free(k1); free(k2); free(k3); free(k4); free(xt);
    return 0;
}

void ss_model_print(const ss_model_t *sys) {
    printf("State-space: n=%zu m=%zu p=%zu %s\n",
           sys->n, sys->m, sys->p, sys->is_dt ? "DT" : "CT");
    printf("A (%zux%zu):\n", sys->n, sys->n);
    for (size_t i = 0; i < sys->n; i++) {
        printf("  ");
        for (size_t j = 0; j < sys->n; j++)
            printf("% 8.4f ", matrix_get(&sys->A, i, j));
        printf("\n");
    }
    printf("B (%zux%zu):\n", sys->n, sys->m);
    for (size_t i = 0; i < sys->n; i++) {
        printf("  ");
        for (size_t j = 0; j < sys->m; j++)
            printf("% 8.4f ", matrix_get(&sys->B, i, j));
        printf("\n");
    }
    printf("C (%zux%zu):\n", sys->p, sys->n);
    for (size_t i = 0; i < sys->p; i++) {
        printf("  ");
        for (size_t j = 0; j < sys->n; j++)
            printf("% 8.4f ", matrix_get(&sys->C, i, j));
        printf("\n");
    }
    printf("D (%zux%zu):\n", sys->p, sys->m);
    for (size_t i = 0; i < sys->p; i++) {
        printf("  ");
        for (size_t j = 0; j < sys->m; j++)
            printf("% 8.4f ", matrix_get(&sys->D, i, j));
        printf("\n");
    }
}

/* =========================================================================
 * 7. Polynomial operations
 * ========================================================================= */

polynomial_t polynomial_alloc(size_t degree) {
    polynomial_t p;
    p.degree = degree;
    p.coeff = (double *)calloc(degree + 1, sizeof(double));
    return p;
}

void polynomial_free(polynomial_t *p) {
    if (p && p->coeff) { free(p->coeff); p->coeff = NULL; }
    if (p) p->degree = 0;
}

double polynomial_eval(const polynomial_t *p, double x) {
    if (!p || !p->coeff) return 0.0;
    if (p->degree == 0) return p->coeff[0];
    double result = p->coeff[0];
    for (size_t i = 1; i <= p->degree; i++)
        result = result * x + p->coeff[i];
    return result;
}

void polynomial_mul(const polynomial_t *p, const polynomial_t *q, polynomial_t *r) {
    size_t d = p->degree + q->degree;
    for (size_t i = 0; i <= d; i++) r->coeff[i] = 0.0;
    for (size_t i = 0; i <= p->degree; i++)
        for (size_t j = 0; j <= q->degree; j++)
            r->coeff[i + j] += p->coeff[i] * q->coeff[j];
}

int polynomial_add(const polynomial_t *p, const polynomial_t *q, polynomial_t *r) {
    size_t maxd = (p->degree > q->degree) ? p->degree : q->degree;
    if (r->degree < maxd) return -1;
    for (size_t i = 0; i <= maxd; i++) {
        r->coeff[i] = 0.0;
        if (i <= p->degree) r->coeff[i] += p->coeff[i];
        if (i <= q->degree) r->coeff[i] += q->coeff[i];
    }
    return 0;
}

/* Polynomial roots via companion matrix eigenvalues */
int polynomial_roots(const polynomial_t *p, double *roots_real,
                     double *roots_imag) {
    size_t d = p->degree;
    if (d == 0) return -1;
    matrix_t comp = matrix_alloc(d, d);
    matrix_zero(&comp);
    for (size_t i = 0; i < d - 1; i++)
        matrix_set(&comp, i, i + 1, 1.0);
    for (size_t j = 0; j < d; j++)
        matrix_set(&comp, d - 1, j, -p->coeff[d - j] / p->coeff[0]);
    int ret = matrix_eigenvalues(&comp, roots_real, roots_imag, 100 * d);
    matrix_free(&comp);
    return ret;
}

/* =========================================================================
 * 8. Library version
 * ========================================================================= */

const char *mini_minimal_realization_version(void) {
    return "1.0.1";
}
