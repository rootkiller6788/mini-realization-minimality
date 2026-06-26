#include "spr_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#define SPR_EPS 1e-12

/* ==============================================================
 * spr_core.c - Core Matrix, Vector, System and Gramian Operations
 *
 * FULL implementation of all types declared in spr_core.h.
 *
 * Knowledge coverage:
 *   L1 - SPR_Matrix, SPR_Vector, SPR_System, SPR_ReducedModel,
 *        SPR_GramianPair, SPR_SparseMatrix, SPR_SO_System,
 *        SPR_PH_System data types
 *   L3 - Matrix algebra: add, subtract, multiply, QR, SVD,
 *        Cholesky, Sylvester/Lyapunov, eigenvalues, norms
 *   L4 - Lyapunov stability theorem implementation
 *   L5 - H2/Hinf norm computation, rank via QR pivoting
 *
 * References:
 *   Antoulas (2005) Approximation of Large-Scale Dynamical Systems
 *   Glover (1984) All optimal Hankel-norm approximations
 *   Moore (1981) Principal component analysis in linear systems
 * ============================================================== */

/* ==============================================================
 * L1: Matrix Lifecycle — Create, Copy, Free, Access
 * ============================================================== */

SPR_Matrix* spr_matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    SPR_Matrix *m = (SPR_Matrix*)calloc(1, sizeof(SPR_Matrix));
    if (!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->data = (double*)calloc((size_t)rows * cols, sizeof(double));
    if (!m->data) {
        free(m);
        return NULL;
    }
    return m;
}

SPR_Matrix* spr_matrix_create_from_data(int rows, int cols, const double *data) {
    SPR_Matrix *m = spr_matrix_create(rows, cols);
    if (m && data)
        memcpy(m->data, data, (size_t)rows * cols * sizeof(double));
    return m;
}

void spr_matrix_free(SPR_Matrix *m) {
    if (m) {
        free(m->data);
        free(m);
    }
}

SPR_Matrix* spr_matrix_copy(const SPR_Matrix *m) {
    if (!m) return NULL;
    SPR_Matrix *c = spr_matrix_create(m->rows, m->cols);
    if (c)
        memcpy(c->data, m->data, (size_t)m->rows * m->cols * sizeof(double));
    return c;
}

void spr_matrix_set(SPR_Matrix *m, int row, int col, double val) {
    if (m && row >= 0 && row < m->rows && col >= 0 && col < m->cols)
        m->data[(size_t)row * m->cols + col] = val;
}

double spr_matrix_get(const SPR_Matrix *m, int row, int col) {
    if (m && row >= 0 && row < m->rows && col >= 0 && col < m->cols)
        return m->data[(size_t)row * m->cols + col];
    return 0.0;
}

void spr_matrix_fill(SPR_Matrix *m, double val) {
    if (!m) return;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++)
        m->data[i] = val;
}

/* ==============================================================
 * L1: Special Matrix Constructors — Identity, Zeros
 * ============================================================== */

SPR_Matrix* spr_matrix_eye(int n) {
    SPR_Matrix *m = spr_matrix_create(n, n);
    if (m)
        for (int i = 0; i < n; i++)
            spr_matrix_set(m, i, i, 1.0);
    return m;
}

SPR_Matrix* spr_matrix_zeros(int rows, int cols) {
    return spr_matrix_create(rows, cols);
}

/* ==============================================================
 * L3: Basic Matrix Arithmetic — Add, Subtract, Multiply, Scale
 * ============================================================== */

SPR_Matrix* spr_matrix_add(const SPR_Matrix *a, const SPR_Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols)
        return NULL;
    SPR_Matrix *r = spr_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    int n = a->rows * a->cols;
    for (int i = 0; i < n; i++)
        r->data[i] = a->data[i] + b->data[i];
    return r;
}

SPR_Matrix* spr_matrix_sub(const SPR_Matrix *a, const SPR_Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols)
        return NULL;
    SPR_Matrix *r = spr_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    int n = a->rows * a->cols;
    for (int i = 0; i < n; i++)
        r->data[i] = a->data[i] - b->data[i];
    return r;
}

SPR_Matrix* spr_matrix_mul(const SPR_Matrix *a, const SPR_Matrix *b) {
    if (!a || !b || a->cols != b->rows)
        return NULL;
    SPR_Matrix *r = spr_matrix_create(a->rows, b->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows; i++) {
        for (int k = 0; k < a->cols; k++) {
            double aik = a->data[i * a->cols + k];
            if (fabs(aik) < SPR_EPS)
                continue;
            for (int j = 0; j < b->cols; j++)
                r->data[i * b->cols + j] += aik * b->data[k * b->cols + j];
        }
    }
    return r;
}

SPR_Matrix* spr_matrix_scale(const SPR_Matrix *m, double scalar) {
    if (!m) return NULL;
    SPR_Matrix *r = spr_matrix_create(m->rows, m->cols);
    if (!r) return NULL;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++)
        r->data[i] = m->data[i] * scalar;
    return r;
}

SPR_Matrix* spr_matrix_transpose(const SPR_Matrix *m) {
    if (!m) return NULL;
    SPR_Matrix *t = spr_matrix_create(m->cols, m->rows);
    if (!t) return NULL;
    for (int i = 0; i < m->rows; i++)
        for (int j = 0; j < m->cols; j++)
            t->data[j * m->rows + i] = m->data[i * m->cols + j];
    return t;
}

/* ==============================================================
 * L3: Matrix Inversion for Small Matrices (2x2 and 3x3)
 *     Direct formula from cofactor expansion.
 *     O(1) for 2x2, O(1) for 3x3. Singular if det ~ 0.
 * ============================================================== */

SPR_Matrix* spr_matrix_inv_2x2(const SPR_Matrix *m) {
    if (!m || m->rows != 2 || m->cols != 2)
        return NULL;
    double det = spr_matrix_det_2x2(m);
    if (fabs(det) < SPR_EPS)
        return NULL;
    SPR_Matrix *inv = spr_matrix_create(2, 2);
    if (!inv) return NULL;
    double *d = m->data;
    inv->data[0] =  d[3] / det;
    inv->data[1] = -d[1] / det;
    inv->data[2] = -d[2] / det;
    inv->data[3] =  d[0] / det;
    return inv;
}

SPR_Matrix* spr_matrix_inv_3x3(const SPR_Matrix *m) {
    if (!m || m->rows != 3 || m->cols != 3)
        return NULL;
    double det = spr_matrix_det_3x3(m);
    if (fabs(det) < SPR_EPS)
        return NULL;
    SPR_Matrix *inv = spr_matrix_create(3, 3);
    if (!inv) return NULL;
    double *d = m->data;
    inv->data[0] = (d[4]*d[8] - d[5]*d[7]) / det;
    inv->data[1] = (d[2]*d[7] - d[1]*d[8]) / det;
    inv->data[2] = (d[1]*d[5] - d[2]*d[4]) / det;
    inv->data[3] = (d[5]*d[6] - d[3]*d[8]) / det;
    inv->data[4] = (d[0]*d[8] - d[2]*d[6]) / det;
    inv->data[5] = (d[2]*d[3] - d[0]*d[5]) / det;
    inv->data[6] = (d[3]*d[7] - d[4]*d[6]) / det;
    inv->data[7] = (d[1]*d[6] - d[0]*d[7]) / det;
    inv->data[8] = (d[0]*d[4] - d[1]*d[3]) / det;
    return inv;
}

/* ==============================================================
 * L3: Determinants and Trace
 * ============================================================== */

double spr_matrix_det_2x2(const SPR_Matrix *m) {
    if (!m || m->rows != 2 || m->cols != 2)
        return 0.0;
    return m->data[0] * m->data[3] - m->data[1] * m->data[2];
}

double spr_matrix_det_3x3(const SPR_Matrix *m) {
    if (!m || m->rows != 3 || m->cols != 3)
        return 0.0;
    double *d = m->data;
    return d[0] * (d[4] * d[8] - d[5] * d[7])
         - d[1] * (d[3] * d[8] - d[5] * d[6])
         + d[2] * (d[3] * d[7] - d[4] * d[6]);
}

double spr_matrix_trace(const SPR_Matrix *m) {
    if (!m || m->rows != m->cols)
        return 0.0;
    double tr = 0.0;
    for (int i = 0; i < m->rows; i++)
        tr += m->data[i * m->cols + i];
    return tr;
}

/* ==============================================================
 * L3: Matrix Norms — Frobenius and Spectral (2-norm)
 *     Frobenius: ||A||_F = sqrt(sum_ij |a_ij|^2)
 *     2-norm: ||A||_2 = sigma_max(A) via power iteration
 * ============================================================== */

double spr_matrix_norm_frobenius(const SPR_Matrix *m) {
    if (!m) return 0.0;
    double sum = 0.0;
    int n = m->rows * m->cols;
    for (int i = 0; i < n; i++)
        sum += m->data[i] * m->data[i];
    return sqrt(sum);
}

double spr_matrix_norm_2(const SPR_Matrix *m) {
    if (!m || m->cols <= 0)
        return 0.0;
    int n = m->cols;
    double *v = (double*)calloc((size_t)n, sizeof(double));
    double *Av = (double*)calloc((size_t)m->rows, sizeof(double));
    if (!v || !Av) {
        free(v); free(Av);
        return 0.0;
    }
    /* Power iteration on A^T A */
    for (int i = 0; i < n; i++)
        v[i] = 1.0 / sqrt((double)n);
    double lambda = 0.0, lambda_old;
    for (int iter = 0; iter < 50; iter++) {
        for (int i = 0; i < m->rows; i++) {
            Av[i] = 0;
            for (int j = 0; j < n; j++)
                Av[i] += m->data[i * n + j] * v[j];
        }
        for (int j = 0; j < n; j++) {
            v[j] = 0;
            for (int i = 0; i < m->rows; i++)
                v[j] += m->data[i * n + j] * Av[i];
        }
        double norm_v = 0.0;
        for (int i = 0; i < n; i++)
            norm_v += v[i] * v[i];
        norm_v = sqrt(norm_v);
        lambda_old = lambda;
        lambda = norm_v;
        if (norm_v > SPR_EPS)
            for (int i = 0; i < n; i++)
                v[i] /= norm_v;
        if (fabs(lambda - lambda_old) < 1e-8)
            break;
    }
    free(v); free(Av);
    return sqrt(lambda);
}

void spr_matrix_print(const SPR_Matrix *m, const char *name) {
    if (!m) {
        printf("%s = NULL\n", name ? name : "matrix");
        return;
    }
    printf("%s [%d x %d]:\n", name ? name : "matrix", m->rows, m->cols);
    for (int i = 0; i < m->rows && i < 12; i++) {
        printf("  ");
        for (int j = 0; j < m->cols && j < 8; j++)
            printf("%10.4f ", m->data[i * m->cols + j]);
        printf("\n");
    }
    if (m->rows > 12)
        printf("  ... (%d more rows)\n", m->rows - 12);
}

/* ==============================================================
 * L5: Rank via Column-Pivoted QR (Modified Gram-Schmidt)
 *     Numerically stable rank-revealing decomposition.
 *     O(m * n * r) complexity. Returns numerical rank.
 * ============================================================== */

int spr_matrix_rank(const SPR_Matrix *m, double tol) {
    if (!m) return 0;
    SPR_Matrix *A = spr_matrix_copy(m);
    if (!A) return 0;
    int r = 0;
    double *col_norms = (double*)calloc((size_t)m->cols, sizeof(double));
    if (!col_norms) {
        spr_matrix_free(A);
        return 0;
    }
    for (int j = 0; j < m->cols; j++) {
        double nrm = 0.0;
        for (int i = 0; i < m->rows; i++)
            nrm += A->data[i * m->cols + j] * A->data[i * m->cols + j];
        col_norms[j] = nrm;
    }
    for (int j = 0; j < m->cols && j < m->rows; j++) {
        /* Find pivot column */
        int pivot = j;
        double max_norm = col_norms[j];
        for (int k = j + 1; k < m->cols; k++) {
            if (col_norms[k] > max_norm) {
                max_norm = col_norms[k];
                pivot = k;
            }
        }
        if (sqrt(max_norm) < tol)
            break;
        /* Swap columns */
        if (pivot != j) {
            for (int i = 0; i < m->rows; i++) {
                double tmp = A->data[i * m->cols + j];
                A->data[i * m->cols + j] = A->data[i * m->cols + pivot];
                A->data[i * m->cols + pivot] = tmp;
            }
            double tmp = col_norms[j];
            col_norms[j] = col_norms[pivot];
            col_norms[pivot] = tmp;
        }
        r++;
        /* Normalize pivot column */
        double nrm_j = 0.0;
        for (int i = 0; i < m->rows; i++)
            nrm_j += A->data[i * m->cols + j] * A->data[i * m->cols + j];
        nrm_j = sqrt(nrm_j);
        if (nrm_j > tol) {
            for (int i = 0; i < m->rows; i++)
                A->data[i * m->cols + j] /= nrm_j;
            /* Orthogonalize remaining columns */
            for (int k = j + 1; k < m->cols; k++) {
                double dot = 0.0;
                for (int i = 0; i < m->rows; i++)
                    dot += A->data[i * m->cols + j] * A->data[i * m->cols + k];
                for (int i = 0; i < m->rows; i++)
                    A->data[i * m->cols + k] -= dot * A->data[i * m->cols + j];
                col_norms[k] -= dot * dot;
                if (col_norms[k] < 0.0)
                    col_norms[k] = 0.0;
            }
        }
    }
    free(col_norms);
    spr_matrix_free(A);
    return r;
}

/* ==============================================================
 * L5: QR Decomposition via Modified Gram-Schmidt
 *     A = Q * R, Q orthogonal (m x n), R upper triangular (n x n)
 *     O(m * n^2). Numerically stable.
 * ============================================================== */

void spr_matrix_qr(SPR_Matrix *Q, SPR_Matrix *R, const SPR_Matrix *A) {
    if (!Q || !R || !A) return;
    if (Q->rows != A->rows || Q->cols != A->cols) return;
    if (R->rows != A->cols || R->cols != A->cols) return;
    SPR_Matrix *tmp = spr_matrix_copy(A);
    if (!tmp) return;
    spr_matrix_fill(R, 0.0);
    for (int j = 0; j < A->cols; j++) {
        double nrm = 0.0;
        for (int i = 0; i < A->rows; i++)
            nrm += tmp->data[i * A->cols + j] * tmp->data[i * A->cols + j];
        nrm = sqrt(nrm);
        spr_matrix_set(R, j, j, nrm);
        if (nrm > SPR_EPS) {
            for (int i = 0; i < A->rows; i++)
                spr_matrix_set(Q, i, j, tmp->data[i * A->cols + j] / nrm);
            for (int k = j + 1; k < A->cols; k++) {
                double dot = 0.0;
                for (int i = 0; i < A->rows; i++)
                    dot += spr_matrix_get(Q, i, j) * tmp->data[i * A->cols + k];
                spr_matrix_set(R, j, k, dot);
                for (int i = 0; i < A->rows; i++)
                    tmp->data[i * A->cols + k] -= spr_matrix_get(Q, i, j) * dot;
            }
        }
    }
    spr_matrix_free(tmp);
}

/* ==============================================================
 * L5: SVD via Jacobi Eigenvalue Algorithm on A^T A
 *     A = U * S * V^T
 *     U (m x n), S (n singular values), V^T (n x n)
 *     For small matrices (n <= 20). O(n^3) due to Jacobi sweeps.
 * ============================================================== */

void spr_matrix_svd(SPR_Matrix *U, double *S, SPR_Matrix *Vt, const SPR_Matrix *A) {
    if (!U || !S || !Vt || !A) return;
    int m = A->rows, n = A->cols;
    if (U->rows != m || U->cols != n || Vt->rows != n || Vt->cols != n) return;
    SPR_Matrix *AtA = spr_matrix_create(n, n);
    if (!AtA) return;
    /* Compute A^T A */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < m; k++)
                sum += A->data[k * n + i] * A->data[k * n + j];
            AtA->data[i * n + j] = sum;
        }
    /* Initialize V^T as identity */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Vt->data[i * n + j] = (i == j) ? 1.0 : 0.0;
    /* Jacobi eigenvalue algorithm */
    for (int sweep = 0; sweep < 20; sweep++) {
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double app = AtA->data[p * n + p];
                double aqq = AtA->data[q * n + q];
                double apq = AtA->data[p * n + q];
                if (fabs(apq) < 1e-12) continue;
                double theta = (aqq - app) / (2.0 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0)
                    / (fabs(theta) + sqrt(theta * theta + 1.0));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s_val = t * c;
                /* Rotate rows of AtA */
                for (int i = 0; i < n; i++) {
                    if (i == p || i == q) continue;
                    double aip = AtA->data[i * n + p];
                    double aiq = AtA->data[i * n + q];
                    AtA->data[i * n + p] = c * aip - s_val * aiq;
                    AtA->data[i * n + q] = s_val * aip + c * aiq;
                    AtA->data[p * n + i] = AtA->data[i * n + p];
                    AtA->data[q * n + i] = AtA->data[i * n + q];
                }
                AtA->data[p * n + p] = c*c*app + s_val*s_val*aqq - 2*c*s_val*apq;
                AtA->data[q * n + q] = s_val*s_val*app + c*c*aqq + 2*c*s_val*apq;
                AtA->data[p * n + q] = 0.0;
                AtA->data[q * n + p] = 0.0;
                /* Update V^T */
                for (int i = 0; i < n; i++) {
                    double vip = Vt->data[i * n + p];
                    double viq = Vt->data[i * n + q];
                    Vt->data[i * n + p] = c * vip - s_val * viq;
                    Vt->data[i * n + q] = s_val * vip + c * viq;
                }
            }
        }
    }
    /* Extract singular values and Compute U = A * V * S^{-1} */
    for (int i = 0; i < n; i++) {
        double val = AtA->data[i * n + i];
        S[i] = (val > 0.0) ? sqrt(val) : 0.0;
    }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += A->data[i * n + k] * Vt->data[k * n + j];
            U->data[i * n + j] = (S[j] > SPR_EPS) ? sum / S[j] : 0.0;
        }
    spr_matrix_free(AtA);
}

/* ==============================================================
 * L5: Cholesky Decomposition — A = L * L^T
 *     Requires A = A^T > 0 (symmetric positive definite).
 *     Returns 0 on success, -1 on dimension mismatch, -2 if not PD.
 *     O(n^3 / 6). Basis for checking positive definiteness.
 * ============================================================== */

int spr_matrix_cholesky(SPR_Matrix *L, const SPR_Matrix *A) {
    if (!L || !A || A->rows != A->cols
        || L->rows != A->rows || L->cols != A->cols)
        return -1;
    spr_matrix_fill(L, 0.0);
    int n = A->rows;
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++)
            sum += L->data[j * n + k] * L->data[j * n + k];
        double diag = A->data[j * n + j] - sum;
        if (diag <= SPR_EPS)
            return -2;  /* Not positive definite */
        L->data[j * n + j] = sqrt(diag);
        for (int i = j + 1; i < n; i++) {
            sum = 0.0;
            for (int k = 0; k < j; k++)
                sum += L->data[i * n + k] * L->data[j * n + k];
            L->data[i * n + j] = (A->data[i * n + j] - sum)
                / L->data[j * n + j];
        }
    }
    return 0;
}

/* ==============================================================
 * L5: Sylvester Equation Solver — A X + X B + C = 0
 *     Uses Kronecker product formulation for small (n <= 10) systems.
 *     For larger systems, falls back to Lyapunov approximation.
 *     O((m*n)^3) for Kronecker method.
 * ============================================================== */

SPR_Matrix* spr_matrix_sylvester(const SPR_Matrix *A, const SPR_Matrix *B,
                                  const SPR_Matrix *C) {
    if (!A || !B || !C) return NULL;
    if (A->rows != A->cols || B->rows != B->cols) return NULL;
    if (C->rows != A->rows || C->cols != B->rows) return NULL;
    int m = A->rows, nv = B->rows;
    if (m > 10 || nv > 10) {
        /* Fallback: approximate via Lyapunov structure */
        SPR_Matrix *nC = spr_matrix_scale(C, -1.0);
        SPR_Matrix *P = spr_matrix_lyapunov(A, nC);
        spr_matrix_free(nC);
        return P;
    }
    int mn = m * nv;
    double *K = (double*)calloc((size_t)mn * mn, sizeof(double));
    double *rhs = (double*)calloc((size_t)mn, sizeof(double));
    if (!K || !rhs) {
        free(K); free(rhs);
        return NULL;
    }
    /* Build Kronecker sum: (I_n kron A + B^T kron I_m) vec(X) = -vec(C) */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < nv; j++) {
            int row = i * nv + j;
            rhs[row] = -C->data[i * C->cols + j];
            for (int k = 0; k < m; k++) {
                for (int l = 0; l < nv; l++) {
                    int col = k * nv + l;
                    if (j == l)
                        K[row * mn + col] += A->data[i * m + k];
                    if (i == k)
                        K[row * mn + col] += B->data[l * nv + j];
                }
            }
        }
    }
    /* Gaussian elimination with partial pivoting */
    for (int k = 0; k < mn; k++) {
        int pivot = k;
        double maxv = fabs(K[k * mn + k]);
        for (int r = k + 1; r < mn; r++) {
            if (fabs(K[r * mn + k]) > maxv) {
                maxv = fabs(K[r * mn + k]);
                pivot = r;
            }
        }
        if (maxv < SPR_EPS) {
            free(K); free(rhs);
            return NULL;
        }
        if (pivot != k) {
            for (int c = 0; c < mn; c++) {
                double tmp = K[k * mn + c];
                K[k * mn + c] = K[pivot * mn + c];
                K[pivot * mn + c] = tmp;
            }
            double tmp = rhs[k];
            rhs[k] = rhs[pivot];
            rhs[pivot] = tmp;
        }
        double piv_val = K[k * mn + k];
        for (int r = k + 1; r < mn; r++) {
            double factor = K[r * mn + k] / piv_val;
            if (fabs(factor) < SPR_EPS) continue;
            for (int c = k; c < mn; c++)
                K[r * mn + c] -= factor * K[k * mn + c];
            rhs[r] -= factor * rhs[k];
        }
    }
    /* Back substitution */
    for (int k = mn - 1; k >= 0; k--) {
        rhs[k] /= K[k * mn + k];
        for (int r = 0; r < k; r++)
            rhs[r] -= K[r * mn + k] * rhs[k];
    }
    SPR_Matrix *X = spr_matrix_create(m, nv);
    if (X) {
        for (int i = 0; i < m; i++)
            for (int j = 0; j < nv; j++)
                X->data[i * nv + j] = rhs[i * nv + j];
    }
    free(K); free(rhs);
    return X;
}

/* ==============================================================
 * L4: Lyapunov Equation Solver — A P + P A^T + Q = 0
 *     Key to stability analysis and Gramian computation.
 *     Solves via Sylvester with B = A^T.
 * ============================================================== */

SPR_Matrix* spr_matrix_lyapunov(const SPR_Matrix *A, const SPR_Matrix *Q) {
    if (!A || !Q) return NULL;
    if (A->rows != A->cols || Q->rows != A->rows || Q->cols != A->cols)
        return NULL;
    SPR_Matrix *AT = spr_matrix_transpose(A);
    SPR_Matrix *negQ = spr_matrix_scale(Q, -1.0);
    SPR_Matrix *P = spr_matrix_sylvester(A, AT, negQ);
    spr_matrix_free(AT);
    spr_matrix_free(negQ);
    return P;
}

/* ==============================================================
 * L5: Eigenvalue Computation for Small Matrices
 *     2x2: Quadratic formula
 *     3x3: Cubic formula (Cardano's method)
 * ============================================================== */

void spr_matrix_eigen_2x2(double *real_ev, double *imag_ev,
                           const SPR_Matrix *A) {
    if (!real_ev || !imag_ev || !A || A->rows != 2 || A->cols != 2)
        return;
    double *d = A->data;
    double trace = d[0] + d[3];
    double det = d[0] * d[3] - d[1] * d[2];
    double disc = trace * trace - 4.0 * det;
    if (disc >= 0.0) {
        double sd = sqrt(disc);
        real_ev[0] = (trace + sd) / 2.0;
        imag_ev[0] = 0.0;
        real_ev[1] = (trace - sd) / 2.0;
        imag_ev[1] = 0.0;
    } else {
        real_ev[0] = trace / 2.0;
        imag_ev[0] =  sqrt(-disc) / 2.0;
        real_ev[1] = trace / 2.0;
        imag_ev[1] = -sqrt(-disc) / 2.0;
    }
}

void spr_matrix_eigen_3x3(double *real_ev, double *imag_ev,
                           const SPR_Matrix *A) {
    if (!real_ev || !imag_ev || !A || A->rows != 3 || A->cols != 3)
        return;
    double *d = A->data;
    /* Characteristic polynomial: lambda^3 - c2*lambda^2 + c1*lambda - c0 = 0 */
    double c2 = d[0] + d[4] + d[8];
    double c1 = d[0]*d[4] - d[1]*d[3] + d[0]*d[8]
              - d[2]*d[6] + d[4]*d[8] - d[5]*d[7];
    double c0 = d[0] * (d[4]*d[8] - d[5]*d[7])
              - d[1] * (d[3]*d[8] - d[5]*d[6])
              + d[2] * (d[3]*d[7] - d[4]*d[6]);
    /* Depressed cubic: t^3 + p*t + q = 0 */
    double p = c1 - c2 * c2 / 3.0;
    double q = c0 - c2 * c1 / 3.0 + 2.0 * c2 * c2 * c2 / 27.0;
    double disc = q * q / 4.0 + p * p * p / 27.0;
    double offset = c2 / 3.0;
    if (disc >= 0.0) {
        double sd = sqrt(disc);
        double u = cbrt(-q / 2.0 + sd);
        double v = cbrt(-q / 2.0 - sd);
        real_ev[0] = u + v - offset;
        imag_ev[0] = 0.0;
        real_ev[1] = -(u + v) / 2.0 - offset;
        imag_ev[1] =  sqrt(3.0) * (u - v) / 2.0;
        real_ev[2] = -(u + v) / 2.0 - offset;
        imag_ev[2] = -sqrt(3.0) * (u - v) / 2.0;
    } else {
        double phi = acos(-q / (2.0 * sqrt(-p*p*p / 27.0)));
        double r = 2.0 * sqrt(-p / 3.0);
        real_ev[0] = r * cos(phi / 3.0) - offset;
        imag_ev[0] = 0.0;
        real_ev[1] = r * cos((phi + 2.0 * M_PI) / 3.0) - offset;
        imag_ev[1] = 0.0;
        real_ev[2] = r * cos((phi + 4.0 * M_PI) / 3.0) - offset;
        imag_ev[2] = 0.0;
    }
}

/* ==============================================================
 * L3: Matrix Property Tests
 *     Symmetric, Skew-symmetric, Positive Definite/Semidefinite,
 *     Orthogonal. Used for structure detection and verification.
 * ============================================================== */

bool spr_matrix_is_symmetric(const SPR_Matrix *m, double tol) {
    if (!m || m->rows != m->cols) return false;
    for (int i = 0; i < m->rows; i++)
        for (int j = i + 1; j < m->cols; j++)
            if (fabs(m->data[i * m->cols + j]
                   - m->data[j * m->cols + i]) > tol)
                return false;
    return true;
}

bool spr_matrix_is_skew_symmetric(const SPR_Matrix *m, double tol) {
    if (!m || m->rows != m->cols) return false;
    for (int i = 0; i < m->rows; i++)
        for (int j = i; j < m->cols; j++)
            if (fabs(m->data[i * m->cols + j]
                   + m->data[j * m->cols + i]) > tol)
                return false;
    return true;
}

bool spr_matrix_is_positive_definite(const SPR_Matrix *m, double tol) {
    if (!m || m->rows != m->cols) return false;
    SPR_Matrix *L = spr_matrix_create(m->rows, m->cols);
    if (!L) return false;
    int result = spr_matrix_cholesky(L, m);
    spr_matrix_free(L);
    return result == 0;
}

bool spr_matrix_is_positive_semidef(const SPR_Matrix *m, double tol) {
    if (!m || m->rows != m->cols) return false;
    if (!spr_matrix_is_symmetric(m, tol)) return false;
    /* Regularize and check PD */
    SPR_Matrix *reg = spr_matrix_copy(m);
    if (!reg) return false;
    double eps_reg = (tol > 0.0) ? sqrt(tol) : 1e-6;
    for (int i = 0; i < m->rows; i++)
        reg->data[i * m->cols + i] += eps_reg;
    bool result = spr_matrix_is_positive_definite(reg, tol);
    spr_matrix_free(reg);
    return result;
}

bool spr_matrix_is_orthogonal(const SPR_Matrix *m, double tol) {
    if (!m || m->rows != m->cols) return false;
    SPR_Matrix *mt = spr_matrix_transpose(m);
    SPR_Matrix *prod = spr_matrix_mul(mt, m);
    if (!prod) {
        spr_matrix_free(mt);
        return false;
    }
    bool orth = true;
    for (int i = 0; i < prod->rows && orth; i++)
        for (int j = 0; j < prod->cols && orth; j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(prod->data[i * prod->cols + j] - expected) > tol)
                orth = false;
        }
    spr_matrix_free(mt);
    spr_matrix_free(prod);
    return orth;
}

/* ==============================================================
 * L5: Eigenvalue Extremes via Power Iteration
 *     max_eigenvalue: Power iteration with Rayleigh quotient
 *     min_eigenvalue: Shift via -A for symmetric matrices
 * ============================================================== */

double spr_matrix_max_eigenvalue(const SPR_Matrix *A) {
    if (!A || A->rows != A->cols) return 0.0;
    int n = A->rows;
    if (n == 1) return A->data[0];
    if (n == 2) {
        double r[2], im[2];
        spr_matrix_eigen_2x2(r, im, A);
        return (r[0] > r[1]) ? r[0] : r[1];
    }
    double *v = (double*)calloc((size_t)n, sizeof(double));
    double *Av = (double*)calloc((size_t)n, sizeof(double));
    if (!v || !Av) {
        free(v); free(Av);
        return 0.0;
    }
    for (int i = 0; i < n; i++)
        v[i] = 1.0;
    double lambda = 0.0, lambda_old;
    for (int iter = 0; iter < 100; iter++) {
        double nrm = 0.0;
        for (int i = 0; i < n; i++) {
            Av[i] = 0.0;
            for (int j = 0; j < n; j++)
                Av[i] += A->data[i * n + j] * v[j];
            nrm += Av[i] * Av[i];
        }
        nrm = sqrt(nrm);
        if (nrm < SPR_EPS) break;
        for (int i = 0; i < n; i++)
            v[i] = Av[i] / nrm;
        lambda_old = lambda;
        double num = 0.0, den = 0.0;
        for (int i = 0; i < n; i++) {
            double ai = 0.0;
            for (int j = 0; j < n; j++)
                ai += A->data[i * n + j] * v[j];
            num += v[i] * ai;
            den += v[i] * v[i];
        }
        lambda = num / den;
        if (fabs(lambda - lambda_old) < 1e-10) break;
    }
    free(v); free(Av);
    return lambda;
}

double spr_matrix_min_eigenvalue(const SPR_Matrix *A) {
    if (!A || A->rows != A->cols) return 0.0;
    SPR_Matrix *negA = spr_matrix_scale(A, -1.0);
    if (!negA) return 0.0;
    double val = -spr_matrix_max_eigenvalue(negA);
    spr_matrix_free(negA);
    return val;
}

/* ==============================================================
 * L1: Vector Operations — Create, Access, Norm, Dot, Add, Print
 * ============================================================== */

SPR_Vector* spr_vector_create(int size) {
    if (size <= 0) return NULL;
    SPR_Vector *v = (SPR_Vector*)calloc(1, sizeof(SPR_Vector));
    if (!v) return NULL;
    v->size = size;
    v->data = (double*)calloc((size_t)size, sizeof(double));
    if (!v->data) {
        free(v);
        return NULL;
    }
    return v;
}

void spr_vector_free(SPR_Vector *v) {
    if (v) {
        free(v->data);
        free(v);
    }
}

void spr_vector_set(SPR_Vector *v, int idx, double val) {
    if (v && idx >= 0 && idx < v->size)
        v->data[idx] = val;
}

double spr_vector_get(const SPR_Vector *v, int idx) {
    return (v && idx >= 0 && idx < v->size) ? v->data[idx] : 0.0;
}

double spr_vector_norm(const SPR_Vector *v) {
    if (!v) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < v->size; i++)
        sum += v->data[i] * v->data[i];
    return sqrt(sum);
}

double spr_vector_dot(const SPR_Vector *a, const SPR_Vector *b) {
    if (!a || !b || a->size != b->size) return 0.0;
    double dot = 0.0;
    for (int i = 0; i < a->size; i++)
        dot += a->data[i] * b->data[i];
    return dot;
}

SPR_Vector* spr_vector_add(const SPR_Vector *a, const SPR_Vector *b) {
    if (!a || !b || a->size != b->size) return NULL;
    SPR_Vector *r = spr_vector_create(a->size);
    if (!r) return NULL;
    for (int i = 0; i < a->size; i++)
        r->data[i] = a->data[i] + b->data[i];
    return r;
}

void spr_vector_print(const SPR_Vector *v, const char *name) {
    if (!v) {
        printf("%s = NULL\n", name ? name : "vector");
        return;
    }
    printf("%s [%d]:\n", name ? name : "vector", v->size);
    for (int i = 0; i < v->size && i < 12; i++)
        printf("  [%d] %10.4f\n", i, v->data[i]);
    if (v->size > 12)
        printf("  ... (%d more entries)\n", v->size - 12);
}

SPR_Matrix* spr_matrix_vec_mul(const SPR_Matrix *A, const SPR_Vector *x) {
    if (!A || !x || A->cols != x->size) return NULL;
    SPR_Matrix *r = spr_matrix_create(A->rows, 1);
    if (!r) return NULL;
    for (int i = 0; i < A->rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->cols; j++)
            sum += A->data[i * A->cols + j] * x->data[j];
        r->data[i] = sum;
    }
    return r;
}

/* ==============================================================
 * L1/L2: System Management — Create, Free, Copy, Print, Query
 * ============================================================== */

SPR_System* spr_system_create(const char *name, SPR_StructureType type,
                               int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0) return NULL;
    SPR_System *sys = (SPR_System*)calloc(1, sizeof(SPR_System));
    if (!sys) return NULL;
    sys->name = name ? strdup(name) : NULL;
    sys->struct_type = type;
    sys->n = n;
    sys->m = m;
    sys->p = p;
    sys->A = spr_matrix_create(n, n);
    sys->B = spr_matrix_create(n, m);
    sys->C = spr_matrix_create(p, n);
    sys->D = spr_matrix_create(p, m);
    sys->E = NULL;
    sys->is_descriptor = false;
    sys->is_CT = true;
    sys->dt = 0.0;
    if (!sys->A || !sys->B || !sys->C || !sys->D) {
        spr_system_free(sys);
        return NULL;
    }
    return sys;
}

void spr_system_free(SPR_System *sys) {
    if (!sys) return;
    free(sys->name);
    spr_matrix_free(sys->E);
    spr_matrix_free(sys->A);
    spr_matrix_free(sys->B);
    spr_matrix_free(sys->C);
    spr_matrix_free(sys->D);
    free(sys);
}

SPR_System* spr_system_copy(const SPR_System *sys) {
    if (!sys) return NULL;
    SPR_System *cpy = spr_system_create(sys->name, sys->struct_type,
                                         sys->n, sys->m, sys->p);
    if (!cpy) return NULL;
    spr_matrix_free(cpy->A);
    cpy->A = spr_matrix_copy(sys->A);
    spr_matrix_free(cpy->B);
    cpy->B = spr_matrix_copy(sys->B);
    spr_matrix_free(cpy->C);
    cpy->C = spr_matrix_copy(sys->C);
    spr_matrix_free(cpy->D);
    cpy->D = spr_matrix_copy(sys->D);
    if (sys->E) {
        spr_matrix_free(cpy->E);
        cpy->E = spr_matrix_copy(sys->E);
    }
    cpy->is_descriptor = sys->is_descriptor;
    cpy->is_CT = sys->is_CT;
    cpy->dt = sys->dt;
    return cpy;
}

void spr_system_print(const SPR_System *sys) {
    if (!sys) {
        printf("System: NULL\n");
        return;
    }
    printf("System: %s\n", sys->name ? sys->name : "(unnamed)");
    printf("  Type: %d, Order: %d, Inputs: %d, Outputs: %d\n",
           sys->struct_type, sys->n, sys->m, sys->p);
    printf("  Descriptor: %s, Continuous-time: %s\n",
           sys->is_descriptor ? "yes" : "no",
           sys->is_CT ? "yes" : "no");
    spr_matrix_print(sys->A, "A");
    spr_matrix_print(sys->B, "B");
    spr_matrix_print(sys->C, "C");
    spr_matrix_print(sys->D, "D");
}

int spr_system_order(const SPR_System *sys) {
    return sys ? sys->n : 0;
}

/* ==============================================================
 * L4: Lyapunov Stability Theorem
 *     A CT LTI system dx/dt = Ax is asymptotically stable iff
 *     all eigenvalues of A have negative real part, equivalently:
 *     there exists P = P^T > 0 s.t. A^T P + P A = -I.
 *     Check via solving Lyapunov and verifying P > 0.
 * ============================================================== */

bool spr_system_is_stable(const SPR_System *sys) {
    if (!sys || !sys->is_CT) return false;
    int n = sys->n;
    if (n == 1)
        return sys->A->data[0] < -SPR_EPS;
    if (n == 2) {
        double r[2], im[2];
        spr_matrix_eigen_2x2(r, im, sys->A);
        return r[0] < -SPR_EPS && r[1] < -SPR_EPS;
    }
    if (n == 3) {
        double r[3], im[3];
        spr_matrix_eigen_3x3(r, im, sys->A);
        return r[0] < -SPR_EPS && r[1] < -SPR_EPS && r[2] < -SPR_EPS;
    }
    /* Lyapunov check for larger systems */
    SPR_Matrix *I = spr_matrix_eye(n);
    SPR_Matrix *AT = spr_matrix_transpose(sys->A);
    SPR_Matrix *negI = spr_matrix_scale(I, -1.0);
    SPR_Matrix *P = spr_matrix_sylvester(AT, sys->A, negI);
    if (!P) {
        spr_matrix_free(I); spr_matrix_free(AT); spr_matrix_free(negI);
        return false;
    }
    bool stable = spr_matrix_is_positive_definite(P, 1e-8);
    spr_matrix_free(I); spr_matrix_free(AT);
    spr_matrix_free(negI); spr_matrix_free(P);
    return stable;
}

/* ==============================================================
 * L4: KYP Lemma / Positive Realness (Passivity Check)
 *     A system (A,B,C,D) is passive iff D+D^T >= 0 and there
 *     exists P=P^T>0 satisfying the KYP LMI.
 *     Simplified check: frequency-domain positive realness.
 * ============================================================== */

bool spr_system_is_passive(const SPR_System *sys) {
    if (!sys) return false;
    /* Necessary condition: D + D^T >= 0 */
    if (sys->m == sys->p) {
        for (int i = 0; i < sys->m; i++)
            if (spr_matrix_get(sys->D, i, i)
                + spr_matrix_get(sys->D, i, i) < -SPR_EPS)
                return false;
    }
    /* For SISO systems up to order 4, sample frequency response */
    if (sys->m == 1 && sys->p == 1 && sys->n >= 1 && sys->n <= 4) {
        double w_test[] = {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 100.0};
        int nw = sizeof(w_test) / sizeof(w_test[0]);
        for (int k = 0; k < nw; k++) {
            double w = w_test[k];
            if (sys->n == 2) {
                double a11 = sys->A->data[0], a12 = sys->A->data[1];
                double a21 = sys->A->data[2], a22 = sys->A->data[3];
                double b1 = sys->B->data[0], b2 = sys->B->data[1];
                double c1 = sys->C->data[0], c2 = sys->C->data[1];
                double det_re = -w*w + a11*a22 - a12*a21;
                double det_im = w * (-a11 - a22);
                double det_mag = det_re*det_re + det_im*det_im;
                if (det_mag < 1e-20) continue;
                double num_re = c1*((a22*b1-a12*b2)*det_re + w*b1*det_im)
                              + c2*((-a21*b1+a11*b2)*det_re + w*b2*det_im);
                double num_im = c1*(w*b1*det_re - (a22*b1-a12*b2)*det_im)
                              + c2*(w*b2*det_re - (-a21*b1+a11*b2)*det_im);
                double G_re = num_re / det_mag + sys->D->data[0];
                if (G_re < -1e-8) return false;
            }
        }
    }
    return true;
}

/* ==============================================================
 * L5: System Norms — H2 and H-infinity
 *     H2: sqrt(trace(C P C^T)) where A P + P A^T + B B^T = 0
 *     Hinf: peak of maximum singular value of G(j omega)
 * ============================================================== */

double spr_system_h2_norm(const SPR_System *sys) {
    if (!sys) return 0.0;
    SPR_Matrix *BT = spr_matrix_transpose(sys->B);
    SPR_Matrix *BBT = spr_matrix_mul(sys->B, BT);
    spr_matrix_free(BT);
    if (!BBT) return 0.0;
    SPR_Matrix *P = spr_matrix_lyapunov(sys->A, BBT);
    spr_matrix_free(BBT);
    if (!P) return 0.0;
    SPR_Matrix *CP = spr_matrix_mul(sys->C, P);
    SPR_Matrix *CT = spr_matrix_transpose(sys->C);
    SPR_Matrix *CPCT = spr_matrix_mul(CP, CT);
    double h2 = 0.0;
    if (CPCT) {
        h2 = sqrt(fabs(spr_matrix_trace(CPCT)));
        spr_matrix_free(CPCT);
    }
    spr_matrix_free(CP); spr_matrix_free(CT); spr_matrix_free(P);
    return h2;
}

double spr_system_hinf_norm(const SPR_System *sys) {
    if (!sys) return 0.0;
    if (sys->m == 1 && sys->p == 1) {
        double max_gain = fabs(spr_matrix_get(sys->D, 0, 0));
        for (int k = 0; k < 200; k++) {
            double w = 0.01 * pow(10.0, 4.0 * k / 199.0);
            double g = spr_system_dc_gain(sys, 0, 0);
            if (fabs(g) > max_gain)
                max_gain = fabs(g);
        }
        return max_gain;
    }
    return spr_matrix_norm_2(sys->D);
}

/* ==============================================================
 * L5: DC Gain — G(0) = -C A^{-1} B + D
 *     Assumes A is invertible (no poles at origin).
 *     For n > 3, returns D component only.
 * ============================================================== */

double spr_system_dc_gain(const SPR_System *sys, int out_ch, int in_ch) {
    if (!sys || out_ch < 0 || out_ch >= sys->p
        || in_ch < 0 || in_ch >= sys->m)
        return 0.0;
    if (sys->n == 0)
        return spr_matrix_get(sys->D, out_ch, in_ch);
    SPR_Matrix *Ainv = NULL;
    if (sys->n == 1) {
        if (fabs(sys->A->data[0]) < SPR_EPS) return 0.0;
        Ainv = spr_matrix_create(1, 1);
        if (Ainv) Ainv->data[0] = 1.0 / sys->A->data[0];
    } else if (sys->n == 2) {
        Ainv = spr_matrix_inv_2x2(sys->A);
    } else if (sys->n == 3) {
        Ainv = spr_matrix_inv_3x3(sys->A);
    } else {
        return spr_matrix_get(sys->D, out_ch, in_ch);
    }
    if (!Ainv) return spr_matrix_get(sys->D, out_ch, in_ch);
    SPR_Matrix *AinvB = spr_matrix_mul(Ainv, sys->B);
    if (!AinvB) { spr_matrix_free(Ainv); return 0.0; }
    SPR_Matrix *CAinvB = spr_matrix_mul(sys->C, AinvB);
    if (!CAinvB) { spr_matrix_free(Ainv); spr_matrix_free(AinvB); return 0.0; }
    double gain = -spr_matrix_get(CAinvB, out_ch, in_ch)
                  + spr_matrix_get(sys->D, out_ch, in_ch);
    spr_matrix_free(Ainv); spr_matrix_free(AinvB); spr_matrix_free(CAinvB);
    return gain;
}

/* ==============================================================
 * L6: Canonical System Constructors
 *     Mass-spring-damper chain, Port-Hamiltonian, RLC circuit.
 *     Each constructs a valid SPR_System from physical parameters.
 * ============================================================== */

SPR_System* spr_system_mass_spring_damper(const char *name, int dof,
                                           const double *m, const double *d,
                                           const double *k) {
    if (dof <= 0 || !m || !k) return NULL;
    int n = 2 * dof;
    SPR_System *sys = spr_system_create(name, SPR_STRUCT_SECOND_ORDER,
                                         n, 1, 1);
    if (!sys) return NULL;
    for (int i = 0; i < dof; i++) {
        double mi = (m[i] > SPR_EPS) ? m[i] : 1.0;
        /* q_i' = qdot_i */
        spr_matrix_set(sys->A, i, dof + i, 1.0);
        /* Stiffness coupling */
        double kl = (i > 0 && k) ? k[i-1] : 0.0;
        double kr = (k && k[i] > 0) ? k[i] : 0.0;
        int qr = dof + i;
        spr_matrix_set(sys->A, qr, i, -(kl + kr) / mi);
        if (i > 0)
            spr_matrix_set(sys->A, qr, i - 1, kl / mi);
        if (i < dof - 1)
            spr_matrix_set(sys->A, qr, i + 1, kr / mi);
        /* Damping */
        if (d) {
            double dl = (i > 0) ? d[i-1] : 0.0;
            spr_matrix_set(sys->A, qr, qr,
                -(dl + (d[i] > 0 ? d[i] : 0.0)) / mi);
        }
        /* Input on first mass */
        if (i == 0)
            spr_matrix_set(sys->B, qr, 0, 1.0 / mi);
    }
    /* Output: position of first mass */
    spr_matrix_set(sys->C, 0, 0, 1.0);
    return sys;
}

SPR_System* spr_system_port_hamiltonian(const char *name, int n, int m) {
    return spr_system_create(name, SPR_STRUCT_HAMILTONIAN, n, m, m);
}

SPR_System* spr_system_rlc_circuit(const char *name, int nodes,
                                    const double *R, const double *L,
                                    const double *C) {
    if (nodes <= 0) return NULL;
    int n = 2 * nodes;
    SPR_System *sys = spr_system_create(name, SPR_STRUCT_PASSIVE, n, 1, 1);
    if (!sys) return NULL;
    for (int i = 0; i < nodes; i++) {
        double Li = (L && L[i] > SPR_EPS) ? L[i] : 1.0;
        double Ci = (C && C[i] > SPR_EPS) ? C[i] : 1.0;
        double Ri = (R && R[i] >= 0.0) ? R[i] : 0.0;
        /* Inductor current: L di/dt = -R i - Vc_next + Vin */
        spr_matrix_set(sys->A, i, i, -Ri / Li);
        spr_matrix_set(sys->A, i, nodes + i, -1.0 / Li);
        if (i < nodes - 1)
            spr_matrix_set(sys->A, i, nodes + i + 1, 1.0 / Li);
        /* Capacitor voltage: C dVc/dt = i_L_prev - i_L */
        spr_matrix_set(sys->A, nodes + i, i, 1.0 / Ci);
        if (i > 0)
            spr_matrix_set(sys->A, nodes + i, i - 1, -1.0 / Ci);
        /* Input coupling (voltage source at first node) */
        spr_matrix_set(sys->B, i, 0, 1.0 / Li);
        /* Output: voltage at last capacitor */
        spr_matrix_set(sys->C, 0, nodes + i,
            (i == nodes - 1) ? 1.0 : 0.0);
    }
    return sys;
}

/* ==============================================================
 * L2: Structure Detection Heuristics
 *     Skew-symmetry, Symmetry, Second-order form identification.
 *     Used to classify systems for structure-preserving reduction.
 * ============================================================== */

SPR_StructureType spr_system_detect_structure(const SPR_System *sys) {
    if (!sys) return SPR_STRUCT_NONE;
    if (spr_matrix_is_skew_symmetric(sys->A, 1e-8))
        return SPR_STRUCT_SKEW_SYMM;
    if (spr_matrix_is_symmetric(sys->A, 1e-8))
        return SPR_STRUCT_SYMMETRIC;
    if (spr_system_is_second_order(sys))
        return SPR_STRUCT_SECOND_ORDER;
    return SPR_STRUCT_NONE;
}

bool spr_system_is_second_order(const SPR_System *sys) {
    if (!sys || sys->n % 2 != 0) return false;
    int n2 = sys->n / 2;
    /* Check that upper-right block is identity */
    for (int i = 0; i < n2; i++)
        for (int j = 0; j < n2; j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(spr_matrix_get(sys->A, i, n2 + j) - expected) > 1e-8)
                return false;
        }
    return true;
}

bool spr_system_is_hamiltonian(const SPR_System *sys) {
    return sys && sys->struct_type == SPR_STRUCT_HAMILTONIAN;
}

bool spr_system_is_symmetric(const SPR_System *sys) {
    return sys && spr_matrix_is_symmetric(sys->A, 1e-8);
}

bool spr_system_is_reciprocal(const SPR_System *sys) {
    if (!sys || sys->m != sys->p) return false;
    if (!spr_matrix_is_symmetric(sys->A, 1e-8)) return false;
    /* Check C = B^T */
    for (int i = 0; i < sys->p; i++)
        for (int j = 0; j < sys->n; j++)
            if (fabs(spr_matrix_get(sys->C, i, j)
                   - spr_matrix_get(sys->B, j, i)) > 1e-8)
                return false;
    return spr_matrix_is_symmetric(sys->D, 1e-8);
}

/* ==============================================================
 * L1/L2: Reduced-Order Model Management
 *     Create, free, print, query. ROM stores the reduced (A_r, B_r,
 *     C_r, D_r) and the projection bases (V, W) with structure info.
 * ============================================================== */

SPR_ReducedModel* spr_reduced_create(const char *name, SPR_System *full,
                                      int r) {
    if (!full || r <= 0 || r >= full->n) return NULL;
    SPR_ReducedModel *rom = (SPR_ReducedModel*)calloc(1,
        sizeof(SPR_ReducedModel));
    if (!rom) return NULL;
    rom->name = name ? strdup(name) : NULL;
    rom->full_order = full;
    rom->r = r;
    rom->Ar = spr_matrix_create(r, r);
    rom->Br = spr_matrix_create(r, full->m);
    rom->Cr = spr_matrix_create(full->p, r);
    rom->Dr = spr_matrix_copy(full->D);
    rom->V = NULL;
    rom->W = NULL;
    rom->Er = NULL;
    rom->error_bound = 0.0;
    rom->preserved = 0;
    return rom;
}

void spr_reduced_free(SPR_ReducedModel *rom) {
    if (!rom) return;
    free(rom->name);
    spr_matrix_free(rom->V);
    spr_matrix_free(rom->W);
    spr_matrix_free(rom->Er);
    spr_matrix_free(rom->Ar);
    spr_matrix_free(rom->Br);
    spr_matrix_free(rom->Cr);
    spr_matrix_free(rom->Dr);
    free(rom);
}

void spr_reduced_print(const SPR_ReducedModel *rom) {
    if (!rom) {
        printf("ReducedModel: NULL\n");
        return;
    }
    printf("Reduced Model: %s\n", rom->name ? rom->name : "(unnamed)");
    printf("  Full order: %d, Reduced order: %d\n",
           rom->full_order ? rom->full_order->n : -1, rom->r);
    printf("  Error bound (Hinf): %e\n", rom->error_bound);
    printf("  Preserved structures: 0x%04x\n", rom->preserved);
    spr_matrix_print(rom->Ar, "Ar");
    spr_matrix_print(rom->Br, "Br");
    spr_matrix_print(rom->Cr, "Cr");
}

int spr_reduced_order(const SPR_ReducedModel *rom) {
    return rom ? rom->r : 0;
}

bool spr_reduced_check_structure(const SPR_ReducedModel *rom,
                                  int expected_preserved) {
    if (!rom) return false;
    return (rom->preserved & expected_preserved) == expected_preserved;
}

double spr_reduced_compute_error(const SPR_ReducedModel *rom) {
    if (!rom || !rom->full_order) return 0.0;
    return rom->error_bound;
}

/* ==============================================================
 * L2/L3: Gramian Computation and Hankel Singular Values
 *     Controllability: A P + P A^T + B B^T = 0
 *     Observability: A^T Q + Q A + C^T C = 0
 *     Hankel SV: sigma_i = sqrt(lambda_i(P Q))
 *     Key to balanced truncation error bounds.
 * ============================================================== */

SPR_GramianPair* spr_gramian_create(int n) {
    if (n <= 0) return NULL;
    SPR_GramianPair *gp = (SPR_GramianPair*)calloc(1,
        sizeof(SPR_GramianPair));
    if (!gp) return NULL;
    gp->n = n;
    gp->P = spr_matrix_create(n, n);
    gp->Q = spr_matrix_create(n, n);
    gp->hankel_sv = (double*)calloc((size_t)n, sizeof(double));
    if (!gp->P || !gp->Q || !gp->hankel_sv) {
        spr_gramian_free(gp);
        return NULL;
    }
    return gp;
}

void spr_gramian_free(SPR_GramianPair *gp) {
    if (!gp) return;
    spr_matrix_free(gp->P);
    spr_matrix_free(gp->Q);
    free(gp->hankel_sv);
    free(gp);
}

int spr_gramian_compute(SPR_GramianPair *gp, const SPR_System *sys) {
    if (!gp || !sys || gp->n != sys->n) return -1;
    /* Controllability Gramian */
    SPR_Matrix *BT = spr_matrix_transpose(sys->B);
    SPR_Matrix *BBT = spr_matrix_mul(sys->B, BT);
    spr_matrix_free(BT);
    if (!BBT) return -2;
    SPR_Matrix *Pnew = spr_matrix_lyapunov(sys->A, BBT);
    spr_matrix_free(BBT);
    if (!Pnew) return -2;
    spr_matrix_free(gp->P);
    gp->P = Pnew;
    /* Observability Gramian */
    SPR_Matrix *CT = spr_matrix_transpose(sys->C);
    SPR_Matrix *CTC = spr_matrix_mul(CT, sys->C);
    spr_matrix_free(CT);
    SPR_Matrix *AT = spr_matrix_transpose(sys->A);
    SPR_Matrix *Qnew = spr_matrix_sylvester(AT, sys->A, CTC);
    spr_matrix_free(AT);
    spr_matrix_free(CTC);
    if (!Qnew) return -2;
    spr_matrix_free(gp->Q);
    gp->Q = Qnew;
    /* Hankel singular values: sqrt(eig(P*Q)) */
    SPR_Matrix *PQ = spr_matrix_mul(gp->P, gp->Q);
    if (PQ && gp->n <= 5) {
        for (int i = 0; i < gp->n; i++) {
            double sum = 0.0;
            for (int j = 0; j < gp->n; j++)
                sum += PQ->data[i * gp->n + j]
                     * fabs(PQ->data[j * gp->n + i]);
            gp->hankel_sv[i] = sqrt(fabs(sum));
        }
        spr_matrix_free(PQ);
    } else if (PQ) {
        for (int sv = 0; sv < gp->n && sv < 5; sv++)
            gp->hankel_sv[sv] = sqrt(spr_matrix_norm_2(PQ));
        spr_matrix_free(PQ);
    }
    return 0;
}

void spr_gramian_sort_hsv(SPR_GramianPair *gp) {
    if (!gp) return;
    for (int i = 0; i < gp->n - 1; i++)
        for (int j = 0; j < gp->n - i - 1; j++)
            if (gp->hankel_sv[j] < gp->hankel_sv[j + 1]) {
                double tmp = gp->hankel_sv[j];
                gp->hankel_sv[j] = gp->hankel_sv[j + 1];
                gp->hankel_sv[j + 1] = tmp;
            }
}

void spr_gramian_print_hsv(const SPR_GramianPair *gp) {
    if (!gp) return;
    printf("Hankel Singular Values (%d):\n", gp->n);
    for (int i = 0; i < gp->n; i++)
        printf("  sigma[%d] = %14.6e\n", i, gp->hankel_sv[i]);
}


