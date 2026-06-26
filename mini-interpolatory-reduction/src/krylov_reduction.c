/*
 * krylov_reduction.c — Krylov Subspace Model Reduction Methods
 *
 * Implements Arnoldi, Lanczos, rational Krylov, block Arnoldi, and
 * the full Krylov-based reduction pipeline.
 *
 * L1-L5 covered: Krylov subspace definition, Arnoldi/Lanczos algorithms,
 * rational Krylov for moment matching, block Krylov for MIMO.
 *
 * Reference: Saad — "Iterative Methods for Sparse Linear Systems" (2003)
 *            Grimme — "Krylov Projection Methods for Model Reduction" (1997)
 *            Antoulas — "Approximation of Large-Scale Dynamical Systems" (2005)
 */

#include "krylov_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ── Forward declarations of helpers ─────────────────────────── */
static real_t dot_product(const real_t* a, const real_t* b, int n);
static real_t vec_norm(const real_t* v, int n);
static void   axpy(real_t alpha, const real_t* x, real_t* y, int n);
static void   mat_vec_mul(const Matrix* A, const real_t* x, real_t* y);
static real_t* mat_col(Matrix* m, int j);
static const real_t* mat_col_c(const Matrix* m, int j);
static int    solve_linear_system(real_t* A, real_t* b, int n);

/* ================================================================
 * Arnoldi Iteration (Modified Gram-Schmidt)
 * ================================================================ */

int arnoldi_iteration(const Matrix* A, const real_t* b, int k,
                      Matrix* V, Matrix* H, int* actual) {
    return arnoldi_iteration_mgs(A, b, k, V, H, actual, 0.5);
}

int arnoldi_iteration_mgs(const Matrix* A, const real_t* b, int k,
                          Matrix* V, Matrix* H, int* actual, real_t reorth_tol) {
    int n = A->rows;
    if (n != A->cols || V->rows != n || V->cols != k + 1) return -1;
    if (H->rows != k + 1 || H->cols != k) return -1;

    matrix_set_zero(V);
    matrix_set_zero(H);

    /* v₁ = b / ‖b‖ */
    real_t beta = vec_norm(b, n);
    if (beta < 1e-14) {
        *actual = 0;
        return 0;
    }
    real_t* v1 = mat_col(V, 0);
    for (int i = 0; i < n; i++) v1[i] = b[i] / beta;

    *actual = k;
    for (int j = 0; j < k; j++) {
        /* w = A * vⱼ */
        real_t* vj = mat_col(V, j);
        real_t* w  = mat_col(V, k);  /* use last column as workspace */
        mat_vec_mul(A, vj, w);

        real_t norm_A_vj = vec_norm(w, n);

        /* Modified Gram-Schmidt */
        for (int i = 0; i <= j; i++) {
            real_t* vi = mat_col(V, i);
            real_t hij = dot_product(vi, w, n);
            H->data[i + j * H->rows] = hij;
            axpy(-hij, vi, w, n);
        }

        /* Reorthogonalization (DGKS correction) if needed */
        real_t norm_w = vec_norm(w, n);
        if (norm_w < reorth_tol * norm_A_vj && norm_A_vj > 1e-14) {
            for (int i = 0; i <= j; i++) {
                real_t* vi = mat_col(V, i);
                real_t hij_corr = dot_product(vi, w, n);
                H->data[i + j * H->rows] += hij_corr;
                axpy(-hij_corr, vi, w, n);
            }
            norm_w = vec_norm(w, n);
        }

        H->data[j + 1 + j * H->rows] = norm_w;

        if (norm_w < 1e-14) {
            /* Invariant subspace found — early termination */
            *actual = j + 1;
            break;
        }

        /* v_{j+1} = w / h_{j+1,j} */
        real_t* vj1 = mat_col(V, j + 1);
        for (int i = 0; i < n; i++) vj1[i] = w[i] / norm_w;
    }
    return 0;
}

/* ================================================================
 * Rational Arnoldi at a Single Shift
 * ================================================================ */

int rational_arnoldi_shift(const Matrix* A, const real_t* b, int k,
                            complex_t sigma,
                            Matrix* V, Matrix* H, int* actual) {
    int n = A->rows;
    real_t s_real = creal(sigma);

    /* Build (σI − A) */
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    memcpy(sI_minus_A, A->data, (size_t)n * n * sizeof(real_t));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sI_minus_A[i + j * n] = -sI_minus_A[i + j * n];
        }
        sI_minus_A[i + i * n] += s_real;
    }

    /* Compute shifted operator matrix (σI−A)⁻¹ */
    /* We'll solve linear systems as needed instead of computing inverse */

    /* Starting vector: v₁ ∝ (σI−A)⁻¹b */
    real_t* w = (real_t*)malloc((size_t)n * sizeof(real_t));
    memcpy(w, b, (size_t)n * sizeof(real_t));

    real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
    int ret = solve_linear_system(A_copy, w, n);
    if (ret != 0) { free(sI_minus_A); free(w); free(A_copy); return -1; }
    free(A_copy);

    real_t norm_w = vec_norm(w, n);
    if (norm_w < 1e-14) { *actual = 0; free(sI_minus_A); free(w); return 0; }

    real_t* v1 = mat_col(V, 0);
    for (int i = 0; i < n; i++) v1[i] = w[i] / norm_w;

    *actual = k;
    for (int j = 0; j < k; j++) {
        /* Compute (σI−A)⁻¹vⱼ by solving (σI−A)x = vⱼ */
        real_t* vj = mat_col(V, j);
        memcpy(w, vj, (size_t)n * sizeof(real_t));

        real_t* A_copy2 = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy2, sI_minus_A, (size_t)n * n * sizeof(real_t));
        ret = solve_linear_system(A_copy2, w, n);
        free(A_copy2);
        if (ret != 0) { *actual = j; break; }

        /* Modified Gram-Schmidt: orthogonalize x = (σI−A)⁻¹vⱼ */
        for (int i = 0; i <= j; i++) {
            real_t* vi = mat_col(V, i);
            real_t hij = dot_product(vi, w, n);
            H->data[i + j * H->rows] = hij;
            axpy(-hij, vi, w, n);
        }

        real_t hnorm = vec_norm(w, n);
        H->data[j + 1 + j * H->rows] = hnorm;

        if (hnorm < 1e-14) { *actual = j + 1; break; }

        real_t* vj1 = mat_col(V, j + 1);
        for (int i = 0; i < n; i++) vj1[i] = w[i] / hnorm;
    }

    free(sI_minus_A);
    free(w);
    return 0;
}

/* ================================================================
 * Multi-Shift Rational Krylov
 * ================================================================ */

int multi_shift_rational_krylov(const Matrix* A, const real_t* b,
                                 const complex_t* shifts,
                                 const int* orders, int n_shifts,
                                 Matrix* V, Matrix* H, int* total_k) {
    int n = A->rows;
    int tot = 0;

    for (int s = 0; s < n_shifts; s++) tot += orders[s];
    *total_k = 0;
    matrix_set_zero(V);
    matrix_set_zero(H);

    int col_offset = 0;
    for (int s = 0; s < n_shifts; s++) {
        int k_s = orders[s];
        if (k_s <= 0) continue;

        /* Build rational Krylov basis at shift σₛ of order k_s */
        /* Starting vector: (σₛI−A)⁻¹b, then orthogonalize against
           all previous columns from earlier shifts */

        real_t s_real = creal(shifts[s]);

        /* Form (σI−A) */
        real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(sI_minus_A, A->data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                sI_minus_A[i + j * n] = -sI_minus_A[i + j * n];
            sI_minus_A[i + i * n] += s_real;
        }

        real_t* w = (real_t*)malloc((size_t)n * sizeof(real_t));

        for (int j = 0; j < k_s && col_offset + j < V->cols; j++) {
            if (j == 0) {
                /* First vector: solve (σI−A)v = b */
                memcpy(w, b, (size_t)n * sizeof(real_t));
            } else {
                /* Subsequent vectors: solve (σI−A)v = previous v */
                /* Need to use the current Krylov vector */
                /* Since V stores results, use the previous column of V */
                /* Actually, in rational Arnoldi, we should orthogonalize BEFORE
                   storing. For simplicity, we use the previously stored column. */
                real_t* prev = mat_col(V, col_offset + j - 1);
                memcpy(w, prev, (size_t)n * sizeof(real_t));
            }

            real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
            memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
            int ret = solve_linear_system(A_copy, w, n);
            free(A_copy);
            if (ret != 0) break;

            /* Orthogonalize against ALL previous columns */
            for (int p = 0; p < col_offset + j; p++) {
                real_t* vp = mat_col(V, p);
                real_t dot = dot_product(vp, w, n);
                axpy(-dot, vp, w, n);
            }

            real_t norm_w = vec_norm(w, n);
            if (norm_w < 1e-14) break;

            real_t* v_new = mat_col(V, col_offset + j);
            for (int i = 0; i < n; i++) v_new[i] = w[i] / norm_w;
        }

        free(sI_minus_A);
        free(w);
        col_offset += k_s;
    }

    *total_k = col_offset;
    return 0;
}

/* ================================================================
 * Non-Symmetric Two-Sided Lanczos
 * ================================================================ */

int two_sided_lanczos(const Matrix* A, const real_t* b, const real_t* c,
                       int k, Matrix* V, Matrix* W, Matrix* T, int* actual) {
    int n = A->rows;
    if (V->cols != k || W->cols != k || T->rows != k || T->cols != k) return -1;

    matrix_set_zero(V);
    matrix_set_zero(W);
    matrix_set_zero(T);

    real_t beta = 0.0, gamma = 0.0;
    real_t* v_old = NULL, * w_old = NULL;

    /* v₁ = b/‖b‖, w₁ = c/‖c‖ */
    real_t norm_b = vec_norm(b, n);
    real_t norm_c = vec_norm(c, n);
    if (norm_b < 1e-14 || norm_c < 1e-14) { *actual = 0; return 0; }

    real_t* v1 = mat_col(V, 0);
    real_t* w1 = mat_col(W, 0);
    for (int i = 0; i < n; i++) {
        v1[i] = b[i] / norm_b;
        w1[i] = c[i] / norm_c;
    }

    /* Adjust so that w₁ᵀv₁ = 1 */
    real_t dot_w1v1 = dot_product(w1, v1, n);
    if (fabs(dot_w1v1) < 1e-14) { *actual = 0; return 0; }
    for (int i = 0; i < n; i++) w1[i] /= dot_w1v1;

    *actual = k;

    for (int j = 0; j < k; j++) {
        real_t* vj = mat_col(V, j);
        real_t* wj = mat_col(W, j);

        /* αⱼ = wⱼᵀ A vⱼ */
        real_t* Avj = (real_t*)malloc((size_t)n * sizeof(real_t));
        mat_vec_mul(A, vj, Avj);
        real_t alpha = dot_product(wj, Avj, n);
        T->data[j + j * k] = alpha;

        if (j == k - 1) { free(Avj); break; }

        /* v̂ = Avⱼ − αⱼvⱼ − βⱼvⱼ₋₁ */
        real_t* v_hat = (real_t*)malloc((size_t)n * sizeof(real_t));
        memcpy(v_hat, Avj, (size_t)n * sizeof(real_t));
        axpy(-alpha, vj, v_hat, n);
        if (j > 0) axpy(-beta, v_old, v_hat, n);

        /* ŵ = Aᵀwⱼ − αⱼwⱼ − γⱼwⱼ₋₁ */
        real_t* ATwj = (real_t*)malloc((size_t)n * sizeof(real_t));
        /* Compute Aᵀ * wⱼ (column-major storage) */
        for (int i = 0; i < n; i++) ATwj[i] = 0.0;
        for (int col = 0; col < n; col++) {
            real_t* A_col = (real_t*)A->data + (size_t)col * n;
            real_t wj_col = wj[col];
            for (int i = 0; i < n; i++) ATwj[i] += A_col[i] * wj_col;
        }

        real_t* w_hat = (real_t*)malloc((size_t)n * sizeof(real_t));
        memcpy(w_hat, ATwj, (size_t)n * sizeof(real_t));
        axpy(-alpha, wj, w_hat, n);
        if (j > 0) axpy(-gamma, w_old, w_hat, n);

        /* βⱼ = √|ŵᵀv̂|, γⱼ = ŵᵀv̂ / βⱼ */
        real_t dot_wh_vh = dot_product(w_hat, v_hat, n);
        if (fabs(dot_wh_vh) < 1e-14) { *actual = j + 1; free(Avj); free(v_hat); free(ATwj); free(w_hat); break; }

        beta = sqrt(fabs(dot_wh_vh));
        gamma = dot_wh_vh / beta;

        T->data[j + (j+1) * k] = beta;
        T->data[j+1 + j * k] = gamma;

        /* v_{j+1} = v̂ / β, w_{j+1} = ŵ / γ */
        real_t* vj1 = mat_col(V, j + 1);
        real_t* wj1 = mat_col(W, j + 1);
        for (int i = 0; i < n; i++) {
            vj1[i] = v_hat[i] / beta;
            wj1[i] = w_hat[i] / gamma;
        }

        v_old = vj;
        w_old = wj;
        free(Avj); free(v_hat); free(ATwj); free(w_hat);
    }

    return 0;
}

/* ================================================================
 * Block Arnoldi (MIMO)
 * ================================================================ */

int block_arnoldi(const Matrix* A, const Matrix* B_mat, int k,
                  Matrix* V, Matrix* H, int* actual) {
    int n = A->rows, m = B_mat->cols;
    int max_dim = k * m;

    if (V->cols < max_dim || H->rows < max_dim + m || H->cols < max_dim) return -1;

    matrix_set_zero(V);
    matrix_set_zero(H);

    /* First block: QR factorization of B */
    real_t* B_col = (real_t*)malloc((size_t)n * sizeof(real_t));
    int rank = 0;

    for (int j = 0; j < m; j++) {
        /* Copy column j of B */
        for (int i = 0; i < n; i++) B_col[i] = B_mat->data[i + j * n];

        /* Orthogonalize against already accepted columns */
        for (int p = 0; p < rank; p++) {
            real_t* vp = mat_col(V, p);
            real_t dot = dot_product(vp, B_col, n);
            axpy(-dot, vp, B_col, n);
        }

        real_t norm_col = vec_norm(B_col, n);
        if (norm_col > 1e-14) {
            real_t* v_rank = mat_col(V, rank);
            for (int i = 0; i < n; i++) v_rank[i] = B_col[i] / norm_col;
            rank++;
        }
    }

    /* Block Arnoldi iterations */
    for (int step = 0; step < k - 1 && rank < max_dim; step++) {
        /* Multiply A with the last m (or fewer) basis vectors */
        int start = step * m;
        if (start + m > rank) break;

        for (int jj = 0; jj < m && start + jj < rank; jj++) {
            int col_idx = start + jj;
            real_t* vc = mat_col(V, col_idx);
            mat_vec_mul(A, vc, B_col);

            /* Orthogonalize against all existing basis vectors */
            for (int p = 0; p < rank; p++) {
                real_t* vp = mat_col(V, p);
                real_t dot = dot_product(vp, B_col, n);
                if (rank < H->rows && col_idx < H->cols)
                    H->data[p + col_idx * H->rows] = dot;
                axpy(-dot, vp, B_col, n);
            }

            /* Also orthogonalize against other new vectors being added
               in this block step (deflation) */
            for (int q = 0; q < jj; q++) {
                real_t* vq = mat_col(V, rank + q);
                real_t dot = dot_product(vq, B_col, n);
                axpy(-dot, vq, B_col, n);
            }

            real_t norm_Bcol = vec_norm(B_col, n);
            if (norm_Bcol > 1e-14 && rank < max_dim) {
                real_t* v_new = mat_col(V, rank + jj);
                for (int i = 0; i < n; i++) v_new[i] = B_col[i] / norm_Bcol;
                if (rank + jj < H->rows)
                    H->data[rank + jj + col_idx * H->rows] = norm_Bcol;
            }
        }
        /* Update rank: count actual new vectors added */
        rank = (step + 1) * m;
        if (rank > max_dim) rank = max_dim;
    }

    free(B_col);
    *actual = rank;
    return 0;
}

/* ================================================================
 * Krylov-Based Model Reduction Wrappers
 * ================================================================ */

int krylov_reduce_arnoldi(const StateSpace* sys, int order,
                           ReducedModel* model) {
    int n = sys->n;
    if (n <= 0 || order <= 0 || order > n) return -1;

    Matrix V = matrix_alloc(n, order + 1);
    Matrix H = matrix_alloc(order + 1, order);

    int actual;
    int ret = arnoldi_iteration(&sys->A, sys->B.data, order, &V, &H, &actual);
    if (ret != 0 || actual < order) {
        matrix_free(&V);
        matrix_free(&H);
        return -1;
    }

    /* Only use first 'order' columns of V for projection */
    /* V is (n × order+1), use columns 0..order-1 */
    model->r = order;
    for (int j = 0; j < order; j++) {
        for (int i = 0; i < n; i++) {
            model->V.data[i + j * n] = V.data[i + j * (order + 1)];
        }
    }
    matrix_copy(&model->V, &model->W);

    /* Compute reduced system */
    real_t* Av = (real_t*)malloc((size_t)n * sizeof(real_t));
    for (int j = 0; j < order; j++) {
        mat_vec_mul(&sys->A, mat_col(&model->V, j), Av);
        for (int i = 0; i < order; i++) {
            model->Ar.data[i + j * order] =
                dot_product(mat_col_c(&model->V, i), Av, n);
        }
    }
    for (int i = 0; i < order; i++) {
        model->Br.data[i] =
            dot_product(mat_col_c(&model->V, i), sys->B.data, n);
    }
    for (int i_out = 0; i_out < model->p; i_out++) {
        for (int j = 0; j < order; j++) {
            real_t s = 0.0;
            for (int k = 0; k < n; k++) {
                s += sys->C.data[i_out + k * model->p] *
                     model->V.data[k + j * n];
            }
            model->Cr.data[i_out + j * model->p] = s;
        }
    }
    matrix_copy(&sys->D, &model->Dr);

    free(Av);
    matrix_free(&V);
    matrix_free(&H);
    return 0;
}

int krylov_reduce_rational(const StateSpace* sys,
                            const InterpConfig* cfg,
                            ReducedModel* model) {
    int n = sys->n, r = cfg->n_shifts;
    if (r <= 0 || n <= 0) return -1;

    /* Allocate temporary basis (max r*order columns) */
    int max_cols = r * cfg->order;
    Matrix V_tmp = matrix_alloc(n, max_cols);
    Matrix H_tmp = matrix_alloc(max_cols + 1, max_cols);

    int actual;
    int* orders_arr = (int*)malloc((size_t)r * sizeof(int));
    for (int i = 0; i < r; i++) orders_arr[i] = cfg->order;

    int ret = multi_shift_rational_krylov(&sys->A, sys->B.data,
                                           cfg->shifts, orders_arr, r,
                                           &V_tmp, &H_tmp, &actual);
    free(orders_arr);
    if (ret != 0 || actual < r) {
        matrix_free(&V_tmp);
        matrix_free(&H_tmp);
        return -1;
    }

    /* Copy basis to model */
    for (int j = 0; j < r; j++) {
        for (int i = 0; i < n; i++) {
            model->V.data[i + j * n] = V_tmp.data[i + j * n];
        }
    }
    matrix_copy(&model->V, &model->W);

    /* Project */
    real_t* Av = (real_t*)malloc((size_t)n * sizeof(real_t));
    for (int j = 0; j < r; j++) {
        mat_vec_mul(&sys->A, mat_col(&model->V, j), Av);
        for (int i = 0; i < r; i++) {
            model->Ar.data[i + j * r] =
                dot_product(mat_col_c(&model->V, i), Av, n);
        }
    }
    for (int i = 0; i < r; i++) {
        model->Br.data[i] =
            dot_product(mat_col_c(&model->V, i), sys->B.data, n);
    }
    for (int i_out = 0; i_out < model->p; i_out++) {
        for (int j = 0; j < r; j++) {
            real_t s = 0.0;
            for (int k = 0; k < n; k++) {
                s += sys->C.data[i_out + k * model->p] *
                     model->V.data[k + j * n];
            }
            model->Cr.data[i_out + j * model->p] = s;
        }
    }
    matrix_copy(&sys->D, &model->Dr);

    free(Av);
    matrix_free(&V_tmp);
    matrix_free(&H_tmp);
    return 0;
}

int krylov_reduce_lanczos(const StateSpace* sys, int order,
                           ReducedModel* model) {
    int n = sys->n;
    if (order > n) return -1;

    Matrix V = matrix_alloc(n, order);
    Matrix W = matrix_alloc(n, order);
    Matrix T = matrix_alloc(order, order);

    /* For Lanczos, use Cᵀ as the left starting vector */
    /* C is p × n; for SISO, Cᵀ is n × 1 */
    real_t* cT = (real_t*)malloc((size_t)n * sizeof(real_t));
    for (int i = 0; i < n; i++) cT[i] = sys->C.data[i]; /* p=1, row 0 */

    int actual;
    int ret = two_sided_lanczos(&sys->A, sys->B.data, cT, order,
                                 &V, &W, &T, &actual);
    free(cT);
    if (ret != 0) {
        matrix_free(&V); matrix_free(&W); matrix_free(&T);
        return -1;
    }

    /* Copy projection bases */
    matrix_copy(&V, &model->V);
    matrix_copy(&W, &model->W);

    /* Ar = T (tridiagonal from Lanczos) */
    matrix_copy(&T, &model->Ar);

    /* Br = Wᵀ B */
    for (int i = 0; i < order; i++) {
        model->Br.data[i] =
            dot_product(mat_col_c(&W, i), sys->B.data, n);
    }
    /* Cr = C V */
    for (int i_out = 0; i_out < model->p; i_out++) {
        for (int j = 0; j < order; j++) {
            real_t s = 0.0;
            for (int k = 0; k < n; k++) {
                s += sys->C.data[i_out + k * model->p] *
                     V.data[k + j * n];
            }
            model->Cr.data[i_out + j * model->p] = s;
        }
    }
    matrix_copy(&sys->D, &model->Dr);

    matrix_free(&V);
    matrix_free(&W);
    matrix_free(&T);
    return 0;
}

/* ================================================================
 * Local Linear Algebra Helpers
 * ================================================================ */

static real_t dot_product(const real_t* a, const real_t* b, int n) {
    real_t s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static real_t vec_norm(const real_t* v, int n) {
    return sqrt(dot_product(v, v, n));
}

static void axpy(real_t alpha, const real_t* x, real_t* y, int n) {
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

static void mat_vec_mul(const Matrix* A, const real_t* x, real_t* y) {
    for (int i = 0; i < A->rows; i++) y[i] = 0.0;
    for (int j = 0; j < A->cols; j++) {
        const real_t* col = A->data + (size_t)j * A->rows;
        real_t xj = x[j];
        for (int i = 0; i < A->rows; i++) y[i] += col[i] * xj;
    }
}

static real_t* mat_col(Matrix* m, int j) {
    return m->data + (size_t)j * m->rows;
}

static const real_t* mat_col_c(const Matrix* m, int j) {
    return m->data + (size_t)j * m->rows;
}

static int solve_linear_system(real_t* A, real_t* b, int n) {
    for (int k = 0; k < n; k++) {
        int pivot = k;
        real_t max_abs = fabs(A[k + k * n]);
        for (int i = k + 1; i < n; i++) {
            if (fabs(A[i + k * n]) > max_abs) {
                max_abs = fabs(A[i + k * n]); pivot = i;
            }
        }
        if (max_abs < 1e-14) return -1;
        if (pivot != k) {
            for (int j = k; j < n; j++) {
                real_t tmp = A[pivot + j * n]; A[pivot + j * n] = A[k + j*n]; A[k + j*n] = tmp;
            }
            real_t tmp = b[pivot]; b[pivot] = b[k]; b[k] = tmp;
        }
        real_t akk = A[k + k * n];
        for (int i = k + 1; i < n; i++) {
            real_t factor = A[i + k * n] / akk;
            for (int j = k + 1; j < n; j++) A[i + j * n] -= factor * A[k + j * n];
            b[i] -= factor * b[k];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        real_t sum = b[i];
        for (int j = i + 1; j < n; j++) sum -= A[i + j * n] * b[j];
        b[i] = sum / A[i + i * n];
    }
    return 0;
}
