/*
 * interpolatory_reduction.c — Core Implementation of Interpolatory MOR
 *
 * Implements the foundational projection-based interpolatory reduction
 * framework: constructing projection bases from rational Krylov subspaces
 * and computing reduced-order models via Petrov-Galerkin projection.
 *
 * L1-L4 covered: definitions, structures, fundamental theorems.
 *
 * Reference: Antoulas, Beattie, Gugercin — "Interpolatory Model Reduction" (2020)
 *            Grimme — "Krylov Projection Methods for Model Reduction" (1997)
 */

#include "interpolatory_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

/* ================================================================
 * Matrix Memory Management
 * ================================================================ */

Matrix matrix_alloc(int rows, int cols) {
    Matrix m;
    m.rows = rows;
    m.cols = cols;
    m.data = (real_t*)calloc((size_t)rows * cols, sizeof(real_t));
    if (!m.data && rows > 0 && cols > 0) {
        fprintf(stderr, "matrix_alloc: failed to allocate %dx%d\n", rows, cols);
    }
    return m;
}

void matrix_free(Matrix* m) {
    if (m && m->data) {
        free(m->data);
        m->data = NULL;
        m->rows = 0;
        m->cols = 0;
    }
}

void matrix_set_zero(Matrix* m) {
    if (m && m->data) {
        memset(m->data, 0, (size_t)m->rows * m->cols * sizeof(real_t));
    }
}

void matrix_copy(const Matrix* src, Matrix* dst) {
    if (!src || !dst || !src->data || !dst->data) return;
    if (src->rows != dst->rows || src->cols != dst->cols) return;
    size_t sz = (size_t)src->rows * src->cols * sizeof(real_t);
    memcpy(dst->data, src->data, sz);
}

void matrix_print(const Matrix* m, const char* name) {
    if (!m || !m->data) {
        printf("%s: (null)\n", name);
        return;
    }
    printf("%s (%dx%d):\n", name, m->rows, m->cols);
    for (int i = 0; i < m->rows && i < 12; i++) {
        printf("  ");
        for (int j = 0; j < m->cols && j < 8; j++) {
            printf("%8.4f ", m->data[i + j * m->rows]);
        }
        if (m->cols > 8) printf("...");
        printf("\n");
    }
    if (m->rows > 12) printf("  ... (%d more rows)\n", m->rows - 12);
}

/* ── Column access helpers (column-major storage) ────────────── */
static inline real_t* mat_col(Matrix* m, int j) {
    return m->data + (size_t)j * m->rows;
}

static inline const real_t* mat_col_c(const Matrix* m, int j) {
    return m->data + (size_t)j * m->rows;
}

/* ── Dot product ─────────────────────────────────────────────── */
static real_t dot_product(const real_t* a, const real_t* b, int n) {
    real_t s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

/* ── Vector 2-norm ──────────────────────────────────────────── */
static real_t vec_norm(const real_t* v, int n) {
    return sqrt(dot_product(v, v, n));
}

/* ── AXPY: y = alpha*x + y ──────────────────────────────────── */
static void axpy(real_t alpha, const real_t* x, real_t* y, int n) {
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

/* ── Matrix-vector multiply: y = A * x (column-major A) ─────── */
static void mat_vec_mul(const Matrix* A, const real_t* x, real_t* y) {
    for (int i = 0; i < A->rows; i++) y[i] = 0.0;
    for (int j = 0; j < A->cols; j++) {
        const real_t* col = mat_col_c(A, j);
        real_t xj = x[j];
        for (int i = 0; i < A->rows; i++) {
            y[i] += col[i] * xj;
        }
    }
}

/* ── Solve linear system Ax = b via Gaussian elimination with
     partial pivoting (in-place, A is destroyed, b is overwritten).
     Returns 0 on success, -1 if singular. ────────────────────── */
static int solve_linear_system(real_t* A, real_t* b, int n) {
    /* A is n×n column-major, b is n-vector */
    for (int k = 0; k < n; k++) {
        /* Partial pivot */
        int pivot = k;
        real_t max_abs = fabs(A[k + k * n]);
        for (int i = k + 1; i < n; i++) {
            real_t abs_val = fabs(A[i + k * n]);
            if (abs_val > max_abs) {
                max_abs = abs_val;
                pivot = i;
            }
        }
        if (max_abs < 1e-14) return -1; /* singular */

        /* Swap rows in A and b */
        if (pivot != k) {
            for (int j = k; j < n; j++) {
                real_t tmp = A[pivot + j * n];
                A[pivot + j * n] = A[k + j * n];
                A[k + j * n] = tmp;
            }
            real_t tmp = b[pivot];
            b[pivot] = b[k];
            b[k] = tmp;
        }

        /* Eliminate */
        real_t akk = A[k + k * n];
        for (int i = k + 1; i < n; i++) {
            real_t factor = A[i + k * n] / akk;
            for (int j = k + 1; j < n; j++) {
                A[i + j * n] -= factor * A[k + j * n];
            }
            b[i] -= factor * b[k];
        }
    }

    /* Back substitution */
    for (int i = n - 1; i >= 0; i--) {
        real_t sum = b[i];
        for (int j = i + 1; j < n; j++) {
            sum -= A[i + j * n] * b[j];
        }
        b[i] = sum / A[i + i * n];
    }
    return 0;
}

/* ================================================================
 * State-Space Memory Management
 * ================================================================ */

StateSpace ss_alloc(int n, int m, int p) {
    StateSpace sys;
    sys.n = n;
    sys.m = m;
    sys.p = p;
    sys.A = matrix_alloc(n, n);
    sys.B = matrix_alloc(n, m);
    sys.C = matrix_alloc(p, n);
    sys.D = matrix_alloc(p, m);
    return sys;
}

void ss_free(StateSpace* sys) {
    if (sys) {
        matrix_free(&sys->A);
        matrix_free(&sys->B);
        matrix_free(&sys->C);
        matrix_free(&sys->D);
        sys->n = sys->m = sys->p = 0;
    }
}

void ss_print(const StateSpace* sys, const char* name) {
    printf("=== StateSpace: %s ===\n", name);
    printf("  order: n=%d, inputs: m=%d, outputs: p=%d\n", sys->n, sys->m, sys->p);
    if (sys->n <= 6) {
        matrix_print(&sys->A, "A");
        matrix_print(&sys->B, "B");
        matrix_print(&sys->C, "C");
        matrix_print(&sys->D, "D");
    }
}

ReducedModel reduced_model_alloc(int r, int m, int p, int n_orig) {
    ReducedModel model;
    model.r = r;
    model.m = m;
    model.p = p;
    model.Ar = matrix_alloc(r, r);
    model.Br = matrix_alloc(r, m);
    model.Cr = matrix_alloc(p, r);
    model.Dr = matrix_alloc(p, m);
    model.V  = matrix_alloc(n_orig, r);
    model.W  = matrix_alloc(n_orig, r);
    return model;
}

void reduced_model_free(ReducedModel* model) {
    if (model) {
        matrix_free(&model->Ar);
        matrix_free(&model->Br);
        matrix_free(&model->Cr);
        matrix_free(&model->Dr);
        matrix_free(&model->V);
        matrix_free(&model->W);
        model->r = model->m = model->p = 0;
    }
}

void reduced_model_print(const ReducedModel* model, const char* name) {
    printf("=== ReducedModel: %s ===\n", name);
    printf("  reduced order: r=%d\n", model->r);
    if (model->r <= 4) {
        matrix_print(&model->Ar, "Ar");
        matrix_print(&model->Br, "Br");
        matrix_print(&model->Cr, "Cr");
    }
}

/* ================================================================
 * Transfer Function Evaluation
 * ================================================================ */

int transfer_function_evaluate(const StateSpace* sys,
                                complex_t s, complex_t* H) {
    int n = sys->n, m = sys->m, p = sys->p;
    if (n <= 0 || m <= 0 || p <= 0) return -1;

    /* Build (sI - A) and solve for each input column */
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));

    /* For real systems, we handle complex s by working in real arithmetic
       with real shifts. For simplicity, this implementation assumes
       s is real (evaluation on the real axis). */
    real_t s_real = creal(s);

    /* Copy -A into sI_minus_A and add s*I */
    memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sI_minus_A[i + j * n] = -sI_minus_A[i + j * n];
        }
        sI_minus_A[i + i * n] += s_real;
    }

    for (int j = 0; j < m; j++) {
        /* rhs = column j of B */
        for (int i = 0; i < n; i++) {
            rhs[i] = sys->B.data[i + j * n];
        }

        /* Solve (sI - A)x = B(:,j) */
        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);
        if (ret != 0) {
            /* (sI-A) is singular at this frequency */
            for (int i_out = 0; i_out < p; i_out++) {
                H[i_out + j * p] = CMPLX(INFINITY, 0.0);
            }
            continue;
        }

        /* H(:,j) = C*x + D(:,j) */
        for (int i_out = 0; i_out < p; i_out++) {
            real_t Cx = 0.0;
            for (int k = 0; k < n; k++) {
                Cx += sys->C.data[i_out + k * p] * rhs[k];
            }
            real_t D_val = sys->D.data[i_out + j * p];
            H[i_out + j * p] = CMPLX(Cx + D_val, 0.0);
        }
    }

    free(sI_minus_A);
    free(rhs);
    return 0;
}

real_t transfer_function_error(const StateSpace* sys,
                                const ReducedModel* model,
                                complex_t s) {
    int p = sys->p, m = sys->m;
    complex_t* H_orig = (complex_t*)malloc((size_t)p * m * sizeof(complex_t));
    complex_t* H_red  = (complex_t*)malloc((size_t)p * m * sizeof(complex_t));

    /* Evaluate original at s */
    transfer_function_evaluate(sys, s, H_orig);

    /* Evaluate reduced at s: need to construct state-space from reduced model */
    StateSpace sys_red;
    sys_red.n = model->r;
    sys_red.m = model->m;
    sys_red.p = model->p;
    sys_red.A = model->Ar;
    sys_red.B = model->Br;
    sys_red.C = model->Cr;
    sys_red.D = model->Dr;
    transfer_function_evaluate(&sys_red, s, H_red);

    /* Frobenius norm of difference */
    real_t err2 = 0.0;
    for (int i = 0; i < p * m; i++) {
        complex_t diff = H_orig[i] - H_red[i];
        err2 += creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
    }

    free(H_orig);
    free(H_red);
    return sqrt(err2);
}

/* ================================================================
 * One-Sided SISO Interpolatory Reduction
 * ================================================================ */

int interpolatory_reduce_siso(const StateSpace* sys,
                               const InterpConfig* cfg,
                               ReducedModel* model) {
    int n = sys->n;
    int r = cfg->n_shifts;
    if (r <= 0 || n <= 0) return -1;
    if (sys->m != 1 || sys->p != 1) return -1; /* SISO only */

    Matrix V = model->V;
    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    /* Build V column by column: vᵢ = (σᵢI−A)⁻¹b */
    for (int j = 0; j < r; j++) {
        real_t sigma = creal(cfg->shifts[j]);

        /* Form (σI−A) */
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                sI_minus_A[i + k * n] = -sI_minus_A[i + k * n];
            }
            sI_minus_A[i + i * n] += sigma;
        }

        /* rhs = b */
        memcpy(rhs, sys->B.data, (size_t)n * sizeof(real_t));

        /* Solve */
        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);

        if (ret != 0) {
            /* Shift is an eigenvalue of A — skip or use pseudoinverse */
            for (int i = 0; i < n; i++) V.data[i + j * n] = 0.0;
            continue;
        }

        /* Copy solution to column j of V */
        for (int i = 0; i < n; i++) {
            V.data[i + j * n] = rhs[i];
        }
    }

    /* Orthogonalize V (modified Gram-Schmidt) */
    for (int j = 0; j < r; j++) {
        real_t* vj = mat_col(&V, j);
        /* Orthogonalize against previous columns */
        for (int k = 0; k < j; k++) {
            real_t* vk = mat_col(&V, k);
            real_t dot = dot_product(vk, vj, n);
            axpy(-dot, vk, vj, n);
        }
        /* Normalize */
        real_t norm_vj = vec_norm(vj, n);
        if (norm_vj > 1e-14) {
            for (int i = 0; i < n; i++) vj[i] /= norm_vj;
        }
    }

    /* Galerkin projection: W = V */
    matrix_copy(&V, &model->W);

    /* Compute reduced matrices (dense multiply) */
    /* Ar = Vᵀ A V */
    real_t* AV = (real_t*)malloc((size_t)n * model->r * sizeof(real_t));
    for (int j = 0; j < model->r; j++) {
        mat_vec_mul(&sys->A, mat_col(&V, j), AV + (size_t)j * n);
    }
    /* Ar(i,j) = V(:,i)ᵀ AV(:,j) */
    for (int i = 0; i < model->r; i++) {
        for (int j = 0; j < model->r; j++) {
            model->Ar.data[i + j * model->r] =
                dot_product(mat_col_c(&V, i), AV + (size_t)j * n, n);
        }
    }

    /* Br = Vᵀ B */
    for (int i = 0; i < model->r; i++) {
        model->Br.data[i] = dot_product(mat_col_c(&V, i), sys->B.data, n);
    }

    /* Cr = C V */
    for (int i = 0; i < model->p; i++) {
        for (int j = 0; j < model->r; j++) {
            real_t sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += sys->C.data[i + k * model->p] * V.data[k + j * n];
            }
            model->Cr.data[i + j * model->p] = sum;
        }
    }

    /* Dr = D */
    matrix_copy(&sys->D, &model->Dr);

    free(rhs);
    free(sI_minus_A);
    free(AV);
    return 0;
}

/* ================================================================
 * Two-Sided Interpolatory Reduction
 * ================================================================ */

int interpolatory_reduce_two_sided(const StateSpace* sys,
                                    const InterpConfig* cfg,
                                    ReducedModel* model) {
    int n = sys->n;
    int r = cfg->n_shifts;
    if (r <= 0 || n <= 0) return -1;

    Matrix V = model->V;
    Matrix W = model->W;

    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    /* Build right basis V: columns = (σᵢI−A)⁻¹B */
    for (int j = 0; j < r; j++) {
        real_t sigma = creal(cfg->shifts[j]);
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                sI_minus_A[i + k * n] = -sI_minus_A[i + k * n];
            }
            sI_minus_A[i + i * n] += sigma;
        }
        memcpy(rhs, sys->B.data, (size_t)n * sizeof(real_t));

        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);
        if (ret == 0) {
            for (int i = 0; i < n; i++) V.data[i + j * n] = rhs[i];
        }
    }

    /* Build left basis W: columns = (σᵢI−Aᵀ)⁻¹Cᵀ */
    for (int j = 0; j < r; j++) {
        real_t sigma = creal(cfg->shifts[j]);
        /* Form (σI − Aᵀ): same as transpose of (σI − A) */
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                /* Transpose: sI_minus_A(k,i) = −A(i,k) + σδ_{i,k} */
                sI_minus_A[k + i * n] = -sys->A.data[i + k * n];
            }
            sI_minus_A[i + i * n] += sigma;
        }

        /* rhs = Cᵀ(:,j) — for SISO, C is 1×n, Cᵀ is n×1 */
        memcpy(rhs, sys->C.data, (size_t)n * sizeof(real_t));

        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);
        if (ret == 0) {
            for (int i = 0; i < n; i++) W.data[i + j * n] = rhs[i];
        }
    }

    /* Biorthogonalize V and W: WᵀV = I */
    for (int j = 0; j < r; j++) {
        real_t* vj = mat_col(&V, j);
        real_t* wj = mat_col(&W, j);

        for (int k = 0; k < j; k++) {
            real_t* vk = mat_col(&V, k);
            real_t* wk = mat_col(&W, k);
            real_t dot_v = dot_product(wk, vj, n);
            axpy(-dot_v, vk, vj, n);
            real_t dot_w = dot_product(vk, wj, n);
            axpy(-dot_w, wk, wj, n);
        }

        /* Normalize: wjᵀvj = 1 */
        real_t dot_wv = dot_product(wj, vj, n);
        if (fabs(dot_wv) < 1e-14) continue;

        real_t scale_v = 1.0 / sqrt(fabs(dot_wv));
        real_t scale_w = (dot_wv > 0 ? 1.0 : -1.0) / sqrt(fabs(dot_wv));
        for (int i = 0; i < n; i++) {
            vj[i] *= scale_v;
            wj[i] *= scale_w;
        }
    }

    /* Compute reduced system: Ar = WᵀAV, Br = WᵀB, Cr = CV */
    real_t* AV = (real_t*)malloc((size_t)n * r * sizeof(real_t));
    for (int j = 0; j < r; j++) {
        mat_vec_mul(&sys->A, mat_col(&V, j), AV + (size_t)j * n);
    }
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) {
            model->Ar.data[i + j * r] =
                dot_product(mat_col_c(&W, i), AV + (size_t)j * n, n);
        }
    }
    for (int i = 0; i < r; i++) {
        model->Br.data[i] = dot_product(mat_col_c(&W, i), sys->B.data, n);
    }
    for (int i = 0; i < model->p; i++) {
        for (int j = 0; j < r; j++) {
            real_t sum = 0.0;
            for (int k = 0; k < n; k++) {
                sum += sys->C.data[i + k * model->p] * V.data[k + j * n];
            }
            model->Cr.data[i + j * model->p] = sum;
        }
    }
    matrix_copy(&sys->D, &model->Dr);

    free(rhs);
    free(sI_minus_A);
    free(AV);
    return 0;
}

/* ================================================================
 * MIMO Tangential Interpolatory Reduction
 *   Full standalone implementation for multi-input multi-output
 *   tangential interpolatory model reduction.
 * ================================================================ */

int interpolatory_reduce_mimo_tangential(const StateSpace* sys,
                                          const InterpConfig* cfg,
                                          const complex_t* r_hat,
                                          const complex_t* l_hat,
                                          ReducedModel* model) {
    int n = sys->n, m = sys->m, p = sys->p;
    int r = cfg->n_shifts;
    if (r <= 0 || n <= 0) return -1;

    Matrix* V = &model->V;
    Matrix* W = &model->W;

    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* Br = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    /* Build right basis: vᵢ = (σᵢI−A)⁻¹(B·r̂ᵢ) */
    for (int j = 0; j < r; j++) {
        real_t sigma = creal(cfg->shifts[j]);

        /* Multiply B * r̂_j → rhs */
        memset(rhs, 0, (size_t)n * sizeof(real_t));
        for (int k = 0; k < m; k++) {
            real_t r_k = creal(r_hat[k + j * m]);
            for (int i = 0; i < n; i++) {
                rhs[i] += sys->B.data[i + k * n] * r_k;
            }
        }

        /* Form (σI−A) */
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                sI_minus_A[i + k * n] = -sI_minus_A[i + k * n];
            }
            sI_minus_A[i + i * n] += sigma;
        }

        /* Solve */
        memcpy(Br, rhs, (size_t)n * sizeof(real_t));
        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, Br, n);
        free(A_copy);
        if (ret == 0) {
            for (int i = 0; i < n; i++) V->data[i + j * n] = Br[i];
        }
    }

    /* Build left basis: wᵢ = (σᵢI−Aᵀ)⁻¹(Cᵀ·ℓ̂ᵢ) */
    for (int j = 0; j < r; j++) {
        real_t sigma = creal(cfg->shifts[j]);

        /* Multiply Cᵀ * ℓ̂_j → rhs */
        memset(rhs, 0, (size_t)n * sizeof(real_t));
        for (int k = 0; k < p; k++) {
            real_t l_k = creal(l_hat[k + j * p]);
            for (int i = 0; i < n; i++) {
                rhs[i] += sys->C.data[k + i * p] * l_k;
            }
        }

        /* Form (σI−Aᵀ) */
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < n; k++) {
                sI_minus_A[k + i * n] = -sys->A.data[i + k * n];
            }
            sI_minus_A[i + i * n] += sigma;
        }

        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);
        if (ret == 0) {
            for (int i = 0; i < n; i++) W->data[i + j * n] = rhs[i];
        }
    }

    /* Biorthogonalize and project (same as two-sided) */
    for (int j = 0; j < r; j++) {
        real_t* vj = mat_col(V, j);
        real_t* wj = mat_col(W, j);
        for (int k = 0; k < j; k++) {
            real_t* vk = mat_col(V, k);
            real_t* wk = mat_col(W, k);
            real_t dv = dot_product(wk, vj, n);
            axpy(-dv, vk, vj, n);
            real_t dw = dot_product(vk, wj, n);
            axpy(-dw, wk, wj, n);
        }
        real_t d = dot_product(wj, vj, n);
        if (fabs(d) < 1e-14) continue;
        real_t sv = 1.0 / sqrt(fabs(d));
        real_t sw = (d > 0 ? 1.0 : -1.0) / sqrt(fabs(d));
        for (int i = 0; i < n; i++) { vj[i] *= sv; wj[i] *= sw; }
    }

    /* Ar = WᵀAV, Br = WᵀB, Cr = CV */
    real_t* AV = (real_t*)malloc((size_t)n * r * sizeof(real_t));
    for (int j = 0; j < r; j++)
        mat_vec_mul(&sys->A, mat_col(V, j), AV + (size_t)j * n);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            model->Ar.data[i + j * r] =
                dot_product(mat_col_c(W, i), AV + (size_t)j * n, n);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++)
            model->Br.data[i + j * r] =
                dot_product(mat_col_c(W, i), sys->B.data + (size_t)j * n, n);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < r; j++) {
            real_t s = 0.0;
            for (int k = 0; k < n; k++)
                s += sys->C.data[i + k * p] * V->data[k + j * n];
            model->Cr.data[i + j * p] = s;
        }
    matrix_copy(&sys->D, &model->Dr);

    free(rhs); free(Br); free(sI_minus_A); free(AV);
    return 0;
}
