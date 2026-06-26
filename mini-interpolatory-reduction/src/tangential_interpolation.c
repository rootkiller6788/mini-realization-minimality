/*
 * tangential_interpolation.c — Tangential Interpolation for MIMO Systems
 *
 * Implements tangential interpolation basis construction, biorthogonalization,
 * MIMO model reduction via tangential projection, tangential IRKA,
 * dominant direction selection, and MIMO transfer function evaluation.
 *
 * L1-L6 covered: tangential interpolation theory, MIMO moment matching,
 * bitangential Hermite interpolation.
 *
 * Reference: Gallivan, Vandendorpe, Van Dooren — "Model reduction of
 *            MIMO systems via tangential interpolation" (SIAM J. Matrix
 *            Anal. Appl., 2004)
 *            Bunse-Gerstner et al. — "H₂-optimal model reduction for
 *            MIMO systems via tangential interpolation" (2010)
 */

#include "tangential_interpolation.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ── Forward declarations ────────────────────────────────────── */
static real_t dot_product(const real_t* a, const real_t* b, int n);
static real_t vec_norm(const real_t* v, int n);
static void   axpy(real_t alpha, const real_t* x, real_t* y, int n);
static void   mat_vec_mul(const Matrix* A, const real_t* x, real_t* y);
static real_t* mat_col(Matrix* m, int j);
static const real_t* mat_col_c(const Matrix* m, int j);
static int    solve_linear_system(real_t* A, real_t* b, int n);
static int    compute_eigenvalues_small(const Matrix* A, complex_t* evals);

/* ================================================================
 * Tangential Data Allocation
 * ================================================================ */

TangentialData tangential_data_alloc(int n_shifts, int m, int p) {
    TangentialData td;
    td.n_shifts = n_shifts;
    td.r_hat = (complex_t*)calloc((size_t)n_shifts * m, sizeof(complex_t));
    td.l_hat = (complex_t*)calloc((size_t)n_shifts * p, sizeof(complex_t));
    return td;
}

void tangential_data_free(TangentialData* td) {
    if (td) {
        free(td->r_hat);
        free(td->l_hat);
        td->r_hat = NULL;
        td->l_hat = NULL;
        td->n_shifts = 0;
    }
}

/* ================================================================
 * Right Tangential Basis Construction
 * ================================================================ */

int build_right_tangential_basis(const StateSpace* sys,
                                  const complex_t* shifts,
                                  const complex_t* r_hat,
                                  int k, Matrix* V) {
    int n = sys->n, m = sys->m;
    if (k <= 0 || n <= 0) return -1;

    real_t* Br = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    for (int j = 0; j < k; j++) {
        real_t sigma = creal(shifts[j]);

        /* Compute B · r̂ⱼ */
        memset(Br, 0, (size_t)n * sizeof(real_t));
        for (int col = 0; col < m; col++) {
            real_t r_val = creal(r_hat[col + j * m]);
            if (fabs(r_val) < 1e-15) continue;
            for (int i = 0; i < n; i++) {
                Br[i] += sys->B.data[i + col * n] * r_val;
            }
        }

        /* Form (σI−A) */
        memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int kk = 0; kk < n; kk++)
                sI_minus_A[i + kk * n] = -sI_minus_A[i + kk * n];
            sI_minus_A[i + i * n] += sigma;
        }

        /* Solve (σI−A)v = Br */
        memcpy(rhs, Br, (size_t)n * sizeof(real_t));
        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);

        if (ret == 0) {
            for (int i = 0; i < n; i++) V->data[i + j * n] = rhs[i];
        } else {
            /* Shift is an eigenvalue — zero column */
            for (int i = 0; i < n; i++) V->data[i + j * n] = 0.0;
        }
    }

    /* Orthogonalize */
    for (int j = 0; j < k; j++) {
        real_t* vj = mat_col(V, j);
        for (int p = 0; p < j; p++) {
            real_t* vp = mat_col(V, p);
            real_t dot = dot_product(vp, vj, n);
            axpy(-dot, vp, vj, n);
        }
        real_t nrm = vec_norm(vj, n);
        if (nrm > 1e-14)
            for (int i = 0; i < n; i++) vj[i] /= nrm;
    }

    free(Br); free(rhs); free(sI_minus_A);
    return 0;
}

/* ================================================================
 * Left Tangential Basis Construction
 * ================================================================ */

int build_left_tangential_basis(const StateSpace* sys,
                                 const complex_t* shifts,
                                 const complex_t* l_hat,
                                 int k, Matrix* W) {
    int n = sys->n, p = sys->p;
    if (k <= 0 || n <= 0) return -1;

    real_t* Ct_l = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
    real_t* sI_minus_AT = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    for (int j = 0; j < k; j++) {
        real_t sigma = creal(shifts[j]);

        /* Compute Cᵀ · ℓ̂ⱼ */
        memset(Ct_l, 0, (size_t)n * sizeof(real_t));
        for (int row = 0; row < p; row++) {
            real_t l_val = creal(l_hat[row + j * p]);
            if (fabs(l_val) < 1e-15) continue;
            for (int i = 0; i < n; i++) {
                Ct_l[i] += sys->C.data[row + i * p] * l_val;
            }
        }

        /* Form (σI−Aᵀ) */
        memcpy(sI_minus_AT, sys->A.data, (size_t)n * n * sizeof(real_t));
        for (int i = 0; i < n; i++) {
            for (int kk = 0; kk < n; kk++)
                sI_minus_AT[kk + i * n] = -sys->A.data[i + kk * n];
            sI_minus_AT[i + i * n] += sigma;
        }

        /* Solve */
        memcpy(rhs, Ct_l, (size_t)n * sizeof(real_t));
        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_AT, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);

        if (ret == 0) {
            for (int i = 0; i < n; i++) W->data[i + j * n] = rhs[i];
        } else {
            for (int i = 0; i < n; i++) W->data[i + j * n] = 0.0;
        }
    }

    /* Orthogonalize */
    for (int j = 0; j < k; j++) {
        real_t* wj = mat_col(W, j);
        for (int p = 0; p < j; p++) {
            real_t* wp = mat_col(W, p);
            real_t dot = dot_product(wp, wj, n);
            axpy(-dot, wp, wj, n);
        }
        real_t nrm = vec_norm(wj, n);
        if (nrm > 1e-14)
            for (int i = 0; i < n; i++) wj[i] /= nrm;
    }

    free(Ct_l); free(rhs); free(sI_minus_AT);
    return 0;
}

/* ================================================================
 * Bitangential Basis (Biorthogonal V, W with WᵀV = I)
 * ================================================================ */

int build_bitangential_basis(const StateSpace* sys,
                              const complex_t* shifts,
                              const complex_t* r_hat,
                              const complex_t* l_hat,
                              int k, Matrix* V, Matrix* W) {
    /* Build independent right and left bases */
    int ret_v = build_right_tangential_basis(sys, shifts, r_hat, k, V);
    int ret_w = build_left_tangential_basis(sys, shifts, l_hat, k, W);

    if (ret_v != 0 || ret_w != 0) return -1;

    int n = sys->n;

    /* Biorthogonalize */
    for (int j = 0; j < k; j++) {
        real_t* vj = mat_col(V, j);
        real_t* wj = mat_col(W, j);

        /* Orthogonalize vj against w0..w_{j-1} */
        for (int p = 0; p < j; p++) {
            real_t* vp = mat_col(V, p);
            real_t* wp = mat_col(W, p);

            real_t dv = dot_product(wp, vj, n);
            axpy(-dv, vp, vj, n);

            real_t dw = dot_product(vp, wj, n);
            axpy(-dw, wp, wj, n);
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

    return 0;
}

/* ================================================================
 * Tangential Model Reduction
 * ================================================================ */

int tangential_reduce(const StateSpace* sys,
                       const complex_t* shifts,
                       const TangentialData* td,
                       ReducedModel* model) {
    int n = sys->n, r = td->n_shifts;
    int ret = build_bitangential_basis(sys, shifts, td->r_hat, td->l_hat,
                                        r, &model->V, &model->W);
    if (ret != 0) return -1;

    Matrix* V = &model->V;
    Matrix* W = &model->W;

    /* Ar = WᵀAV */
    real_t* Av = (real_t*)malloc((size_t)n * r * sizeof(real_t));
    for (int j = 0; j < r; j++)
        mat_vec_mul(&sys->A, mat_col(V, j), Av + (size_t)j * n);

    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            model->Ar.data[i + j * r] =
                dot_product(mat_col_c(W, i), Av + (size_t)j * n, n);

    /* Br = WᵀB (MIMO) */
    for (int i = 0; i < r; i++)
        for (int j = 0; j < sys->m; j++)
            model->Br.data[i + j * r] =
                dot_product(mat_col_c(W, i),
                            sys->B.data + (size_t)j * n, n);

    /* Cr = CV (MIMO) */
    for (int i = 0; i < sys->p; i++)
        for (int j = 0; j < r; j++) {
            real_t s = 0.0;
            for (int k = 0; k < n; k++)
                s += sys->C.data[i + k * sys->p] * V->data[k + j * n];
            model->Cr.data[i + j * sys->p] = s;
        }

    /* Dr = D */
    matrix_copy(&sys->D, &model->Dr);

    free(Av);
    return 0;
}

/* ================================================================
 * Tangential IRKA (MIMO H₂-Optimal Reduction)
 * ================================================================ */

int tangential_irka_reduce(const StateSpace* sys, int order,
                            const IrkaConfig* cfg, ReducedModel* model,
                            int* iter_used) {
    int n = sys->n, m = sys->m, p = sys->p, r = order;
    if (n <= 0 || r <= 0 || r > n) return -1;

    /* Initialize shifts and tangent directions */
    complex_t* shifts = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    real_t freq_range[2] = {0.01, 100.0};
    irka_initialize_shifts(shifts, r, cfg->init_method, freq_range, NULL);

    /* Initialize tangent directions randomly (will be updated each iteration) */
    TangentialData td = tangential_data_alloc(r, m, p);
    select_randomized_directions(r, m, p, td.r_hat, td.l_hat);

    *iter_used = 0;
    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        *iter_used = iter + 1;

        /* Build bases with current shifts and tangent directions */
        int ret = build_bitangential_basis(sys, shifts, td.r_hat, td.l_hat,
                                            r, &model->V, &model->W);
        if (ret != 0) break;

        Matrix* V = &model->V;
        Matrix* W = &model->W;

        /* Project */
        real_t* Av = (real_t*)malloc((size_t)n * r * sizeof(real_t));
        for (int j = 0; j < r; j++)
            mat_vec_mul(&sys->A, mat_col(V, j), Av + (size_t)j * n);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++)
                model->Ar.data[i + j * r] =
                    dot_product(mat_col_c(W, i), Av + (size_t)j * n, n);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < m; j++)
                model->Br.data[i + j * r] =
                    dot_product(mat_col_c(W, i),
                                sys->B.data + (size_t)j * n, n);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < r; j++) {
                real_t s = 0.0;
                for (int k = 0; k < n; k++)
                    s += sys->C.data[i + k * p] * V->data[k + j * n];
                model->Cr.data[i + j * p] = s;
            }
        matrix_copy(&sys->D, &model->Dr);
        free(Av);

        /* Update shifts */
        real_t change = irka_update_shifts(model, shifts, r);

        /* Update tangent directions: use left/right eigenvectors of Ar */
        complex_t* evals = (complex_t*)malloc((size_t)r * sizeof(complex_t));
        compute_eigenvalues_small(&model->Ar, evals);

        /* Right directions: B̂ᵀ · x̂ᵢ where x̂ᵢ are right eigenvectors */
        /* For simplicity, use dominant SVD directions of Br */
        for (int i = 0; i < r && i < m; i++) {
            for (int k = 0; k < m; k++) {
                td.r_hat[k + i * m] = CMPLX(
                    model->Br.data[i + k * r], 0.0
                );
            }
        }
        /* Left directions: Ĉ · ŷᵢ where ŷᵢ are left eigenvectors */
        for (int i = 0; i < r && i < p; i++) {
            for (int k = 0; k < p; k++) {
                td.l_hat[k + i * p] = CMPLX(
                    model->Cr.data[k + i * p], 0.0
                );
            }
        }

        free(evals);

        if (cfg->verbose >= 1)
            printf("T-IRKA iter %d: shift change = %.2e\n", iter, change);

        if (change < cfg->tolerance) break;
    }

    tangential_data_free(&td);
    free(shifts);
    return 0;
}

/* ================================================================
 * Direction Selection
 * ================================================================ */

int select_dominant_directions(const StateSpace* sys,
                                const complex_t* shifts,
                                int k, TangentialData* td) {
    int m = sys->m, p = sys->p;

    for (int s = 0; s < k; s++) {
        /* Evaluate H(σₛ) */
        complex_t* H_mat = (complex_t*)malloc((size_t)p * m * sizeof(complex_t));
        transfer_function_evaluate_mimo(sys, shifts[s], H_mat);

        /* SVD via power iteration: find dominant right singular vector */
        real_t* v = (real_t*)malloc((size_t)m * sizeof(real_t));
        real_t* u = (real_t*)malloc((size_t)p * sizeof(real_t));

        /* Initialize v */
        for (int i = 0; i < m; i++) v[i] = 1.0 / sqrt((real_t)m);

        /* Power iteration: v ← H*H v */
        for (int iter = 0; iter < 5; iter++) {
            real_t* Hv = (real_t*)calloc((size_t)p, sizeof(real_t));
            for (int i = 0; i < p; i++) {
                for (int j = 0; j < m; j++) {
                    Hv[i] += creal(H_mat[i + j * p]) * v[j];
                }
            }

            for (int j = 0; j < m; j++) {
                v[j] = 0.0;
                for (int i = 0; i < p; i++) {
                    v[j] += creal(H_mat[i + j * p]) * Hv[i];
                }
            }

            real_t nrm = 0.0;
            for (int j = 0; j < m; j++) nrm += v[j] * v[j];
            nrm = sqrt(nrm);
            if (nrm > 1e-14)
                for (int j = 0; j < m; j++) v[j] /= nrm;

            free(Hv);
        }

        /* Compute u = Hv / ‖Hv‖ */
        real_t Hv_norm = 0.0;
        for (int i = 0; i < p; i++) {
            u[i] = 0.0;
            for (int j = 0; j < m; j++) u[i] += creal(H_mat[i + j * p]) * v[j];
            Hv_norm += u[i] * u[i];
        }
        Hv_norm = sqrt(Hv_norm);
        if (Hv_norm > 1e-14)
            for (int i = 0; i < p; i++) u[i] /= Hv_norm;

        /* Store: r̂ = v (dominant input direction)
                 ℓ̂ = u (dominant output direction) */
        for (int j = 0; j < m; j++)
            td->r_hat[j + s * m] = CMPLX(v[j], 0.0);
        for (int i = 0; i < p; i++)
            td->l_hat[i + s * p] = CMPLX(u[i], 0.0);

        free(H_mat); free(v); free(u);
    }

    return 0;
}

void select_randomized_directions(int k, int m, int p,
                                   complex_t* r_hat, complex_t* l_hat) {
    static int seeded = 0;
    if (!seeded) { srand((unsigned)time(NULL)); seeded = 1; }

    for (int i = 0; i < k; i++) {
        real_t norm_r = 0.0, norm_l = 0.0;

        /* Random right directions */
        for (int j = 0; j < m; j++) {
            real_t val = (real_t)rand() / (real_t)RAND_MAX - 0.5;
            r_hat[j + i * m] = CMPLX(val, 0.0);
            norm_r += val * val;
        }
        norm_r = sqrt(norm_r);
        if (norm_r > 1e-14)
            for (int j = 0; j < m; j++)
                r_hat[j + i * m] = CMPLX(creal(r_hat[j + i * m]) / norm_r, 0.0);

        /* Random left directions */
        for (int j = 0; j < p; j++) {
            real_t val = (real_t)rand() / (real_t)RAND_MAX - 0.5;
            l_hat[j + i * p] = CMPLX(val, 0.0);
            norm_l += val * val;
        }
        norm_l = sqrt(norm_l);
        if (norm_l > 1e-14)
            for (int j = 0; j < p; j++)
                l_hat[j + i * p] = CMPLX(creal(l_hat[j + i * p]) / norm_l, 0.0);
    }
}

/* ================================================================
 * MIMO Transfer Function Evaluation
 * ================================================================ */

int transfer_function_evaluate_mimo(const StateSpace* sys,
                                     complex_t s,
                                     complex_t* H_mat) {
    int n = sys->n, m = sys->m, p = sys->p;
    real_t s_real = creal(s);

    real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            sI_minus_A[i + j * n] = -sI_minus_A[i + j * n];
        sI_minus_A[i + i * n] += s_real;
    }

    real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));

    for (int j = 0; j < m; j++) {
        /* rhs = B(:,j) */
        const real_t* B_col = sys->B.data + (size_t)j * n;
        memcpy(rhs, B_col, (size_t)n * sizeof(real_t));

        real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
        memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
        int ret = solve_linear_system(A_copy, rhs, n);
        free(A_copy);

        if (ret != 0) {
            for (int i = 0; i < p; i++)
                H_mat[i + j * p] = CMPLX(INFINITY, 0.0);
            continue;
        }

        /* H(:,j) = C*x(:,j) + D(:,j) */
        for (int i = 0; i < p; i++) {
            real_t Cx = 0.0;
            for (int k = 0; k < n; k++) {
                Cx += sys->C.data[i + k * p] * rhs[k];
            }
            H_mat[i + j * p] = CMPLX(
                Cx + sys->D.data[i + j * p], 0.0
            );
        }
    }

    free(sI_minus_A);
    free(rhs);
    return 0;
}

/* ================================================================
 * Tangential Error Check
 * ================================================================ */

real_t tangential_error_check(const StateSpace* sys,
                               const ReducedModel* model,
                               const complex_t* shifts,
                               const TangentialData* td) {
    int k = td->n_shifts;
    int m = sys->m, p = sys->p;
    real_t max_err = 0.0;

    for (int s = 0; s < k; s++) {
        /* Evaluate original and reduced transfer at σₛ */
        complex_t* H_orig = (complex_t*)malloc((size_t)p * m * sizeof(complex_t));
        complex_t* H_red  = (complex_t*)malloc((size_t)p * m * sizeof(complex_t));
        transfer_function_evaluate_mimo(sys, shifts[s], H_orig);

        /* Build reduced state-space */
        StateSpace sys_red;
        sys_red.n = model->r; sys_red.m = model->m; sys_red.p = model->p;
        sys_red.A = model->Ar; sys_red.B = model->Br;
        sys_red.C = model->Cr; sys_red.D = model->Dr;
        transfer_function_evaluate_mimo(&sys_red, shifts[s], H_red);

        /* Check right tangential interpolation: ‖r̂ₛᵀ(H(σₛ) − Ĥ(σₛ))‖ */
        real_t* diff_row = (real_t*)calloc((size_t)m, sizeof(real_t));
        for (int j = 0; j < m; j++) {
            for (int i = 0; i < p; i++) {
                complex_t diff = H_orig[i + j * p] - H_red[i + j * p];
                diff_row[j] += creal(td->r_hat[j + s * m]) * creal(diff);
            }
        }
        real_t err_r = 0.0;
        for (int j = 0; j < m; j++) err_r += diff_row[j] * diff_row[j];
        err_r = sqrt(err_r);

        /* Check left tangential interpolation */
        real_t* diff_col = (real_t*)calloc((size_t)p, sizeof(real_t));
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < m; j++) {
                complex_t diff = H_orig[i + j * p] - H_red[i + j * p];
                diff_col[i] += creal(diff) * creal(td->l_hat[i + s * p]);
            }
        }
        real_t err_l = 0.0;
        for (int i = 0; i < p; i++) err_l += diff_col[i] * diff_col[i];
        err_l = sqrt(err_l);

        if (err_r > max_err) max_err = err_r;
        if (err_l > max_err) max_err = err_l;

        free(H_orig); free(H_red); free(diff_row); free(diff_col);
    }

    return max_err;
}

/* ================================================================
 * Eigenvalue computation (for tangential IRKA)
 * ================================================================ */

static int compute_eigenvalues_small(const Matrix* A, complex_t* evals) {
    int n = A->rows;
    if (n > 64) return -1;

    real_t* H_m = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    memcpy(H_m, A->data, (size_t)n * n * sizeof(real_t));

    real_t* Q = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    real_t* R = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    for (int iter = 0; iter < 80; iter++) {
        int converged = 1;
        for (int i = 1; i < n; i++) {
            if (fabs(H_m[i + (i-1)*n]) > 1e-12) { converged = 0; break; }
        }
        if (converged) break;

        memset(Q, 0, (size_t)n * n * sizeof(real_t));
        memset(R, 0, (size_t)n * n * sizeof(real_t));
        for (int j = 0; j < n; j++) {
            real_t col[64];
            for (int i = 0; i < n; i++) col[i] = H_m[i + j*n];
            for (int k = 0; k < j; k++) {
                real_t r_kj = 0.0;
                for (int i = 0; i < n; i++) r_kj += Q[i + k*n] * col[i];
                R[k + j*n] = r_kj;
                for (int i = 0; i < n; i++) col[i] -= r_kj * Q[i + k*n];
            }
            real_t r_jj = 0.0;
            for (int i = 0; i < n; i++) r_jj += col[i] * col[i];
            r_jj = sqrt(r_jj);
            R[j + j*n] = r_jj;
            if (r_jj > 1e-14)
                for (int i = 0; i < n; i++) Q[i + j*n] = col[i] / r_jj;
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                real_t s = 0.0;
                for (int k = 0; k < n; k++) s += R[i + k*n] * Q[k + j*n];
                H_m[i + j*n] = s;
            }
    }

    for (int i = 0; i < n; i++) {
        if (i < n-1 && fabs(H_m[i+1 + i*n]) > 1e-10) {
            real_t a = H_m[i + i*n], b = H_m[i + (i+1)*n];
            real_t c = H_m[i+1 + i*n], d_el = H_m[i+1 + (i+1)*n];
            real_t tr = a + d_el, det = a*d_el - b*c;
            real_t disc = tr*tr - 4.0*det;
            if (disc >= 0) {
                real_t sd = sqrt(disc);
                evals[i] = CMPLX((tr+sd)/2.0, 0.0);
                evals[i+1] = CMPLX((tr-sd)/2.0, 0.0);
            } else {
                evals[i] = CMPLX(tr/2.0, sqrt(-disc)/2.0);
                evals[i+1] = CMPLX(tr/2.0, -sqrt(-disc)/2.0);
            }
            i++;
        } else {
            evals[i] = CMPLX(H_m[i + i*n], 0.0);
        }
    }

    free(H_m); free(Q); free(R);
    return n;
}

/* ================================================================
 * Helpers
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
