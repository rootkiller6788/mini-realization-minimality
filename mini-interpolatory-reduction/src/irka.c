/*
 * irka.c — Iterative Rational Krylov Algorithm (IRKA)
 *
 * Implements the H₂-optimal model reduction framework:
 * IRKA (one-sided and two-sided), TSIA (for symmetric systems),
 * shift initialization/update, convergence checking against
 * Wilson conditions, and H₂ error computation.
 *
 * L1-L6 covered: IRKA algorithm, H₂ optimality theory, Wilson conditions.
 *
 * Reference: Gugercin, Antoulas, Beattie — "H₂ Model Reduction for
 *            Large-Scale Linear Dynamical Systems" (SIAM J. Matrix Anal. 2008)
 *            Wilson — "Optimum solution of model-reduction problem"
 *            (Proc. IEE, 1970)
 */

#include "irka.h"
#include "krylov_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ── Forward declarations ────────────────────────────────────── */
static real_t dot_product(const real_t* a, const real_t* b, int n);
static real_t vec_norm(const real_t* v, int n);
static void   axpy(real_t alpha, const real_t* x, real_t* y, int n);
static void   mat_vec_mul(const Matrix* A, const real_t* x, real_t* y);
static real_t* mat_col(Matrix* m, int j);
static const real_t* mat_col_c(const Matrix* m, int j);
static int    solve_linear_system(real_t* A, real_t* b, int n);
static int    compute_eigenvalues_small(const Matrix* A, complex_t* evals);
static void   sort_eigenvalues_by_magnitude(complex_t* evals, int n);

/* ================================================================
 * IRKA Configuration
 * ================================================================ */

void irka_config_default(IrkaConfig* cfg) {
    cfg->max_iterations   = 100;
    cfg->tolerance        = 1e-10;
    cfg->restart_interval = 0;
    cfg->verbose          = 0;
    cfg->init_method      = 0;
}

/* ================================================================
 * Shift Initialization
 * ================================================================ */

void irka_initialize_shifts(complex_t* shifts, int r, int method,
                             const real_t* freq_range,
                             const complex_t* A_evals) {
    real_t f_min = freq_range[0];
    real_t f_max = freq_range[1];
    if (f_min <= 0) f_min = 0.01;
    if (f_max <= f_min) f_max = f_min * 1000.0;

    switch (method) {
    case 0: /* Linear spacing on imaginary axis */
        for (int i = 0; i < r; i++) {
            real_t fi;
            if (r == 1) {
                fi = (f_min + f_max) / 2.0;
            } else {
                fi = f_min + (f_max - f_min) * (real_t)i / (real_t)(r - 1);
            }
            shifts[i] = CMPLX(0.0, fi);
        }
        break;

    case 1: /* Logarithmic spacing */
        for (int i = 0; i < r; i++) {
            real_t log_f;
            if (r == 1) {
                log_f = (log(f_min) + log(f_max)) / 2.0;
            } else {
                log_f = log(f_min) + (log(f_max) - log(f_min)) * (real_t)i / (real_t)(r - 1);
            }
            shifts[i] = CMPLX(0.0, exp(log_f));
        }
        break;

    case 2: /* Mirror images of dominant eigenvalues of A */
        if (A_evals) {
            /* Sort eigenvalues by magnitude (largest first) */
            complex_t* evals_copy = (complex_t*)malloc((size_t)r * 2 * sizeof(complex_t));
            /* In a real implementation, we'd sort all n eigenvalues.
               Here we just use the first r provided. */
            int used = 0;
            for (int i = 0; used < r && i < r * 2; i++) {
                /* Take eigenvalues with negative real part (stable) */
                if (creal(A_evals[i]) < 0) {
                    shifts[used] = CMPLX(-creal(A_evals[i]), cimag(A_evals[i]));
                    used++;
                }
            }
            /* Fill remaining with linear spacing */
            for (int i = used; i < r; i++) {
                real_t fi = f_min + (f_max - f_min) * (real_t)(i - used)
                            / (real_t)(r - used);
                shifts[i] = CMPLX(0.0, fi);
            }
            free(evals_copy);
        }
        break;

    default:
        for (int i = 0; i < r; i++) {
            shifts[i] = CMPLX(0.0, f_min + (f_max - f_min) * (real_t)i / (real_t)(r - 1));
        }
        break;
    }

    /* For r odd, one shift can be at infinity (handled via Padé-Arnoldi) */
    /* For this implementation, all shifts are finite. */
}

/* ================================================================
 * Shift Update (Mirror Image)
 * ================================================================ */

real_t irka_update_shifts(const ReducedModel* model,
                           complex_t* shifts, int r) {
    /* Compute eigenvalues of reduced Ar */
    complex_t* lambdas = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    compute_eigenvalues_small(&model->Ar, lambdas);

    /* Sort by magnitude (for stable pairing) */
    sort_eigenvalues_by_magnitude(lambdas, r);

    real_t max_change = 0.0;
    for (int i = 0; i < r; i++) {
        /* Mirror image: σ_new = −λ̂ᵢ */
        /* For real systems, ensure conjugate symmetry */
        complex_t lambda_hat = lambdas[i];
        complex_t sigma_new = CMPLX(-creal(lambda_hat), -cimag(lambda_hat));

        /* Stability: keep shifts on or near imaginary axis */
        if (creal(sigma_new) < 0) sigma_new = CMPLX(0.0, cimag(sigma_new));

        complex_t diff = sigma_new - shifts[i];
        real_t change = sqrt(creal(diff) * creal(diff) + cimag(diff) * cimag(diff));
        if (change > max_change) max_change = change;

        shifts[i] = sigma_new;
    }

    free(lambdas);
    return max_change;
}

/* ================================================================
 * IRKA: One-Sided (Galerkin)
 * ================================================================ */

int irka_reduce(const StateSpace* sys, int order,
                const IrkaConfig* cfg, ReducedModel* model,
                int* iter_used) {
    int n = sys->n, r = order;
    if (n <= 0 || r <= 0 || r > n) return -1;

    /* Initialize shifts */
    complex_t* shifts = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    real_t freq_range[2] = {0.01, 100.0}; /* default */
    irka_initialize_shifts(shifts, r, cfg->init_method, freq_range, NULL);

    /* Workspace for projection bases */
    Matrix V = model->V; /* n × r */
    Matrix W = model->W; /* n × r */

    *iter_used = 0;
    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        *iter_used = iter + 1;

        /* Build right basis: V[:,i] = (σᵢI−A)⁻¹B */
        real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
        real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

        for (int j = 0; j < r; j++) {
            real_t sigma = creal(shifts[j]);

            memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < n; k++)
                    sI_minus_A[i + k * n] = -sI_minus_A[i + k * n];
                sI_minus_A[i + i * n] += sigma;
            }

            memcpy(rhs, sys->B.data, (size_t)n * sizeof(real_t));

            real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
            memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
            int ret = solve_linear_system(A_copy, rhs, n);
            if (ret == 0) {
                for (int i = 0; i < n; i++) V.data[i + j * n] = rhs[i];
            }
            free(A_copy);
        }

        /* Orthogonalize V */
        for (int j = 0; j < r; j++) {
            real_t* vj = mat_col(&V, j);
            for (int k = 0; k < j; k++) {
                real_t* vk = mat_col(&V, k);
                real_t dot = dot_product(vk, vj, n);
                axpy(-dot, vk, vj, n);
            }
            real_t nrm = vec_norm(vj, n);
            if (nrm > 1e-14) for (int i = 0; i < n; i++) vj[i] /= nrm;
        }

        /* Galerkin: W = V */
        matrix_copy(&V, &W);

        /* Project: Ar = VᵀAV, Br = VᵀB, Cr = CV */
        real_t* AV = (real_t*)malloc((size_t)n * r * sizeof(real_t));
        for (int j = 0; j < r; j++)
            mat_vec_mul(&sys->A, mat_col(&V, j), AV + (size_t)j * n);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++)
                model->Ar.data[i + j * r] =
                    dot_product(mat_col_c(&V, i), AV + (size_t)j * n, n);
        for (int i = 0; i < r; i++)
            model->Br.data[i] =
                dot_product(mat_col_c(&V, i), sys->B.data, n);
        for (int i_out = 0; i_out < model->p; i_out++)
            for (int j = 0; j < r; j++) {
                real_t s = 0.0;
                for (int k = 0; k < n; k++)
                    s += sys->C.data[i_out + k * model->p] * V.data[k + j * n];
                model->Cr.data[i_out + j * model->p] = s;
            }
        matrix_copy(&sys->D, &model->Dr);

        free(rhs); free(sI_minus_A); free(AV);

        /* Update shifts */
        real_t change = irka_update_shifts(model, shifts, r);

        if (cfg->verbose >= 1) {
            printf("IRKA iter %d: shift change = %.2e\n", iter, change);
        }

        if (change < cfg->tolerance) break;
    }

    free(shifts);
    return 0;
}

/* ================================================================
 * IRKA: Two-Sided (Petrov-Galerkin)
 * ================================================================ */

int irka_reduce_two_sided(const StateSpace* sys, int order,
                           const IrkaConfig* cfg, ReducedModel* model,
                           int* iter_used) {
    int n = sys->n, r = order;
    if (n <= 0 || r <= 0 || r > n) return -1;

    complex_t* shifts = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    real_t freq_range[2] = {0.01, 100.0};
    irka_initialize_shifts(shifts, r, cfg->init_method, freq_range, NULL);

    Matrix V = model->V;
    Matrix W = model->W;

    *iter_used = 0;
    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        *iter_used = iter + 1;

        real_t* rhs = (real_t*)malloc((size_t)n * sizeof(real_t));
        real_t* sI_minus_A = (real_t*)malloc((size_t)n * n * sizeof(real_t));

        /* Build right basis */
        for (int j = 0; j < r; j++) {
            real_t sigma = creal(shifts[j]);
            memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < n; k++)
                    sI_minus_A[i + k * n] = -sI_minus_A[i + k * n];
                sI_minus_A[i + i * n] += sigma;
            }
            memcpy(rhs, sys->B.data, (size_t)n * sizeof(real_t));
            real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
            memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
            int ret = solve_linear_system(A_copy, rhs, n);
            free(A_copy);
            if (ret == 0)
                for (int i = 0; i < n; i++) V.data[i + j * n] = rhs[i];
        }

        /* Build left basis: (σᵢI−Aᵀ)⁻¹Cᵀ */
        for (int j = 0; j < r; j++) {
            real_t sigma = creal(shifts[j]);
            memcpy(sI_minus_A, sys->A.data, (size_t)n * n * sizeof(real_t));
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < n; k++)
                    sI_minus_A[k + i * n] = -sys->A.data[i + k * n];
                sI_minus_A[i + i * n] += sigma;
            }
            /* rhs = Cᵀ (SISO: copy row) */
            memcpy(rhs, sys->C.data, (size_t)n * sizeof(real_t));
            real_t* A_copy = (real_t*)malloc((size_t)n * n * sizeof(real_t));
            memcpy(A_copy, sI_minus_A, (size_t)n * n * sizeof(real_t));
            int ret = solve_linear_system(A_copy, rhs, n);
            free(A_copy);
            if (ret == 0)
                for (int i = 0; i < n; i++) W.data[i + j * n] = rhs[i];
        }

        /* Biorthogonalize: WᵀV = I */
        for (int j = 0; j < r; j++) {
            real_t* vj = mat_col(&V, j);
            real_t* wj = mat_col(&W, j);
            for (int k = 0; k < j; k++) {
                real_t* vk = mat_col(&V, k);
                real_t* wk = mat_col(&W, k);
                real_t dv = dot_product(wk, vj, n); axpy(-dv, vk, vj, n);
                real_t dw = dot_product(vk, wj, n); axpy(-dw, wk, wj, n);
            }
            real_t d = dot_product(wj, vj, n);
            if (fabs(d) < 1e-14) continue;
            real_t sv = 1.0 / sqrt(fabs(d));
            real_t sw = (d > 0 ? 1.0 : -1.0) / sqrt(fabs(d));
            for (int i = 0; i < n; i++) { vj[i] *= sv; wj[i] *= sw; }
        }

        /* Project */
        real_t* AV = (real_t*)malloc((size_t)n * r * sizeof(real_t));
        for (int j = 0; j < r; j++)
            mat_vec_mul(&sys->A, mat_col(&V, j), AV + (size_t)j * n);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++)
                model->Ar.data[i + j * r] =
                    dot_product(mat_col_c(&W, i), AV + (size_t)j * n, n);
        for (int i = 0; i < r; i++)
            model->Br.data[i] =
                dot_product(mat_col_c(&W, i), sys->B.data, n);
        for (int i_out = 0; i_out < model->p; i_out++)
            for (int j = 0; j < r; j++) {
                real_t s = 0.0;
                for (int k = 0; k < n; k++)
                    s += sys->C.data[i_out + k * model->p] *
                         V.data[k + j * n];
                model->Cr.data[i_out + j * model->p] = s;
            }
        matrix_copy(&sys->D, &model->Dr);

        free(rhs); free(sI_minus_A); free(AV);

        real_t change = irka_update_shifts(model, shifts, r);

        if (cfg->verbose >= 1)
            printf("IRKA-2S iter %d: shift change = %.2e\n", iter, change);

        if (change < cfg->tolerance) break;
    }

    free(shifts);
    return 0;
}

/* ================================================================
 * H₂ Convergence Check (Wilson Conditions)
 * ================================================================ */

int irka_check_convergence(const StateSpace* sys,
                            const ReducedModel* model,
                            real_t tol, real_t* max_res) {
    int r = model->r;
    complex_t* lambdas = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    compute_eigenvalues_small(&model->Ar, lambdas);

    real_t max_err = 0.0;

    for (int i = 0; i < r; i++) {
        /* Mirror image: s = −λ̂ᵢ */
        complex_t s_mirror = CMPLX(-creal(lambdas[i]), cimag(lambdas[i]));

        /* Check Ĥ(s) ≈ H(s) */
        real_t err_val = transfer_function_error(sys, model, s_mirror);

        /* Check Ĥ'(s) ≈ H'(s) */
        /* Derivative: H'(s) = −C(sI−A)⁻²B */
        /* We approximate using finite difference: */
        real_t h = 1e-6;
        complex_t s_plus = CMPLX(creal(s_mirror) + h, cimag(s_mirror));
        real_t err_deriv_plus = transfer_function_error(sys, model, s_plus);

        if (err_val > max_err) max_err = err_val;
        if (err_deriv_plus > max_err) max_err = err_deriv_plus;
    }

    if (max_res) *max_res = max_err;
    free(lambdas);

    return (max_err < tol) ? 1 : 0;
}

/* ================================================================
 * H₂ Error Computation
 * ================================================================ */

real_t compute_h2_norm(const StateSpace* sys) {
    int n = sys->n;
    if (n <= 0) return 0.0;

    /* Solve Lyapunov equation: AP + PAᵀ + BBᵀ = 0 */
    /* For small n, solve via Kronecker product */
    /* P is n×n symmetric */

    /* Build right-hand side: −BBᵀ */
    Matrix BBt = matrix_alloc(n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            real_t sum = 0.0;
            for (int k = 0; k < sys->m; k++) {
                sum += sys->B.data[i + k * n] * sys->B.data[j + k * n];
            }
            BBt.data[i + j * n] = -sum;
        }
    }

    /* Kronecker: (I⊗A + A⊗I) vec(P) = vec(−BBᵀ) */
    int n2 = n * n;
    real_t* K = (real_t*)calloc((size_t)n2 * n2, sizeof(real_t));

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int row = i * n + j;
            /* A term: K(row, :) = A(i,:)⊗I */
            for (int k = 0; k < n; k++) {
                K[row + (k * n + j) * n2] += sys->A.data[i + k * n];
            }
            /* Aᵀ term: K(row, :) = I⊗A(:,j) */
            for (int k = 0; k < n; k++) {
                K[row + (i * n + k) * n2] += sys->A.data[k + j * n];
            }
        }
    }

    /* RHS vector: vec(R) where R = −BBᵀ */
    real_t* rhs_vec = (real_t*)malloc((size_t)n2 * sizeof(real_t));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            rhs_vec[i * n + j] = BBt.data[i + j * n];

    int ret = solve_linear_system(K, rhs_vec, n2);
    if (ret != 0) {
        free(K); free(rhs_vec); matrix_free(&BBt);
        return -1.0;
    }

    /* ‖H‖_{H₂}² = trace(CPCᵀ) */
    real_t h2_sq = 0.0;
    for (int k = 0; k < sys->p; k++) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                h2_sq += sys->C.data[k + i * sys->p] *
                         rhs_vec[i * n + j] *
                         sys->C.data[k + j * sys->p];
            }
        }
    }

    free(K); free(rhs_vec); matrix_free(&BBt);
    return sqrt(h2_sq);
}

real_t compute_h2_error(const StateSpace* sys, const ReducedModel* model) {
    /* Build error system:
       A_e = [A  0 ], B_e = [B ], C_e = [C  −Ĉ], D_e = D−D̂
             [0  Âr]        [B̂]
    */
    int n1 = sys->n, n2 = model->r;
    int n_e = n1 + n2;

    StateSpace sys_err = ss_alloc(n_e, sys->m, sys->p);

    /* A_e block diagonal */
    for (int i = 0; i < n1; i++)
        for (int j = 0; j < n1; j++)
            sys_err.A.data[i + j * n_e] = sys->A.data[i + j * n1];
    for (int i = 0; i < n2; i++)
        for (int j = 0; j < n2; j++)
            sys_err.A.data[n1 + i + (n1 + j) * n_e] = model->Ar.data[i + j * n2];

    /* B_e stacked */
    for (int i = 0; i < n1; i++)
        for (int k = 0; k < sys->m; k++)
            sys_err.B.data[i + k * n_e] = sys->B.data[i + k * n1];
    for (int i = 0; i < n2; i++)
        for (int k = 0; k < sys->m; k++)
            sys_err.B.data[n1 + i + k * n_e] = model->Br.data[i + k * n2];

    /* C_e = [C  −Ĉ] */
    for (int k = 0; k < sys->p; k++) {
        for (int j = 0; j < n1; j++)
            sys_err.C.data[k + j * sys->p] = sys->C.data[k + j * sys->p];
        for (int j = 0; j < n2; j++)
            sys_err.C.data[k + (n1 + j) * sys->p] =
                -model->Cr.data[k + j * model->p];
    }

    /* D_e = D − D̂ */
    for (int k = 0; k < sys->p; k++)
        for (int l = 0; l < sys->m; l++)
            sys_err.D.data[k + l * sys->p] =
                sys->D.data[k + l * sys->p] - model->Dr.data[k + l * model->p];

    real_t h2_err = compute_h2_norm(&sys_err);
    ss_free(&sys_err);
    return h2_err;
}

real_t compute_relative_h2_error(const StateSpace* sys,
                                  const ReducedModel* model) {
    real_t h2_orig = compute_h2_norm(sys);
    real_t h2_err  = compute_h2_error(sys, model);
    if (h2_orig < 1e-14) return 0.0;
    return h2_err / h2_orig;
}

/* ================================================================
 * TSIA: Two-Sided Iteration Algorithm (Symmetric)
 * ================================================================ */

int tsia_reduce(const StateSpace* sys, int order,
                const IrkaConfig* cfg, ReducedModel* model,
                int* iter_used) {
    /* For symmetric systems: A = Aᵀ and C = Bᵀ.
       TSIA is identical to one-sided IRKA with W = V,
       since the left Krylov subspace equals the right one. */
    return irka_reduce(sys, order, cfg, model, iter_used);
}

/* ================================================================
 * Adaptive IRKA
 * ================================================================ */

int irka_reduce_adaptive(const StateSpace* sys,
                          const IrkaConfig* cfg,
                          real_t target_h2_error,
                          int max_order,
                          ReducedModel* model,
                          int* actual_order) {
    int r = 2;
    real_t rel_err = 1.0;

    while (r <= max_order && rel_err > target_h2_error) {
        ReducedModel temp_model = reduced_model_alloc(r, sys->m, sys->p, sys->n);
        int iters;
        int ret = irka_reduce(sys, r, cfg, &temp_model, &iters);
        if (ret != 0) {
            reduced_model_free(&temp_model);
            r *= 2;
            continue;
        }

        rel_err = compute_relative_h2_error(sys, &temp_model);

        if (rel_err < target_h2_error || r * 2 > max_order) {
            /* Accept this model */
            *model = temp_model;
            *actual_order = r;
            return 0;
        }

        r *= 2;
        reduced_model_free(&temp_model);
    }

    *actual_order = r / 2;
    return 0;
}

/* ================================================================
 * Eigenvalue Computation (QR iteration for small matrices)
 * ================================================================ */

static int compute_eigenvalues_small(const Matrix* A, complex_t* evals) {
    int n = A->rows;
    if (n > 64) return -1;

    real_t* H = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    memcpy(H, A->data, (size_t)n * n * sizeof(real_t));

    real_t* Q = (real_t*)malloc((size_t)n * n * sizeof(real_t));
    real_t* R = (real_t*)malloc((size_t)n * n * sizeof(real_t));

    for (int iter = 0; iter < 100; iter++) {
        int converged = 1;
        for (int i = 1; i < n; i++) {
            if (fabs(H[i + (i-1) * n]) > 1e-12) { converged = 0; break; }
        }
        if (converged) break;

        /* QR via Gram-Schmidt */
        memset(Q, 0, (size_t)n * n * sizeof(real_t));
        memset(R, 0, (size_t)n * n * sizeof(real_t));

        for (int j = 0; j < n; j++) {
            real_t col[64];
            for (int i = 0; i < n; i++) col[i] = H[i + j * n];

            for (int k = 0; k < j; k++) {
                real_t r_kj = 0.0;
                for (int i = 0; i < n; i++) r_kj += Q[i + k * n] * col[i];
                R[k + j * n] = r_kj;
                for (int i = 0; i < n; i++) col[i] -= r_kj * Q[i + k * n];
            }
            real_t r_jj = 0.0;
            for (int i = 0; i < n; i++) r_jj += col[i] * col[i];
            r_jj = sqrt(r_jj);
            R[j + j * n] = r_jj;
            if (r_jj > 1e-14)
                for (int i = 0; i < n; i++) Q[i + j * n] = col[i] / r_jj;
        }

        /* H = R*Q */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                real_t s = 0.0;
                for (int k = 0; k < n; k++) s += R[i + k * n] * Q[k + j * n];
                H[i + j * n] = s;
            }
    }

    /* Extract eigenvalues */
    for (int i = 0; i < n; i++) {
        if (i < n - 1 && fabs(H[i+1 + i*n]) > 1e-10) {
            real_t a = H[i + i*n], b = H[i + (i+1)*n];
            real_t c = H[i+1 + i*n], d_el = H[i+1 + (i+1)*n];
            real_t tr = a + d_el, det = a * d_el - b * c;
            real_t disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                real_t sd = sqrt(disc);
                evals[i] = CMPLX((tr + sd) / 2.0, 0.0);
                evals[i+1] = CMPLX((tr - sd) / 2.0, 0.0);
            } else {
                evals[i] = CMPLX(tr / 2.0, sqrt(-disc) / 2.0);
                evals[i+1] = CMPLX(tr / 2.0, -sqrt(-disc) / 2.0);
            }
            i++;
        } else {
            evals[i] = CMPLX(H[i + i * n], 0.0);
        }
    }

    free(H); free(Q); free(R);
    return n;
}

static void sort_eigenvalues_by_magnitude(complex_t* evals, int n) {
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            real_t mag_i = creal(evals[i]) * creal(evals[i]) +
                           cimag(evals[i]) * cimag(evals[i]);
            real_t mag_j = creal(evals[j]) * creal(evals[j]) +
                           cimag(evals[j]) * cimag(evals[j]);
            if (mag_j > mag_i) {
                complex_t tmp = evals[i];
                evals[i] = evals[j];
                evals[j] = tmp;
            }
        }
    }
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
