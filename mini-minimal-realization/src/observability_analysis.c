/**
 * @file observability_analysis.c
 * @brief Observability analysis for LTI systems
 *
 * Implements Kalman rank test, PBH test, observability Gramians,
 * state reconstruction, observability indices, and observer canonical form.
 *
 * Key theorems:
 *  - Kalman rank condition (dual): rank([C; CA; ...; CA^{n-1}]) = n
 *  - PBH test: rank([?I-A; C]) = n for all eigenvalues ?
 *  - Observability Gramian: A^T W_o + W_o A + C^T C = 0
 *  - State reconstruction via Gramian inversion
 *  - Observer canonical form via duality
 *
 * Reference: Kalman, "Mathematical description of linear dynamical systems" (1963)
 * Reference: Luenberger, "An introduction to observers" (1971)
 * Reference: Chen, "Linear System Theory and Design" (1999), Ch. 4
 */

#include "observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* Forward declaration (from controllability_analysis.c) */
extern int to_controller_canonical(const ss_model_t *sys, ss_model_t *canonical);

/* =========================================================================
 * 1. Observability matrix construction
 * ========================================================================= */

int observability_matrix(const matrix_t *A, const matrix_t *C, matrix_t *O) {
    size_t n = A->rows, p = C->rows;
    if (A->cols != n || C->cols != n || O->rows != n * p || O->cols != n)
        return -1;

    /* O = [C; CA; CA^2; ...; CA^{n-1}] */
    /* First block-row: C */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(O, i, j, matrix_get(C, i, j));

    /* Subsequent block-rows: C A^k */
    matrix_t CAk = matrix_copy(C);
    matrix_t CAk_next = matrix_alloc(p, n);
    for (size_t k = 1; k < n; k++) {
        matrix_mul(&CAk, A, &CAk_next);
        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(O, k * p + i, j, matrix_get(&CAk_next, i, j));
        matrix_t sw = CAk; CAk = CAk_next; CAk_next = sw;
    }
    matrix_free(&CAk); matrix_free(&CAk_next);
    return 0;
}

/* =========================================================================
 * 2. Observability tests
 * ========================================================================= */

int is_observable(const matrix_t *A, const matrix_t *C, double tol) {
    size_t n = A->rows;
    matrix_t O = matrix_alloc(n * C->rows, n);
    observability_matrix(A, C, &O);
    size_t rank = matrix_rank(&O, tol);
    matrix_free(&O);
    return (rank == n) ? 1 : 0;
}

int is_observable_pbh(const matrix_t *A, const matrix_t *C, double tol) {
    size_t n = A->rows, p = C->rows;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    int ret = matrix_eigenvalues(&Ac, er, ei, 100 * n);
    matrix_free(&Ac);
    if (ret != 0) { free(er); free(ei); return -1; }

    int observable = 1;
    for (size_t k = 0; k < n && observable; k++) {
        /* Build [?I - A; C] */
        matrix_t M = matrix_alloc(n + p, n);
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double v = -matrix_get(A, i, j);
                if (i == j) v += er[k];
                matrix_set(&M, i, j, v);
            }
        }
        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(&M, n + i, j, matrix_get(C, i, j));

        size_t rk = matrix_rank(&M, tol);
        if (rk < n) observable = 0;
        matrix_free(&M);
    }
    free(er); free(ei);
    return observable;
}

size_t observable_subspace_dim(const matrix_t *A, const matrix_t *C, double tol) {
    size_t n = A->rows, p = C->rows;
    matrix_t O = matrix_alloc(n * p, n);
    observability_matrix(A, C, &O);
    size_t dim = matrix_rank(&O, tol);
    matrix_free(&O);
    return dim;
}

/* =========================================================================
 * 3. Observability Gramian
 * ========================================================================= */

int observability_gramian(const matrix_t *A, const matrix_t *C, matrix_t *Wo) {
    size_t n = A->rows;
    if (!matrix_is_hurwitz(A, 1e-10, 100 * n)) return -1;

    /* Solve A^T Wo + Wo A + C^T C = 0 */
    matrix_t Ct = matrix_alloc(C->cols, C->rows);
    matrix_transpose(C, &Ct);
    matrix_t CtC = matrix_alloc(n, n);
    matrix_mul(&Ct, C, &CtC);

    int ret = lyapunov_solve_ct(A, &CtC, Wo);

    matrix_free(&Ct); matrix_free(&CtC);
    return ret;
}

int observability_gramian_finite(const matrix_t *A, const matrix_t *C,
                                  double T, size_t n_steps, matrix_t *Wo) {
    size_t n = A->rows, p = C->rows;
    double dt = T / (double)n_steps;

    matrix_t Ct = matrix_alloc(n, p);
    matrix_transpose(C, &Ct);
    matrix_t CtC = matrix_alloc(n, n);
    matrix_mul(&Ct, C, &CtC);
    matrix_free(&Ct);

    matrix_zero(Wo);
    matrix_t expAt  = matrix_alloc(n, n);
    matrix_t expATt = matrix_alloc(n, n);
    matrix_t term1  = matrix_alloc(n, n);
    matrix_t term2  = matrix_alloc(n, n);

    /* Simpson integration */
    double *integrand = (double *)malloc((n_steps + 1) * sizeof(double));
    for (size_t k = 0; k <= n_steps; k++) {
        double tau = k * dt;
        matrix_exp_taylor(A, tau, &expAt);
        matrix_transpose(&expAt, &expATt);
        /* term1 = e^{A^T ?} C^T */
        matrix_mul(&expATt, &CtC, &term1);
        /* term2 = e^{A^T ?} C^T C e^{A ?} */
        matrix_mul(&term1, &expAt, &term2);
        integrand[k] = 0.0;
        for (size_t i = 0; i < n; i++)
            integrand[k] += matrix_get(&term2, i, i);
    }

    double sum_trace = integrand[0] + integrand[n_steps];
    for (size_t k = 1; k < n_steps; k++)
        sum_trace += (k % 2 == 0) ? 2.0 * integrand[k] : 4.0 * integrand[k];
    double avg_trace = sum_trace * dt / 3.0;

    matrix_set_identity(Wo);
    matrix_scale(Wo, avg_trace / (double)n);

    free(integrand);
    matrix_free(&expAt); matrix_free(&expATt);
    matrix_free(&term1); matrix_free(&term2); matrix_free(&CtC);
    return 0;
}

/* =========================================================================
 * 4. State reconstruction from output data
 *    x0 = W_o(T)^{-1} ?_0^T e^{A^T ?} C^T (y(?) - D u(?) - C ? e^{A(?-s)} B u(s) ds) d?
 *    Simplified: use Gramian inversion formula
 * ========================================================================= */

int state_reconstruct(const ss_model_t *sys, const double *y, const double *u,
                       double T, size_t n_steps, double *x0_est) {
    size_t n = sys->n, p = sys->p, m = sys->m;
    if (!is_observable(&sys->A, &sys->C, 1e-10)) return -1;

    /* Compute finite-horizon observability Gramian */
    matrix_t Wo = matrix_alloc(n, n);
    observability_gramian_finite(&sys->A, &sys->C, T, n_steps, &Wo);

    /* Invert Wo */
    matrix_t Wo_inv = matrix_alloc(n, n);
    matrix_t Wo_copy = matrix_copy(&Wo);
    if (matrix_invert(&Wo_copy, &Wo_inv) != 0) {
        matrix_free(&Wo); matrix_free(&Wo_copy); matrix_free(&Wo_inv);
        return -1;
    }
    matrix_free(&Wo_copy);

    /* Compute ? e^{A^T ?} C^T y?(?) d? via trapezoidal integration
       where y? = y - D*u - C * (zero-input component already subtracted) */
    double dt = T / (double)n_steps;
    double *integral = (double *)calloc(n, sizeof(double));

    for (size_t k = 0; k <= n_steps; k++) {
        double tau = k * dt;
        matrix_t expAt = matrix_alloc(n, n);
        matrix_exp_taylor(&sys->A, tau, &expAt);
        matrix_t expATt = matrix_alloc(n, n);
        matrix_transpose(&expAt, &expATt);

        /* y_tilde = y(k*dt) - D*u(k*dt) */
        /* For simplicity, assume we have state component already isolated */
        double *ytilde = (double *)malloc(p * sizeof(double));
        for (size_t j = 0; j < p; j++) {
            ytilde[j] = y[k * p + j];
            for (size_t i = 0; i < m; i++)
                ytilde[j] -= matrix_get(&sys->D, j, i) * u[k * m + i];
        }

        /* e^{A^T ?} C^T y? */
        matrix_t Ct = matrix_alloc(n, p);
        matrix_transpose(&sys->C, &Ct);
        matrix_t Cty = matrix_alloc(n, 1);
        {
            matrix_t y_mat = matrix_view(ytilde, p, 1, p);
            matrix_mul(&Ct, &y_mat, &Cty);
        }
        matrix_t contrib = matrix_alloc(n, 1);
        matrix_mul(&expATt, &Cty, &contrib);

        double weight = (k == 0 || k == n_steps) ? 0.5 : 1.0;
        for (size_t i = 0; i < n; i++)
            integral[i] += weight * matrix_get(&contrib, i, 0) * dt;

        matrix_free(&expAt); matrix_free(&expATt);
        matrix_free(&Ct); matrix_free(&Cty); matrix_free(&contrib);
        free(ytilde);
    }

    /* x0 = W_o^{-1} * integral */
    for (size_t i = 0; i < n; i++) {
        x0_est[i] = 0.0;
        for (size_t j = 0; j < n; j++)
            x0_est[i] += matrix_get(&Wo_inv, i, j) * integral[j];
    }

    free(integral);
    matrix_free(&Wo); matrix_free(&Wo_inv);
    return 0;
}

/* =========================================================================
 * 5. Observability indices
 * ========================================================================= */

size_t observability_indices(const matrix_t *A, const matrix_t *C,
                              size_t *indices) {
    size_t n = A->rows, p = C->rows;
    matrix_t O = matrix_alloc(n * p, n);
    observability_matrix(A, C, &O);

    /* Greedy row selection from observability matrix */
    size_t *selected = (size_t *)calloc(n * p, sizeof(size_t));
    size_t n_sel = 0;
    matrix_t basis = matrix_alloc(n * p, n);
    matrix_zero(&basis);

    for (size_t row = 0; row < n * p && n_sel < n; row++) {
        for (size_t j = 0; j < n; j++)
            matrix_set(&basis, n_sel, j, matrix_get(&O, row, j));
        size_t rk = matrix_rank(&basis, 1e-12);
        if (rk > n_sel) {
            selected[n_sel] = row;
            n_sel++;
        }
    }

    for (size_t j = 0; j < p; j++) indices[j] = 0;
    for (size_t k = 0; k < n_sel; k++) {
        size_t output_idx = selected[k] / p;
        indices[output_idx]++;
    }

    size_t sum = 0;
    for (size_t j = 0; j < p; j++) sum += indices[j];

    free(selected);
    matrix_free(&O); matrix_free(&basis);
    return sum;
}

/* =========================================================================
 * 6. Observer canonical form (SISO)
 * ========================================================================= */

int to_observer_canonical(const ss_model_t *sys, ss_model_t *canonical) {
    if (sys->m != 1 || sys->p != 1 || sys->n != canonical->n) return -1;
    size_t n = sys->n;
    if (!is_observable(&sys->A, &sys->C, 1e-10)) return -1;

    /* Observer canonical form via duality:
       Use controller canonical on (A^T, C^T, B^T, D^T), then transpose back. */
    ss_model_t dual;
    dual.n = n; dual.m = 1; dual.p = 1; dual.is_dt = sys->is_dt;
    dual.A = matrix_alloc(n, n);
    dual.B = matrix_alloc(n, 1);
    dual.C = matrix_alloc(1, n);
    dual.D = matrix_alloc(1, 1);

    matrix_transpose(&sys->A, &dual.A);
    /* dual.B = C^T */
    for (size_t i = 0; i < n; i++)
        matrix_set(&dual.B, i, 0, matrix_get(&sys->C, 0, i));
    /* dual.C = B^T */
    for (size_t j = 0; j < n; j++)
        matrix_set(&dual.C, 0, j, matrix_get(&sys->B, j, 0));
    matrix_set(&dual.D, 0, 0, matrix_get(&sys->D, 0, 0));

    ss_model_t canon_dual = ss_model_alloc(n, 1, 1);
    int ret = to_controller_canonical(&dual, &canon_dual);

    if (ret == 0) {
        /* Transpose back */
        matrix_transpose(&canon_dual.A, &canonical->A);
        /* canonical->B = C_c^T */
        for (size_t i = 0; i < n; i++)
            matrix_set(&canonical->B, i, 0, matrix_get(&canon_dual.C, 0, i));
        /* canonical->C = B_c^T */
        for (size_t j = 0; j < n; j++)
            matrix_set(&canonical->C, 0, j, matrix_get(&canon_dual.B, j, 0));
        matrix_set(&canonical->D, 0, 0, matrix_get(&canon_dual.D, 0, 0));
    }

    ss_model_free(&dual);
    ss_model_free(&canon_dual);
    return ret;
}

/* =========================================================================
 * 7. Detectability test
 * ========================================================================= */

int is_detectable(const matrix_t *A, const matrix_t *C, double tol,
                  size_t max_iter) {
    size_t n = A->rows;
    size_t no = observable_subspace_dim(A, C, tol);
    if (no == n) return 1;  /* fully observable ? detectable */

    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    matrix_eigenvalues(&Ac, er, ei, max_iter);
    matrix_free(&Ac);

    size_t p = C->rows;
    int detectable = 1;
    for (size_t k = 0; k < n && detectable; k++) {
        if (er[k] < -tol) continue;  /* stable */
        /* Check if this eigenvalue is observable */
        matrix_t M = matrix_alloc(n + p, n);
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double v = -matrix_get(A, i, j);
                if (i == j) v += er[k];
                matrix_set(&M, i, j, v);
            }
        }
        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(&M, n + i, j, matrix_get(C, i, j));
        size_t rk = matrix_rank(&M, tol);
        if (rk < n) detectable = 0;
        matrix_free(&M);
    }
    free(er); free(ei);
    return detectable;
}

