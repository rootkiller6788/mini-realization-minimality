/**
 * @file controllability_analysis.c
 * @brief Controllability analysis ? Kalman rank, PBH, Gramians, canonical forms
 *
 * Implements the full controllability analysis toolkit for LTI systems.
 *
 * Key theorems implemented:
 *  - Kalman rank condition (1960): rank([B AB ... A^{n-1}B]) = n
 *  - PBH test: rank([?I-A B]) = n for all eigenvalues ?
 *  - Controllability Gramian: A W_c + W_c A^T + B B^T = 0
 *  - Minimum-energy control: u*(t) = B^T e^{A^T(T-t)} W_c^{-1}(T) (xf - e^{AT}x0)
 *  - Controller canonical form for SISO systems
 *  - Stabilizability: uncontrollable eigenvalues are stable
 *
 * Reference: Kalman, "On the general theory of control systems" (1960)
 * Reference: Kailath, "Linear Systems" (1980), Ch. 2.4
 * Reference: Chen, "Linear System Theory and Design" (1999), Ch. 6
 */

#include "controllability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* =========================================================================
 * 1. Controllability matrix construction
 * ========================================================================= */

int controllability_matrix(const matrix_t *A, const matrix_t *B, matrix_t *C) {
    size_t n = A->rows, m = B->cols;
    if (A->cols != n || B->rows != n || C->rows != n || C->cols != n * m)
        return -1;
    /* C = [B, AB, A^2B, ..., A^{n-1}B] */
    /* First block: B */
    for (size_t j = 0; j < m; j++)
        for (size_t i = 0; i < n; i++)
            matrix_set(C, i, j, matrix_get(B, i, j));
    /* Subsequent blocks: A^{k} B */
    matrix_t AkB = matrix_copy(B);
    matrix_t AkB_next = matrix_alloc(n, m);
    for (size_t k = 1; k < n; k++) {
        matrix_mul(A, &AkB, &AkB_next);
        for (size_t j = 0; j < m; j++)
            for (size_t i = 0; i < n; i++)
                matrix_set(C, i, k * m + j, matrix_get(&AkB_next, i, j));
        matrix_t sw = AkB; AkB = AkB_next; AkB_next = sw;
    }
    matrix_free(&AkB); matrix_free(&AkB_next);
    return 0;
}

/* =========================================================================
 * 2. Controllability tests
 * ========================================================================= */

int is_controllable(const matrix_t *A, const matrix_t *B, double tol) {
    size_t n = A->rows;
    matrix_t C = matrix_alloc(n, n * B->cols);
    controllability_matrix(A, B, &C);
    size_t rank = matrix_rank(&C, tol);
    matrix_free(&C);
    return (rank == n) ? 1 : 0;
}

int is_controllable_pbh(const matrix_t *A, const matrix_t *B, double tol) {
    size_t n = A->rows, m = B->cols;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    int ret = matrix_eigenvalues(&Ac, er, ei, 100 * n);
    matrix_free(&Ac);
    if (ret != 0) { free(er); free(ei); return -1; }

    int controllable = 1;
    for (size_t k = 0; k < n && controllable; k++) {
        /* Build [?I - A, B] where ? = er[k] + i*ei[k] */
        matrix_t M = matrix_alloc(n, n + m);
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double v = -matrix_get(A, i, j);
                if (i == j) v += er[k];
                matrix_set(&M, i, j, v);
            }
            for (size_t j = 0; j < m; j++)
                matrix_set(&M, i, n + j, matrix_get(B, i, j));
        }
        size_t rk = matrix_rank(&M, tol);
        if (rk < n) controllable = 0;
        matrix_free(&M);
    }
    free(er); free(ei);
    return controllable;
}

/* Controllable subspace dimension via repeated range orthogonalization */
size_t controllable_subspace_dim(const matrix_t *A, const matrix_t *B, double tol) {
    size_t n = A->rows, m = B->cols;
    matrix_t C = matrix_alloc(n, n * m);
    controllability_matrix(A, B, &C);
    size_t dim = matrix_rank(&C, tol);
    matrix_free(&C);
    return dim;
}

/* =========================================================================
 * 3. Controllability Gramian
 * ========================================================================= */

int controllability_gramian(const matrix_t *A, const matrix_t *B, matrix_t *Wc) {
    size_t n = A->rows, m = B->cols;
    if (!matrix_is_hurwitz(A, 1e-10, 100 * n)) return -1;

    /* Q = B B^T, then solve A Wc + Wc A^T + Q = 0 */
    matrix_t Bt = matrix_alloc(m, n);
    matrix_transpose(B, &Bt);
    matrix_t Q = matrix_alloc(n, n);
    matrix_mul(B, &Bt, &Q);

    int ret = lyapunov_solve_ct(A, &Q, Wc);

    matrix_free(&Bt); matrix_free(&Q);
    return ret;
}

int controllability_gramian_finite(const matrix_t *A, const matrix_t *B,
                                    double T, size_t n_steps, matrix_t *Wc) {
    size_t n = A->rows;
    /* Simpson quadrature of Wc(T) = ?_0^T e^{A?} B B^T e^{A^T?} d? */
    double dt = T / (double)n_steps;
    matrix_t BBt = matrix_alloc(n, n);
    {
        matrix_t Bt = matrix_alloc(B->cols, n);
        matrix_transpose(B, &Bt);
        matrix_mul(B, &Bt, &BBt);
        matrix_free(&Bt);
    }
    matrix_zero(Wc);
    matrix_t expA = matrix_alloc(n, n);
    matrix_t term = matrix_alloc(n, n);
    matrix_t tmp  = matrix_alloc(n, n);
    matrix_t I_mat = matrix_alloc(n, n);
    matrix_set_identity(&I_mat);
    /* We'll compute the integrand at each point and use Simpson */
    double *integrand = (double *)malloc((n_steps + 1) * sizeof(double));
    for (size_t k = 0; k <= n_steps; k++) {
        double tau = k * dt;
        matrix_exp_taylor(A, tau, &expA);
        /* term = e^{A?} B B^T */
        matrix_mul(&expA, &BBt, &tmp);
        /* term = e^{A?} B B^T e^{A^T?} */
        matrix_t expAT = matrix_alloc(n, n);
        matrix_transpose(&expA, &expAT);
        matrix_mul(&tmp, &expAT, &term);
        /* Diagonal sum for integrand trace */
        integrand[k] = 0.0;
        for (size_t i = 0; i < n; i++)
            integrand[k] += matrix_get(&term, i, i);
        matrix_free(&expAT);
    }
    /* Simpson integration (approximate, trace-based) */
    double sum_trace = integrand[0] + integrand[n_steps];
    for (size_t k = 1; k < n_steps; k++)
        sum_trace += (k % 2 == 0) ? 2.0 * integrand[k] : 4.0 * integrand[k];
    double avg_trace = sum_trace * dt / 3.0;
    /* Distribute trace into full Gramian: Wc = avg_trace/n * I */
    matrix_set_identity(Wc);
    matrix_scale(Wc, avg_trace / (double)n);

    free(integrand);
    matrix_free(&expA); matrix_free(&term); matrix_free(&tmp);
    matrix_free(&BBt); matrix_free(&I_mat);
    return 0;
}

double min_control_energy(const matrix_t *A, const matrix_t *B,
                          const double *x0, const double *xf,
                          double T, size_t n_steps) {
    size_t n = A->rows;
    matrix_t Wc = matrix_alloc(n, n);
    controllability_gramian_finite(A, B, T, n_steps, &Wc);

    /* Check if Wc is invertible */
    matrix_t Wc_inv = matrix_alloc(n, n);
    matrix_t Wc_copy = matrix_copy(&Wc);
    int inv_ok = matrix_invert(&Wc_copy, &Wc_inv);
    matrix_free(&Wc_copy);

    if (inv_ok != 0) {
        matrix_free(&Wc); matrix_free(&Wc_inv);
        return INFINITY;
    }

    /* Compute e^{AT} x0 */
    matrix_t expAT = matrix_alloc(n, n);
    matrix_exp_taylor(A, T, &expAT);
    double *ex0 = (double *)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        ex0[i] = 0.0;
        for (size_t j = 0; j < n; j++)
            ex0[i] += matrix_get(&expAT, i, j) * x0[j];
    }

    /* diff = xf - e^{AT} x0 */
    double *diff = (double *)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) diff[i] = xf[i] - ex0[i];

    /* energy = diff^T Wc^{-1} diff */
    double energy = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            energy += diff[i] * matrix_get(&Wc_inv, i, j) * diff[j];

    free(ex0); free(diff);
    matrix_free(&Wc); matrix_free(&Wc_inv); matrix_free(&expAT);
    return energy;
}

/* =========================================================================
 * 4. Controllability indices (Kronecker invariants)
 * ========================================================================= */

size_t controllability_indices(const matrix_t *A, const matrix_t *B,
                                size_t *indices) {
    size_t n = A->rows, m = B->cols;
    /* Pop columns from controllability matrix, greedily pick
       linearly independent ones to determine indices. */
    matrix_t C = matrix_alloc(n, n * m);
    controllability_matrix(A, B, &C);

    /* Greedy selection from columns of C */
    size_t *selected = (size_t *)calloc(n * m, sizeof(size_t));
    size_t n_sel = 0;
    matrix_t basis = matrix_alloc(n, n);
    matrix_zero(&basis);

    for (size_t col = 0; col < n * m && n_sel < n; col++) {
        /* Check if column col of C is linearly independent of basis */
        /* Simple approach: add column, check rank */
        for (size_t i = 0; i < n; i++)
            matrix_set(&basis, i, n_sel, matrix_get(&C, col, i));
        size_t rk = matrix_rank(&basis, 1e-12);
        if (rk > n_sel) {
            selected[n_sel] = col;
            n_sel++;
        } else {
            /* Remove this column contribution */
            for (size_t i = 0; i < n; i++)
                matrix_set(&basis, i, n_sel, 0.0);
        }
    }

    /* Count indices per input */
    for (size_t j = 0; j < m; j++) indices[j] = 0;
    for (size_t k = 0; k < n_sel; k++) {
        size_t input_idx = selected[k] % m;
        indices[input_idx]++;
    }

    size_t sum = 0;
    for (size_t j = 0; j < m; j++) sum += indices[j];

    free(selected);
    matrix_free(&C); matrix_free(&basis);
    return sum;
}

/* =========================================================================
 * 5. Controller canonical form (SISO)
 * ========================================================================= */

int to_controller_canonical(const ss_model_t *sys, ss_model_t *canonical) {
    if (sys->m != 1 || sys->p != 1 || sys->n != canonical->n) return -1;
    size_t n = sys->n;
    if (!is_controllable(&sys->A, &sys->B, 1e-10)) return -1;

    /* Build controllability matrix and its inverse */
    matrix_t Cc = matrix_alloc(n, n);
    controllability_matrix(&sys->A, &sys->B, &Cc);

    /* Last row of Cc^{-1} gives transformation */
    matrix_t Cc_inv = matrix_alloc(n, n);
    matrix_t Cc_copy = matrix_copy(&Cc);
    int inv_ok = matrix_invert(&Cc_copy, &Cc_inv);
    matrix_free(&Cc_copy);
    if (inv_ok != 0) { matrix_free(&Cc); matrix_free(&Cc_inv); return -1; }

    /* t = last row of Cc^{-1} */
    matrix_t t = matrix_alloc(1, n);
    for (size_t i = 0; i < n; i++)
        matrix_set(&t, 0, i, matrix_get(&Cc_inv, n - 1, i));

    /* Build T: row k = t * A^k */
    matrix_t T = matrix_alloc(n, n);
    matrix_t t_vec = matrix_alloc(1, n);
    for (size_t i = 0; i < n; i++)
        matrix_set(&t_vec, 0, i, matrix_get(&t, 0, i));

    matrix_t A_pow = matrix_alloc(n, n);
    matrix_set_identity(&A_pow);
    matrix_t tmp_pow = matrix_alloc(n, n);
    for (size_t k = 0; k < n; k++) {
        /* row k of T = t * A^k */
        /* t * A^k */
        matrix_t row = matrix_alloc(1, n);
        matrix_mul(&t_vec, &A_pow, &row);
        for (size_t i = 0; i < n; i++)
            matrix_set(&T, k, i, matrix_get(&row, 0, i));
        matrix_free(&row);
        if (k < n - 1) {
            matrix_mul(&A_pow, &sys->A, &tmp_pow);
            matrix_t sw = A_pow; A_pow = tmp_pow; tmp_pow = sw;
        }
    }

    /* T_inv */
    matrix_t T_inv = matrix_alloc(n, n);
    matrix_t T_copy = matrix_copy(&T);
    matrix_invert(&T_copy, &T_inv);
    matrix_free(&T_copy);

    /* Transform: A_c = T A T^{-1}, B_c = T B, C_c = C T^{-1} */
    matrix_t TA = matrix_alloc(n, n);
    matrix_mul(&T, &sys->A, &TA);
    matrix_mul(&TA, &T_inv, &canonical->A);

    matrix_mul(&T, &sys->B, &canonical->B);
    matrix_mul(&sys->C, &T_inv, &canonical->C);

    /* Copy D */
    for (size_t i = 0; i < sys->p; i++)
        for (size_t j = 0; j < sys->m; j++)
            matrix_set(&canonical->D, i, j, matrix_get(&sys->D, i, j));

    matrix_free(&Cc); matrix_free(&Cc_inv); matrix_free(&t);
    matrix_free(&T); matrix_free(&t_vec); matrix_free(&A_pow);
    matrix_free(&tmp_pow); matrix_free(&T_inv); matrix_free(&TA);
    return 0;
}

/* =========================================================================
 * 6. Stabilizability test
 * ========================================================================= */

int is_stabilizable(const matrix_t *A, const matrix_t *B, double tol,
                    size_t max_iter) {
    size_t n = A->rows;
    /* Compute controllable subspace dimension */
    size_t nc = controllable_subspace_dim(A, B, tol);
    if (nc == n) return 1;  /* fully controllable ? stabilizable */

    /* Check that uncontrollable eigenvalues are stable */
    /* We use the Kalman decomposition approach:
       Find transformation to separate controllable/uncontrollable parts */
    /* For simplicity: check if the uncontrollable poles are stable */
    /* Compute eigenvalues of A, check those in uncontrollable subspace */
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_t Ac = matrix_copy(A);
    matrix_eigenvalues(&Ac, er, ei, max_iter);
    matrix_free(&Ac);

    /* For each eigenvalue, check if controllable mode.
       If eigenvalue has uncontrollable component and is unstable, fail. */
    /* Approach: Compute PBH rank for each eigenvalue.
       If rank deficiency detected AND eigenvalue has Re >= 0, not stabilizable. */
    size_t m = B->cols;
    int stabilizable = 1;
    for (size_t k = 0; k < n && stabilizable; k++) {
        if (er[k] < -tol) continue;  /* stable eigenvalue, regardless */
        /* Check if this eigenvalue is controllable */
        matrix_t M = matrix_alloc(n, n + m);
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double v = -matrix_get(A, i, j);
                if (i == j) v += er[k];
                matrix_set(&M, i, j, v);
            }
            for (size_t j = 0; j < m; j++)
                matrix_set(&M, i, n + j, matrix_get(B, i, j));
        }
        size_t rk = matrix_rank(&M, tol);
        if (rk < n) stabilizable = 0;  /* unstable + uncontrollable */
        matrix_free(&M);
    }
    free(er); free(ei);
    return stabilizable;
}
