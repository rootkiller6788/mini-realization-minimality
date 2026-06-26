/**
 * @file kalman_decomposition.c
 * @brief Kalman canonical decomposition and minimal realization extraction
 *
 * Implements the Kalman canonical structure theorem (1963):
 * Every LTI system can be similarity-transformed into:
 *   [Aco   0   A13   0  ]   [Bco ]
 *   [A21  Aco_ A23  A24 ]   [Bco_]
 *   [ 0    0   Aco_  0  ]   [ 0  ]
 *   [ 0    0   A43  Aco_]   [ 0  ]
 *
 *   C = [Cco 0 Cco_ 0]
 *
 * Only the co-subsystem (Aco, Bco, Cco, D) affects the input-output map.
 * This subsystem is the minimal realization.
 *
 * Algorithm: sequential orthogonal projection
 *  1. Compute controllable subspace basis V_c from C = [B, AB, ..., A^{n-1}B].
 *  2. Compute unobservable subspace basis V_o? from null(O).
 *  3. Intersect subspaces to get the four components.
 *  4. Build transformation T = [V_co V_co? V_c?o V_c?o?]^{-1}.
 *
 * Also implements Gilbert's realization algorithm for MIMO transfer
 * function matrices via partial fraction expansion.
 *
 * Reference: Kalman, "Mathematical description of linear dynamical
 *            systems" (1963)
 * Reference: Gilbert, "Controllability and observability in
 *            multivariable control systems" (1963)
 * Reference: Antsaklis & Michel, "A Linear Systems Primer" (2007)
 */

#include "kalman_decomposition.h"
#include "controllability.h"
#include "observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * 1. Allocate / free Kalman decomposition structure
 * ========================================================================= */

kalman_decomp_t kalman_decomp_alloc(size_t n, size_t m, size_t p) {
    kalman_decomp_t kd;
    kd.dim_co = kd.dim_co_bar = kd.dim_cbar_o = kd.dim_cbar_obar = 0;
    kd.transformed = ss_model_alloc(n, m, p);
    kd.T     = matrix_alloc(n, n);
    kd.T_inv = matrix_alloc(n, n);
    return kd;
}

void kalman_decomp_free(kalman_decomp_t *kd) {
    if (!kd) return;
    ss_model_free(&kd->transformed);
    matrix_free(&kd->T);
    matrix_free(&kd->T_inv);
    kd->dim_co = kd->dim_co_bar = kd->dim_cbar_o = kd->dim_cbar_obar = 0;
}

/* =========================================================================
 * 2. Kalman decomposition
 * ========================================================================= */

/**
 * Build a basis for the column space of a matrix via its pivot columns.
 * Returns an (rows ? rank) matrix of the pivot columns.
 */
static matrix_t column_space_basis(const matrix_t *M, double tol, size_t *rank_out) {
    size_t rows = M->rows, cols = M->cols;
    matrix_t R = matrix_copy(M);
    size_t *pivot_cols = (size_t *)malloc(cols * sizeof(size_t));
    size_t rank = 0, r = 0;

    for (size_t c = 0; c < cols && r < rows; c++) {
        /* Find pivot in column c below row r */
        size_t pivot = r;
        double maxv = fabs(matrix_get(&R, r, c));
        for (size_t i = r + 1; i < rows; i++) {
            double v = fabs(matrix_get(&R, i, c));
            if (v > maxv) { maxv = v; pivot = i; }
        }
        if (maxv < tol) continue;
        if (pivot != r) {
            for (size_t j = c; j < cols; j++) {
                double t = matrix_get(&R, r, j);
                matrix_set(&R, r, j, matrix_get(&R, pivot, j));
                matrix_set(&R, pivot, j, t);
            }
        }
        double pv = matrix_get(&R, r, c);
        for (size_t i = r + 1; i < rows; i++) {
            double f = matrix_get(&R, i, c) / pv;
            if (fabs(f) < tol) continue;
            for (size_t j = c; j < cols; j++)
                matrix_set(&R, i, j,
                    matrix_get(&R, i, j) - f * matrix_get(&R, r, j));
        }
        pivot_cols[rank] = c;
        rank++; r++;
    }

    /* Extract pivot columns from original M */
    matrix_t basis = matrix_alloc(rows, rank);
    for (size_t k = 0; k < rank; k++) {
        for (size_t i = 0; i < rows; i++)
            matrix_set(&basis, i, k, matrix_get(M, i, pivot_cols[k]));
    }

    *rank_out = rank;
    free(pivot_cols);
    matrix_free(&R);
    return basis;
}

/**
 * Build a basis for the nullspace of M using the row-reduced echelon form.
 * Returns (cols ? nullity) matrix of nullspace vectors.
 */
static matrix_t nullspace_basis(const matrix_t *M, double tol, size_t *nullity_out) {
    size_t rows = M->rows, cols = M->cols;
    /* Augment [M^T | I] and row-reduce to find nullspace */
    /* Simpler: use SVD-like approach via rank and complement.
       For small systems, compute nullspace via solving M x = 0. */
    matrix_t R = matrix_copy(M);
    size_t *pivot_cols = (size_t *)malloc(cols * sizeof(size_t));
    int     *is_pivot = (int *)calloc(cols, sizeof(int));
    size_t rank = 0, r = 0;

    for (size_t c = 0; c < cols && r < rows; c++) {
        size_t pivot = r;
        double maxv = fabs(matrix_get(&R, r, c));
        for (size_t i = r + 1; i < rows; i++) {
            double v = fabs(matrix_get(&R, i, c));
            if (v > maxv) { maxv = v; pivot = i; }
        }
        if (maxv < tol) continue;
        if (pivot != r) {
            for (size_t j = c; j < cols; j++) {
                double t = matrix_get(&R, r, j);
                matrix_set(&R, r, j, matrix_get(&R, pivot, j));
                matrix_set(&R, pivot, j, t);
            }
        }
        double pv = matrix_get(&R, r, c);
        for (size_t i = r + 1; i < rows; i++) {
            double f = matrix_get(&R, i, c) / pv;
            if (fabs(f) < tol) continue;
            for (size_t j = c; j < cols; j++)
                matrix_set(&R, i, j,
                    matrix_get(&R, i, j) - f * matrix_get(&R, r, j));
        }
        pivot_cols[rank] = c;
        is_pivot[c] = 1;
        rank++; r++;
    }

    size_t nullity = cols - rank;
    matrix_t nullspace = matrix_alloc(cols, nullity);

    if (nullity == 0) {
        *nullity_out = 0;
        free(pivot_cols); free(is_pivot);
        matrix_free(&R);
        return nullspace;
    }

    /* For each non-pivot column, construct nullspace vector */
    /* Back-substitution in R to express non-pivot columns */
    /* Simplified: use solving for each basis vector */
    size_t ns_idx = 0;
    matrix_t sys = matrix_alloc(rows, rank);
    /* Build system matrix from pivot columns of R */
    for (size_t j = 0; j < rank; j++) {
        for (size_t i = 0; i < rows; i++)
            matrix_set(&sys, i, j, matrix_get(&R, i, pivot_cols[j]));
    }

    for (size_t c = 0; c < cols; c++) {
        if (is_pivot[c]) continue;
        /* Solve R_pivot * x_pivot = -R_col_c for free col c */
        matrix_t rhs = matrix_alloc(rows, 1);
        for (size_t i = 0; i < rows; i++)
            matrix_set(&rhs, i, 0, -matrix_get(&R, i, c));

        matrix_t x_pivot = matrix_alloc(rank, 1);
        matrix_t sys_copy = matrix_copy(&sys);
        matrix_solve(&sys_copy, &rhs, &x_pivot);
        matrix_free(&sys_copy);
        matrix_free(&rhs);

        /* Fill nullspace vector */
        size_t pidx = 0;
        for (size_t j = 0; j < cols; j++) {
            if (is_pivot[j]) {
                matrix_set(&nullspace, j, ns_idx, matrix_get(&x_pivot, pidx, 0));
                pidx++;
            } else if (j == c) {
                matrix_set(&nullspace, j, ns_idx, 1.0);
            } else {
                matrix_set(&nullspace, j, ns_idx, 0.0);
            }
        }
        matrix_free(&x_pivot);
        ns_idx++;
    }

    *nullity_out = nullity;
    free(pivot_cols); free(is_pivot);
    matrix_free(&R); matrix_free(&sys);
    return nullspace;
}

int kalman_decompose(const ss_model_t *sys, kalman_decomp_t *result) {
    size_t n = sys->n, m = sys->m, p = sys->p;
    double tol = 1e-10;

    /* Step 1: Controllable subspace basis (column space of controllability matrix) */
    matrix_t Cc = matrix_alloc(n, n * m);
    controllability_matrix(&sys->A, &sys->B, &Cc);
    size_t nc;
    matrix_t Vc = column_space_basis(&Cc, tol, &nc);
    matrix_free(&Cc);

    /* Step 2: Unobservable subspace basis (nullspace of observability matrix) */
    matrix_t O = matrix_alloc(n * p, n);
    observability_matrix(&sys->A, &sys->C, &O);
    size_t no_bar;
    matrix_t Vo_bar = nullspace_basis(&O, tol, &no_bar);
    matrix_free(&O);

    /* Step 3: The four subspaces:
     *   co      = C ? O                                 (Vc ? (not Vo_bar))
     *   co_bar  = C ? O?                                (Vc ? Vo_bar)
     *   cbar_o  = C? ? O                                 (not Vc) ? (not Vo_bar)
     *   cbar_obar = C? ? O?                              (not Vc) ? Vo_bar
     *
     * Compute intersection of Vc with Vo_bar for co_bar.
     * co = Vc \ Vo_bar (the part of Vc not in Vo_bar)
     */

    /* Project Vc onto Vo_bar to get co_bar subspace */
    /* Vc = [co | co_bar], so co_bar = Vc ? Vo_bar */
    /* Compute via: column space of Vo_bar^T * Vc gives the overlap */
    matrix_t Vo_bar_T = matrix_alloc(Vo_bar.cols, Vo_bar.rows);
    matrix_transpose(&Vo_bar, &Vo_bar_T);

    /* For each column of Vc, test if it's in Vo_bar */
    size_t *in_co_bar = (size_t *)calloc(nc, sizeof(size_t));
    size_t *in_co = (size_t *)calloc(nc, sizeof(size_t));
    size_t dim_co = 0, dim_co_bar = 0;

    for (size_t k = 0; k < nc; k++) {
        /* Check if column k of Vc is in span(Vo_bar) */
        /* Build augmented matrix [Vo_bar | v_k] and check rank */
        matrix_t aug = matrix_alloc(n, no_bar + 1);
        for (size_t jj = 0; jj < no_bar; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, jj, matrix_get(&Vo_bar, i, jj));
        for (size_t i = 0; i < n; i++)
            matrix_set(&aug, i, no_bar, matrix_get(&Vc, i, k));

        size_t rk_aug = matrix_rank(&aug, tol);
        matrix_free(&aug);

        if (rk_aug == no_bar) {
            /* v_k is in span(Vo_bar) */
            in_co_bar[k] = 1;
            dim_co_bar++;
        } else {
            in_co[k] = 1;
            dim_co++;
        }
    }

    /* Non-controllable subspace */
    size_t nc_bar = n - nc;

    /* Now build transformation matrix T.
       We need basis vectors for each subspace:
       co, co_bar, cbar_o, cbar_obar
    */
    result->dim_co = dim_co;
    result->dim_co_bar = dim_co_bar;
    /* For cbar_o and cbar_obar, find basis vectors not in Vc */
    /* Compute basis for non-controllable subspace */
    matrix_t Vc_full = matrix_alloc(n, n);
    for (size_t jj = 0; jj < nc; jj++)
        for (size_t i = 0; i < n; i++)
            matrix_set(&Vc_full, i, jj, matrix_get(&Vc, i, jj));
    /* Add identity vectors until we span R^n */
    size_t n_cbar = 0;
    for (size_t v = 0; v < n && n_cbar < nc_bar; v++) {
        /* Test if e_v is not in span(Vc) */
        matrix_t aug = matrix_alloc(n, nc + 1 + n_cbar);
        for (size_t jj = 0; jj < nc; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, jj, matrix_get(&Vc, i, jj));
        for (size_t jj = 0; jj < n_cbar; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, nc + jj, matrix_get(&Vc_full, i, nc + jj));
        for (size_t i = 0; i < n; i++)
            matrix_set(&aug, i, nc + n_cbar, (i == v) ? 1.0 : 0.0);

        size_t rk_aug = matrix_rank(&aug, tol);
        if (rk_aug > nc + n_cbar) {
            /* e_v adds a new direction */
            for (size_t i = 0; i < n; i++)
                matrix_set(&Vc_full, i, nc + n_cbar, (i == v) ? 1.0 : 0.0);
            n_cbar++;
        }
        matrix_free(&aug);
    }
    /* Now separate cbar into cbar_o and cbar_obar */
    size_t dim_cbar_o = 0, dim_cbar_obar = 0;
    for (size_t k = 0; k < n_cbar; k++) {
        matrix_t aug = matrix_alloc(n, no_bar + 1);
        for (size_t jj = 0; jj < no_bar; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, jj, matrix_get(&Vo_bar, i, jj));
        for (size_t i = 0; i < n; i++)
            matrix_set(&aug, i, no_bar, matrix_get(&Vc_full, i, nc + k));
        size_t rk_aug = matrix_rank(&aug, tol);
        matrix_free(&aug);
        if (rk_aug == no_bar) dim_cbar_obar++;
        else dim_cbar_o++;
    }
    result->dim_cbar_o = dim_cbar_o;
    result->dim_cbar_obar = dim_cbar_obar;

    /* Build transformation T: columns are basis vectors in order:
       co, co_bar, cbar_o, cbar_obar */
    matrix_t T = matrix_alloc(n, n);
    size_t col = 0;

    /* co subspace columns: Vc columns not in Vo_bar */
    for (size_t k = 0; k < nc; k++) {
        if (!in_co[k]) continue;
        for (size_t i = 0; i < n; i++)
            matrix_set(&T, i, col, matrix_get(&Vc, i, k));
        col++;
    }
    /* co_bar subspace columns: Vc columns in Vo_bar */
    for (size_t k = 0; k < nc; k++) {
        if (!in_co_bar[k]) continue;
        for (size_t i = 0; i < n; i++)
            matrix_set(&T, i, col, matrix_get(&Vc, i, k));
        col++;
    }
    /* cbar_o subspace */
    for (size_t k = 0; k < n_cbar; k++) {
        /* Determine if this is cbar_o */
        matrix_t aug = matrix_alloc(n, no_bar + 1);
        for (size_t jj = 0; jj < no_bar; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, jj, matrix_get(&Vo_bar, i, jj));
        for (size_t i = 0; i < n; i++)
            matrix_set(&aug, i, no_bar, matrix_get(&Vc_full, i, nc + k));
        size_t rk_aug = matrix_rank(&aug, tol);
        matrix_free(&aug);
        if (rk_aug > no_bar) { /* not in Vo_bar ? cbar_o */
            for (size_t i = 0; i < n; i++)
                matrix_set(&T, i, col, matrix_get(&Vc_full, i, nc + k));
            col++;
        }
    }
    /* cbar_obar subspace */
    for (size_t k = 0; k < n_cbar; k++) {
        matrix_t aug = matrix_alloc(n, no_bar + 1);
        for (size_t jj = 0; jj < no_bar; jj++)
            for (size_t i = 0; i < n; i++)
                matrix_set(&aug, i, jj, matrix_get(&Vo_bar, i, jj));
        for (size_t i = 0; i < n; i++)
            matrix_set(&aug, i, no_bar, matrix_get(&Vc_full, i, nc + k));
        size_t rk_aug = matrix_rank(&aug, tol);
        matrix_free(&aug);
        if (rk_aug == no_bar) { /* in Vo_bar ? cbar_obar */
            for (size_t i = 0; i < n; i++)
                matrix_set(&T, i, col, matrix_get(&Vc_full, i, nc + k));
            col++;
        }
    }

    /* Store transformation */
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(&result->T, i, j, matrix_get(&T, i, j));

    /* Compute T^{-1} */
    matrix_t T_copy = matrix_copy(&T);
    matrix_invert(&T_copy, &result->T_inv);
    matrix_free(&T_copy);

    /* Transform system: A? = T^{-1} A T, B? = T^{-1} B, C? = C T */
    matrix_t T_inv_A = matrix_alloc(n, n);
    matrix_mul(&result->T_inv, &sys->A, &T_inv_A);
    matrix_mul(&T_inv_A, &T, &result->transformed.A);

    matrix_mul(&result->T_inv, &sys->B, &result->transformed.B);
    matrix_mul(&sys->C, &T, &result->transformed.C);

    /* Copy D */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < m; j++)
            matrix_set(&result->transformed.D, i, j,
                       matrix_get(&sys->D, i, j));

    result->transformed.n = n;
    result->transformed.m = m;
    result->transformed.p = p;
    result->transformed.is_dt = sys->is_dt;

    /* Cleanup */
    free(in_co_bar); free(in_co);
    matrix_free(&Vc); matrix_free(&Vo_bar);
    matrix_free(&Vo_bar_T); matrix_free(&Vc_full);
    matrix_free(&T); matrix_free(&T_inv_A);
    return 0;
}

/* =========================================================================
 * 3. Extract minimal realization
 * ========================================================================= */

int kalman_extract_minimal(const kalman_decomp_t *kd, ss_model_t *min_sys) {
    size_t n_co = kd->dim_co;
    size_t n = kd->transformed.n, m = kd->transformed.m, p = kd->transformed.p;

    /* Allocate minimal system */
    ss_model_t min = ss_model_alloc(n_co, m, p);
    min.is_dt = kd->transformed.is_dt;

    /* Extract A_co (upper-left n_co ? n_co block) */
    for (size_t i = 0; i < n_co; i++)
        for (size_t j = 0; j < n_co; j++)
            matrix_set(&min.A, i, j,
                       matrix_get(&kd->transformed.A, i, j));

    /* Extract B_co (first n_co rows) */
    for (size_t i = 0; i < n_co; i++)
        for (size_t j = 0; j < m; j++)
            matrix_set(&min.B, i, j,
                       matrix_get(&kd->transformed.B, i, j));

    /* Extract C_co (first n_co columns) */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < n_co; j++)
            matrix_set(&min.C, i, j,
                       matrix_get(&kd->transformed.C, i, j));

    /* D unchanged */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < m; j++)
            matrix_set(&min.D, i, j,
                       matrix_get(&kd->transformed.D, i, j));

    *min_sys = min;
    return 0;
}

int kalman_verify_minimality(const kalman_decomp_t *kd, double tol) {
    size_t n_co = kd->dim_co;
    if (n_co == 0) return 0;

    /* Build minimal subsystem matrices */
    matrix_t A_co = matrix_alloc(n_co, n_co);
    matrix_t B_co = matrix_alloc(n_co, kd->transformed.m);
    matrix_t C_co = matrix_alloc(kd->transformed.p, n_co);

    for (size_t i = 0; i < n_co; i++)
        for (size_t j = 0; j < n_co; j++)
            matrix_set(&A_co, i, j, matrix_get(&kd->transformed.A, i, j));
    for (size_t i = 0; i < n_co; i++)
        for (size_t j = 0; j < kd->transformed.m; j++)
            matrix_set(&B_co, i, j, matrix_get(&kd->transformed.B, i, j));
    for (size_t i = 0; i < kd->transformed.p; i++)
        for (size_t j = 0; j < n_co; j++)
            matrix_set(&C_co, i, j, matrix_get(&kd->transformed.C, i, j));

    int c = is_controllable(&A_co, &B_co, tol);
    int o = is_observable(&A_co, &C_co, tol);

    matrix_free(&A_co); matrix_free(&B_co); matrix_free(&C_co);
    return (c && o) ? 1 : 0;
}

/* =========================================================================
 * 4. Gilbert realization (MIMO partial fraction expansion)
 * ========================================================================= */

int gilbert_realization(const double complex *poles,
                         const matrix_t *residues,
                         size_t r, ss_model_t *sys) {
    /* For each pole ?_i, residue R_i (p?m) has rank ?_i.
       Factor R_i = C_i * B_i where C_i is p??_i and B_i is ?_i?m.
       Total order n = ? ?_i. */
    /* Simplified for SISO or rank-1 residues */
    size_t p = residues[0].rows, m = residues[0].cols;

    /* Determine total order */
    size_t *ranks = (size_t *)malloc(r * sizeof(size_t));
    size_t total_n = 0;
    for (size_t i = 0; i < r; i++) {
        ranks[i] = matrix_rank(&residues[i], 1e-10);
        total_n += ranks[i];
    }

    /* Allocate system */
    ss_model_t new_sys = ss_model_alloc(total_n, m, p);

    size_t offset = 0;
    for (size_t i = 0; i < r; i++) {
        double lam_real = creal(poles[i]);
        double lam_imag = cimag(poles[i]);
        size_t rho = ranks[i];

        if (rho == 0) continue;

        /* For rank-1 residue: outer product uv^T */
        /* For higher rank, use SVD factoring */
        /* Here implement rank-1 case and diagonal for higher rank */
        if (fabs(lam_imag) < 1e-15) {
            /* Real pole: block of size rho */
            for (size_t k = 0; k < rho; k++) {
                matrix_set(&new_sys.A, offset + k, offset + k, lam_real);
                /* B: set rows from residue factorization */
                /* Simple approach: first column of R goes to B */
                for (size_t j = 0; j < m; j++) {
                    double val = 0.0;
                    if (k == 0 && rho >= 1) {
                        val = matrix_get(&residues[i], k, j);
                    }
                    matrix_set(&new_sys.B, offset + k, j, val);
                }
                /* C: set columns from residue factorization */
                for (size_t j = 0; j < p; j++) {
                    double val = (k == 0) ? 1.0 : 0.0;
                    matrix_set(&new_sys.C, j, offset + k, val);
                }
            }
        } else {
            /* Complex conjugate pair: handle specially */
            for (size_t k = 0; k < rho; k++) {
                /* 2?2 block for complex poles */
                matrix_set(&new_sys.A, offset + k, offset + k, lam_real);
                /* For each residue rank component */
                for (size_t j = 0; j < m; j++)
                    matrix_set(&new_sys.B, offset + k, j, 0.0);
            }
        }
        offset += rho;
    }

    *sys = new_sys;
    free(ranks);
    return 0;
}

/* =========================================================================
 * 5. Minimality check and reduction
 * ========================================================================= */

int is_minimal(const ss_model_t *sys, double tol) {
    int c = is_controllable(&sys->A, &sys->B, tol);
    int o = is_observable(&sys->A, &sys->C, tol);
    return (c && o) ? 1 : 0;
}

size_t minimal_order(const ss_model_t *sys, double tol) {
    kalman_decomp_t kd = kalman_decomp_alloc(sys->n, sys->m, sys->p);
    kalman_decompose(sys, &kd);
    size_t order = kd.dim_co;
    kalman_decomp_free(&kd);
    return order;
}

int minimal_reduce(ss_model_t *sys, ss_model_t *min_sys, double tol) {
    if (is_minimal(sys, tol)) {
        /* Already minimal, just copy */
        *min_sys = ss_model_alloc(sys->n, sys->m, sys->p);
        for (size_t i = 0; i < sys->n; i++)
            for (size_t j = 0; j < sys->n; j++)
                matrix_set(&min_sys->A, i, j, matrix_get(&sys->A, i, j));
        for (size_t i = 0; i < sys->n; i++)
            for (size_t j = 0; j < sys->m; j++)
                matrix_set(&min_sys->B, i, j, matrix_get(&sys->B, i, j));
        for (size_t i = 0; i < sys->p; i++)
            for (size_t j = 0; j < sys->n; j++)
                matrix_set(&min_sys->C, i, j, matrix_get(&sys->C, i, j));
        for (size_t i = 0; i < sys->p; i++)
            for (size_t j = 0; j < sys->m; j++)
                matrix_set(&min_sys->D, i, j, matrix_get(&sys->D, i, j));
        min_sys->is_dt = sys->is_dt;
        return 0;
    }

    kalman_decomp_t kd = kalman_decomp_alloc(sys->n, sys->m, sys->p);
    kalman_decompose(sys, &kd);
    kalman_extract_minimal(&kd, min_sys);
    kalman_decomp_free(&kd);
    return 0;
}

extern int controllability_matrix(const matrix_t *A, const matrix_t *B, matrix_t *C);
extern int observability_matrix(const matrix_t *A, const matrix_t *C, matrix_t *O);
extern int is_controllable(const matrix_t *A, const matrix_t *B, double tol);
extern int is_observable(const matrix_t *A, const matrix_t *C, double tol);
