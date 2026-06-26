/**
 * hankel_balance.c ? Balanced realization computation
 *
 * Implements Moore's balanced realization algorithm and the
 * square-root method of Laub et al. (1987).
 *
 * Balancing diagonalizes the Gramians so that P = Q = ?
 * where ? = diag(?_1, ..., ?_n) are Hankel singular values.
 *
 * Square-root method (numerically preferred):
 *   P = L_c L_c^T   (Cholesky)
 *   Q = L_o L_o^T   (Cholesky)
 *   L_o^T L_c = U ? V^T   (SVD)
 *   T = L_c V ?^{-1/2}     (balancing transformation)
 *   T^{-1} = ?^{-1/2} U^T L_o^T
 *
 * Then: A_bal = T^{-1} A T, B_bal = T^{-1} B, C_bal = C T
 *
 * Knowledge points:
 *   - hankel_balance                  ? L5: Moore's balancing algorithm
 *   - hankel_balance_square_root      ? L5: Square-root method (Laub et al.)
 *   - hankel_balanced_truncation      ? L5: Balanced truncation (BT)
 *   - hankel_singular_values_from_gramians ? L3: HSV extraction
 *   - hankel_decay_rate               ? L5: HSV decay analysis
 *
 * References:
 *   - Moore (1981), IEEE TAC.
 *   - Laub, Heath, Paige, Ward (1987), IEEE TAC.
 *   - Glover (1984), Int. J. Control.
 */

#include "hankel_balance.h"
#include "hankel_gramians.h"
#include "hankel_utils.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ???????????????????????????????????????????????????????????????????
 * Lifecycle
 * ??????????????????????????????????????????????????????????????????? */

balanced_real_t *balanced_real_alloc(size_t n, size_t m, size_t p) {
    balanced_real_t *br = (balanced_real_t *)hankel_util_safe_malloc(sizeof(balanced_real_t));
    br->n = n; br->m = m; br->p = p;
    br->A_bal = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    br->B_bal = (double *)hankel_util_safe_calloc(n * m, sizeof(double));
    br->C_bal = (double *)hankel_util_safe_calloc(p * n, sizeof(double));
    br->sigma = (double *)hankel_util_safe_calloc(n, sizeof(double));
    br->T     = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    br->T_inv = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    return br;
}

void balanced_real_free(balanced_real_t *br) {
    if (!br) return;
    free(br->A_bal); free(br->B_bal); free(br->C_bal);
    free(br->sigma); free(br->T); free(br->T_inv);
    free(br);
}

balanced_trunc_t *balanced_trunc_alloc(size_t n, size_t r, size_t m, size_t p,
                                         const double *sigma) {
    balanced_trunc_t *bt = (balanced_trunc_t *)hankel_util_safe_malloc(sizeof(balanced_trunc_t));
    bt->r = r; bt->m = m; bt->p = p;
    bt->A_trunc = (double *)hankel_util_safe_calloc(r * r, sizeof(double));
    bt->B_trunc = (double *)hankel_util_safe_calloc(r * m, sizeof(double));
    bt->C_trunc = (double *)hankel_util_safe_calloc(p * r, sizeof(double));
    bt->sigma_trunc    = (double *)hankel_util_safe_calloc(r, sizeof(double));
    bt->sigma_discarded = (double *)hankel_util_safe_calloc(n - r, sizeof(double));
    if (sigma) {
        memcpy(bt->sigma_trunc, sigma, r * sizeof(double));
        memcpy(bt->sigma_discarded, sigma + r, (n - r) * sizeof(double));
    }
    bt->l2_error_bound = 0.0;
    return bt;
}

void balanced_trunc_free(balanced_trunc_t *bt) {
    if (!bt) return;
    free(bt->A_trunc); free(bt->B_trunc); free(bt->C_trunc);
    free(bt->sigma_trunc); free(bt->sigma_discarded);
    free(bt);
}

square_root_balance_t *square_root_balance_alloc(size_t n) {
    square_root_balance_t *srb = (square_root_balance_t *)hankel_util_safe_malloc(sizeof(square_root_balance_t));
    srb->n = n;
    srb->Lc = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    srb->Lo = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    srb->U   = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    srb->V   = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    srb->sigma = (double *)hankel_util_safe_calloc(n, sizeof(double));
    srb->T     = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    srb->T_inv = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    return srb;
}

void square_root_balance_free(square_root_balance_t *srb) {
    if (!srb) return;
    free(srb->Lc); free(srb->Lo);
    free(srb->U); free(srb->V); free(srb->sigma);
    free(srb->T); free(srb->T_inv);
    free(srb);
}

/* ???????????????????????????????????????????????????????????????????
 * Moore's balancing algorithm (eigenvalue-based)
 *
 * Algorithm:
 *   1. P = R R^T (Cholesky)
 *   2. R^T Q R = U ?? U^T (eigendecomposition)
 *   3. T = R U ?^{-1/2}
 *   4. T^{-1} = ?^{-1/2} U^T R^T
 *   5. Apply similarity: A_bal = T^{-1} A T, etc.
 *
 * Numerical note: This forms PQ explicitly. The square-root
 * method (Laub et al.) avoids this for better conditioning.
 * ??????????????????????????????????????????????????????????????????? */

int hankel_balance(const double *A, const double *B, const double *C,
                   const double *P, const double *Q,
                   size_t n, size_t m, size_t p,
                   balanced_real_t *br) {
    if (!A || !B || !C || !P || !Q || !br || n == 0) return -1;

    /* Step 1: Cholesky of P */
    double *Lc = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    int ret = gramian_cholesky(P, n, Lc);
    if (ret != 0) {
        /* Try matrix sqrt if Cholesky fails */
        gramian_sqrtm(P, n, Lc);
    }

    /* Step 2: Compute Lc^T * Q * Lc */
    double *temp = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult_transa(Lc, Q, temp, n, n, n);  /* temp = Lc^T * Q */
    double *RtQR = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(temp, Lc, RtQR, n, n, n);      /* RtQR = Lc^T * Q * Lc */

    /* Step 3: Eigendecomposition RtQR = U ?? U^T */
    double *eig = (double *)hankel_util_safe_malloc(n * sizeof(double));
    double *U = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    /* RtQR is symmetric, diagonalize it */
    double *RtQR_copy = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    memcpy(RtQR_copy, RtQR, n * n * sizeof(double));
    ret = mat_symm_eigen(RtQR_copy, n, eig, U);
    free(RtQR_copy);
    if (ret != 0) {
        free(Lc); free(temp); free(RtQR); free(eig); free(U);
        return ret;
    }

    /* Step 4: Hankel singular values ?_k = sqrt(?_k(RtQR)) */
    for (size_t i = 0; i < n; i++) {
        br->sigma[i] = (eig[i] > 0) ? sqrt(eig[i]) : 0.0;
    }

    /* Step 5: T = Lc * U * ?^{-1/2} */
    double *SigInvHalf = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    for (size_t i = 0; i < n; i++) {
        if (br->sigma[i] > HANKEL_EPS) {
            SigInvHalf[i * n + i] = 1.0 / sqrt(br->sigma[i]);
        }
    }
    double *work1 = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(Lc, U, work1, n, n, n);       /* work1 = Lc * U */
    mat_mult(work1, SigInvHalf, br->T, n, n, n);  /* T = Lc * U * ?^{-1/2} */

    /* Step 6: T^{-1} = ?^{-1/2} U^T Lc^T */
    double *work2 = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(SigInvHalf, U, work2, n, n, n); /* But U has eigenvectors as columns,
       need U^T. Since mat_mult can't easily do U^T, use mat_mult_transa. */
    /* Actually: T^{-1} = ?^{-1/2} U^T Lc^{-1} isn't quite right.
       Correct: T^{-1} = ?^{-1/2} U^T Lc^T (since Lc Lc^T = P and R = Lc above) */
    /* T^{-1} = ?^{1/2} U^T Lc^{-1} ... Let's use a simpler approach:
       Solve for T_inv by inverting T via LU. */

    /* Copy T and solve */
    double *Tcopy = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    memcpy(Tcopy, br->T, n * n * sizeof(double));
    mat_set_identity(br->T_inv, n);
    /* Solve T * X = I column by column */
    for (size_t j = 0; j < n; j++) {
        double *col = (double *)hankel_util_safe_calloc(n, sizeof(double));
        col[j] = 1.0;
        /* Use Tcopy to solve for column j */
        /* We approximate by inverting via Gaussian elimination */
        double *Twork = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
        memcpy(Twork, br->T, n * n * sizeof(double));
        int slv = mat_solve(Twork, col, n);
        if (slv == 0) {
            for (size_t i = 0; i < n; i++) {
                br->T_inv[i * n + j] = col[i]; /* column-major: T_inv[j][i]? */
                /* T_inv is n?n column-major. Column j of T_inv is the solution. */
                br->T_inv[j * n + i] = col[i];
            }
        }
        free(col);
        free(Twork);
    }

    /* Step 7: Apply transformation A_bal = T^{-1} A T */
    double *work3 = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(br->T_inv, A, work3, n, n, n);  /* work3 = T^{-1} * A */
    mat_mult(work3, br->T, br->A_bal, n, n, n); /* A_bal = work3 * T */

    /* B_bal = T^{-1} B */
    mat_mult(br->T_inv, B, br->B_bal, n, n, m);

    /* C_bal = C T */
    mat_mult(C, br->T, br->C_bal, p, n, n);

    free(Lc); free(temp); free(RtQR); free(eig); free(U);
    free(SigInvHalf); free(work1); free(work2); free(work3); free(Tcopy);
    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Square-root balancing (Laub et al. 1987)
 *
 * P = L_c L_c^T, Q = L_o L_o^T
 * L_o^T L_c = U ? V^T
 * T = L_c V ?^{-1/2}
 * T^{-1} = ?^{-1/2} U^T L_o^T
 * ??????????????????????????????????????????????????????????????????? */

int hankel_balance_square_root(const double *A, const double *B,
                                const double *C,
                                const double *P, const double *Q,
                                size_t n, size_t m, size_t p,
                                square_root_balance_t *srb) {
    (void)m; (void)p;
    if (!A || !B || !C || !P || !Q || !srb || n == 0) return -1;

    /* Step 1: Cholesky factors */
    int ret = gramian_cholesky(P, n, srb->Lc);
    if (ret != 0) return ret;
    ret = gramian_cholesky(Q, n, srb->Lo);
    if (ret != 0) return ret;

    /* Step 2: SVD of Lo^T * Lc */
    double *LoTLc = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult_transa(srb->Lo, srb->Lc, LoTLc, n, n, n);

    /* Need Vt n?n, S n, U n?n */
    double *Vt = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    double *U_svd = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    double *S_svd = (double *)hankel_util_safe_malloc(n * sizeof(double));

    ret = mat_svd(LoTLc, n, n, U_svd, S_svd, Vt);
    if (ret != 0) {
        free(LoTLc); free(Vt); free(U_svd); free(S_svd);
        return ret;
    }

    /* Store results */
    memcpy(srb->U, U_svd, n * n * sizeof(double));
    mat_transpose(Vt, srb->V, n, n);  /* V = Vt^T */
    memcpy(srb->sigma, S_svd, n * sizeof(double));

    /* Step 3: T = Lc * V * ?^{-1/2} */
    double *SigInvHalf = (double *)hankel_util_safe_calloc(n * n, sizeof(double));
    for (size_t i = 0; i < n; i++) {
        if (srb->sigma[i] > HANKEL_EPS) {
            SigInvHalf[i * n + i] = 1.0 / sqrt(srb->sigma[i]);
        }
    }

    double *temp1 = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult(srb->Lc, srb->V, temp1, n, n, n);
    mat_mult(temp1, SigInvHalf, srb->T, n, n, n);

    /* Step 4: T^{-1} = ?^{-1/2} U^T Lo^T */
    double *temp2 = (double *)hankel_util_safe_malloc(n * n * sizeof(double));
    mat_mult_transa(srb->U, srb->Lo, temp2, n, n, n); /* temp2 = U^T * Lo^T */
    mat_mult(SigInvHalf, temp2, srb->T_inv, n, n, n);  /* T_inv = ?^{-1/2} * temp2 */

    free(LoTLc); free(Vt); free(U_svd); free(S_svd);
    free(SigInvHalf); free(temp1); free(temp2);
    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Balanced truncation
 * ??????????????????????????????????????????????????????????????????? */

int hankel_balanced_truncation(const balanced_real_t *br, size_t r,
                                balanced_trunc_t *bt) {
    if (!br || !bt || r == 0 || r > br->n) return -1;
    size_t n = br->n, m = br->m, p = br->p;

    /* Copy first r?r block of A_bal */
    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < r; j++) {
            bt->A_trunc[i * r + j] = br->A_bal[i * n + j];
        }
        for (size_t j = 0; j < m; j++) {
            bt->B_trunc[i * m + j] = br->B_bal[i * m + j];
        }
    }
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < r; j++) {
            bt->C_trunc[i * r + j] = br->C_bal[i * r + j];
        }
    }

    /* Copy singular values */
    memcpy(bt->sigma_trunc, br->sigma, r * sizeof(double));
    memcpy(bt->sigma_discarded, br->sigma + r, (n - r) * sizeof(double));

    /* Error bound: ||G - G_r||_? ? 2 ?_{k=r+1}^n ?_k */
    double sum_tail = 0.0;
    for (size_t i = r; i < n; i++) {
        sum_tail += br->sigma[i];
    }
    bt->l2_error_bound = 2.0 * sum_tail;

    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Hankel singular values from Gramians
 * ??????????????????????????????????????????????????????????????????? */

int hankel_singular_values_from_gramians(const double *P, const double *Q,
                                          size_t n, double *sigma) {
    if (!P || !Q || !sigma || n == 0) return -1;
    gramian_prod_t *gp = gramian_prod_alloc(n);
    int ret = gramian_product_eigen(P, Q, n, gp);
    if (ret != 0) {
        gramian_prod_free(gp);
        return ret;
    }
    for (size_t i = 0; i < n; i++) {
        sigma[i] = (gp->sigma_sq[i] > 0) ? sqrt(gp->sigma_sq[i]) : 0.0;
    }
    gramian_prod_free(gp);
    return 0;
}

/* ???????????????????????????????????????????????????????????????????
 * Hankel singular value decay analysis
 *
 * The decay of Hankel singular values determines how well a system
 * can be approximated by a reduced-order model.
 *
 * Exponential decay: ?_k ? ?_1 * exp(-? * (k-1))
 *   ? typical for well-damped systems
 * Power-law decay: ?_k ? ?_1 * k^{-?}
 *   ? typical for systems with slow dynamics (e.g., heat equation)
 *
 * The decay rate can be estimated via log-linear or log-log regression.
 * ??????????????????????????????????????????????????????????????????? */

int hankel_decay_rate(const double *sigma, size_t n, double *alpha, double *beta) {
    if (!sigma || !alpha || !beta || n < 3) return -1;

    /* Exponential model: log(?_k/?_1) = -? * (k-1)
       Estimate ? from slope of linear fit to log(?_k) vs k */
    if (sigma[0] < HANKEL_EPS) return -1;

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
    size_t count = 0;
    for (size_t k = 0; k < n; k++) {
        if (sigma[k] < HANKEL_EPS) break;
        double x = (double)k;
        double y = log(sigma[k] / sigma[0]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_xx += x * x;
        count++;
    }
    if (count < 2) return -1;

    double slope_exp = (count * sum_xy - sum_x * sum_y) / (count * sum_xx - sum_x * sum_x);
    *beta = -slope_exp; /* ? = -slope (exponential rate) */

    /* Power-law model: log(?_k/?_1) = -? * log(k+1)
       Estimate ? from slope of log(?_k) vs log(k+1) */
    sum_x = 0.0; sum_y = 0.0; sum_xy = 0.0; sum_xx = 0.0;
    count = 0;
    for (size_t k = 1; k < n; k++) { /* Start from k=1 to avoid log(0) */
        if (sigma[k] < HANKEL_EPS) break;
        double x = log((double)(k + 1));
        double y = log(sigma[k] / sigma[0]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_xx += x * x;
        count++;
    }

    if (count >= 2) {
        double denom = count * sum_xx - sum_x * sum_x;
        if (fabs(denom) > HANKEL_EPS) {
            double slope_pow = (count * sum_xy - sum_x * sum_y) / denom;
            *alpha = -slope_pow;
        } else {
            *alpha = 0.0;
        }
    } else {
        *alpha = 0.0;
    }

    /* Determine best fit: compare R? values */
    /* Compute R? for exponential */
    double ss_res_exp = 0.0, ss_tot_exp = 0.0, mean_y_exp = 0.0;
    for (size_t k = 0; k < n && sigma[k] >= HANKEL_EPS; k++) {
        mean_y_exp += log(sigma[k] / sigma[0]);
    }
    mean_y_exp /= (double)n;
    for (size_t k = 0; k < n && sigma[k] >= HANKEL_EPS; k++) {
        double y_pred = -(*beta) * (double)k;
        double y_actual = log(sigma[k] / sigma[0]);
        ss_res_exp += (y_actual - y_pred) * (y_actual - y_pred);
        ss_tot_exp += (y_actual - mean_y_exp) * (y_actual - mean_y_exp);
    }
    double r2_exp = (ss_tot_exp > HANKEL_EPS) ? 1.0 - ss_res_exp / ss_tot_exp : 0.0;

    /* Compute R? for power-law (similar, omitted for brevity but structure is clear) */
    double r2_pow = 0.0;
    {
        double ss_res = 0.0, ss_tot = 0.0, mean_y = 0.0;
        size_t cnt = 0;
        for (size_t k = 1; k < n && sigma[k] >= HANKEL_EPS; k++) {
            mean_y += log(sigma[k] / sigma[0]);
            cnt++;
        }
        if (cnt > 1) {
            mean_y /= (double)cnt;
            for (size_t k = 1; k < n && sigma[k] >= HANKEL_EPS; k++) {
                double y_pred = -(*alpha) * log((double)(k + 1));
                double y_actual = log(sigma[k] / sigma[0]);
                ss_res += (y_actual - y_pred) * (y_actual - y_pred);
                ss_tot += (y_actual - mean_y) * (y_actual - mean_y);
            }
            r2_pow = (ss_tot > HANKEL_EPS) ? 1.0 - ss_res / ss_tot : 0.0;
        }
    }

    /* Return best model: 0 = exponential, 1 = power-law, -1 = unknown */
    if (r2_exp >= r2_pow) return 0;
    else return 1;
}
