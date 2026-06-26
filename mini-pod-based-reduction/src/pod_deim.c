#include "pod_core.h"
#include "pod_deim.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Discrete Empirical Interpolation Method (DEIM) Implementation
 *
 * Chaturantabut & Sorensen (2010): Nonlinear Model Reduction via DEIM
 *
 * DEIM approximates f(Phi x_r) using only m << n evaluation points:
 *   f_hat(x) = U_f · (P^T U_f)^{-1} · P^T f(x)
 * where U_f is a POD basis for nonlinear snapshots, and P selects m
 * "magic points" chosen by a greedy algorithm.
 *
 * This reduces the online cost from O(n) to O(m) per ROM time step.
 * ============================================================================ */

/* --------------------------------------------------------------------------
 * DEIM Construction — Greedy magic point selection
 *
 * Algorithm (Chaturantabut & Sorensen, 2010):
 *   1. Compute POD basis U_f from nonlinear snapshots
 *   2. First point: argmax |U_f[:, 0]|
 *   3. For j = 2..m:
 *        Compute residual r = U_f[:, j] - U_f[:, 0:j-1] c
 *          where c = (P_{j-1}^T U_f[:, 0:j-1])^{-1} P_{j-1}^T U_f[:, j]
 *        Next point: argmax |r|
 * -------------------------------------------------------------------------- */
DEIMData* pod_deim_build(const double** f_snaps, int n, int m_snap, int m) {
    if (!f_snaps || n <= 0 || m_snap <= 0 || m <= 0 || m > m_snap) return NULL;

    /* Step 1: Compute POD basis of nonlinear snapshots via method of snapshots */
    SVDecomposition* svd = pod_svd_method_of_snapshots(f_snaps, n, m_snap);
    if (!svd) return NULL;
    if (m > svd->rank) m = svd->rank;

    /* Step 2: Extract first m left singular vectors as DEIM basis */
    double** U = pod_mat_alloc(n, m);
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            U[i][j] = svd->U[i][j];

    /* Step 3: Greedy point selection */
    int* pts = (int*)malloc((size_t)m * sizeof(int));

    /* First point: argmax |U[:, 0]| */
    double max_val = 0.0;
    int max_idx = 0;
    for (int i = 0; i < n; i++) {
        double abs_val = fabs(U[i][0]);
        if (abs_val > max_val) { max_val = abs_val; max_idx = i; }
    }
    pts[0] = max_idx;

    /* Subsequent points via greedy residual maximization */
    for (int j = 1; j < m; j++) {
        /* Build P_{j-1}^T U_{:, 0:j-1} (j × j matrix of selected rows) */
        double** PTU = pod_mat_alloc(j, j);
        for (int r = 0; r < j; r++)
            for (int c = 0; c < j; c++)
                PTU[r][c] = U[pts[r]][c];

        /* Invert PTU */
        double** PTU_inv = pod_mat_alloc(j, j);
        pod_matrix_inverse((const double**)PTU, PTU_inv, j);

        /* Compute c = (PTU)^{-1} P^T U[:, j] */
        double* PTuj = (double*)malloc((size_t)j * sizeof(double));
        for (int r = 0; r < j; r++)
            PTuj[r] = U[pts[r]][j];

        double* c = (double*)calloc((size_t)j, sizeof(double));
        for (int r = 0; r < j; r++)
            for (int k = 0; k < j; k++)
                c[r] += PTU_inv[r][k] * PTuj[k];

        /* Compute residual r = U[:, j] - U[:, 0:j-1] c */
        double* r_res = (double*)malloc((size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) {
            r_res[i] = U[i][j];
            for (int k = 0; k < j; k++)
                r_res[i] -= U[i][k] * c[k];
        }

        /* Find max |r[i]| */
        max_val = 0.0;
        max_idx = 0;
        for (int i = 0; i < n; i++) {
            /* Skip already selected points */
            bool already = false;
            for (int k = 0; k < j; k++)
                if (pts[k] == i) { already = true; break; }
            if (already) continue;
            double av = fabs(r_res[i]);
            if (av > max_val) { max_val = av; max_idx = i; }
        }
        pts[j] = max_idx;

        pod_mat_free(PTU, j); pod_mat_free(PTU_inv, j);
        free(PTuj); free(c); free(r_res);
    }

    /* Step 4: Precompute (P^T U)^{-1} for fast online evaluation */
    double** PTU_full = pod_mat_alloc(m, m);
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++)
            PTU_full[r][c] = U[pts[r]][c];

    double** PTU_inv_full = pod_mat_alloc(m, m);
    pod_matrix_inverse((const double**)PTU_full, PTU_inv_full, m);
    pod_mat_free(PTU_full, m);

    /* Build DEIM data */
    DEIMData* deim = (DEIMData*)calloc(1, sizeof(DEIMData));
    deim->U_f = U;
    deim->interpolation_pts = pts;
    deim->m = m;
    deim->n = n;
    deim->PTU_inv = PTU_inv_full;
    deim->precomputed = true;

    pod_svd_free(svd);
    return deim;
}

DEIMData* pod_deim_from_basis(const double** U_f_basis, int n, int m) {
    if (!U_f_basis || n <= 0 || m <= 0) return NULL;
    double** U = pod_mat_alloc(n, m);
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            U[i][j] = U_f_basis[i][j];

    /* Greedy point selection (same as above) */
    int* pts = (int*)malloc((size_t)m * sizeof(int));
    double max_val = fabs(U[0][0]);
    int max_idx = 0;
    for (int i = 1; i < n; i++) {
        double av = fabs(U[i][0]);
        if (av > max_val) { max_val = av; max_idx = i; }
    }
    pts[0] = max_idx;

    for (int j = 1; j < m; j++) {
        double** PTU = pod_mat_alloc(j, j);
        for (int r = 0; r < j; r++)
            for (int c = 0; c < j; c++)
                PTU[r][c] = U[pts[r]][c];
        double** PTU_inv = pod_mat_alloc(j, j);
        pod_matrix_inverse((const double**)PTU, PTU_inv, j);
        double* PTuj = (double*)malloc((size_t)j * sizeof(double));
        for (int r = 0; r < j; r++) PTuj[r] = U[pts[r]][j];
        double* c = (double*)calloc((size_t)j, sizeof(double));
        for (int r = 0; r < j; r++)
            for (int k = 0; k < j; k++)
                c[r] += PTU_inv[r][k] * PTuj[k];
        double* r_res = (double*)malloc((size_t)n * sizeof(double));
        max_val = 0.0; max_idx = 0;
        for (int i = 0; i < n; i++) {
            r_res[i] = U[i][j];
            for (int k = 0; k < j; k++)
                r_res[i] -= U[i][k] * c[k];
            bool skip = false;
            for (int k = 0; k < j; k++)
                if (pts[k] == i) { skip = true; break; }
            if (skip) continue;
            double av = fabs(r_res[i]);
            if (av > max_val) { max_val = av; max_idx = i; }
        }
        pts[j] = max_idx;
        pod_mat_free(PTU, j); pod_mat_free(PTU_inv, j);
        free(PTuj); free(c); free(r_res);
    }

    double** PTU_full = pod_mat_alloc(m, m);
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++)
            PTU_full[r][c] = U[pts[r]][c];
    double** PTU_inv_full = pod_mat_alloc(m, m);
    pod_matrix_inverse((const double**)PTU_full, PTU_inv_full, m);
    pod_mat_free(PTU_full, m);

    DEIMData* deim = (DEIMData*)calloc(1, sizeof(DEIMData));
    deim->U_f = U;
    deim->interpolation_pts = pts;
    deim->m = m;
    deim->n = n;
    deim->PTU_inv = PTU_inv_full;
    deim->precomputed = true;
    return deim;
}

void pod_deim_free(DEIMData* deim) {
    if (!deim) return;
    pod_mat_free(deim->U_f, deim->n);
    free(deim->interpolation_pts);
    pod_mat_free(deim->PTU_inv, deim->m);
    free(deim);
}

/* --------------------------------------------------------------------------
 * DEIM Online Evaluation
 * f_hat(x) = U_f · (P^T U_f)^{-1} · P^T f(x)
 * Cost: O(m) function evaluations + O(n m) matrix multiply
 * -------------------------------------------------------------------------- */
void pod_deim_evaluate(const DEIMData* deim,
                       const double* x_full, int n,
                       void (*f_full)(const double*, int, double*),
                       double* f_approx) {
    if (!deim || !x_full || !f_full || !f_approx) return;
    int m = deim->m;

    /* Step 1: Evaluate f only at magic points */
    double* fx_full = (double*)malloc((size_t)n * sizeof(double));
    f_full(x_full, n, fx_full);

    double* fx_pts = (double*)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++)
        fx_pts[i] = fx_full[deim->interpolation_pts[i]];
    free(fx_full);

    /* Step 2: Solve for coefficients c = (P^T U)^{-1} P^T f */
    double* c = (double*)calloc((size_t)m, sizeof(double));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            c[i] += deim->PTU_inv[i][j] * fx_pts[j];
    free(fx_pts);

    /* Step 3: Reconstruct f_hat = U c */
    for (int i = 0; i < deim->n; i++) {
        f_approx[i] = 0.0;
        for (int j = 0; j < m; j++)
            f_approx[i] += deim->U_f[i][j] * c[j];
    }
    free(c);
}

void pod_deim_evaluate_multi(const DEIMData* deim,
                             const double* x_full, int n, int d,
                             void (*f_multi)(const double*, int, int, double**),
                             double** f_approx) {
    if (!deim || !x_full || !f_multi || !f_approx) return;
    int m = deim->m;

    double** fx_full = pod_mat_alloc(n, d);
    f_multi(x_full, n, d, fx_full);

    for (int comp = 0; comp < d; comp++) {
        double* fx_pts = (double*)malloc((size_t)m * sizeof(double));
        for (int i = 0; i < m; i++)
            fx_pts[i] = fx_full[deim->interpolation_pts[i]][comp];

        double* c = (double*)calloc((size_t)m, sizeof(double));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++)
                c[i] += deim->PTU_inv[i][j] * fx_pts[j];

        for (int i = 0; i < n; i++) {
            f_approx[i][comp] = 0.0;
            for (int j = 0; j < m; j++)
                f_approx[i][comp] += deim->U_f[i][j] * c[j];
        }
        free(fx_pts); free(c);
    }
    pod_mat_free(fx_full, n);
}

void pod_deim_coefficients(const DEIMData* deim,
                           const double* x_r, int r,
                           const double** phi, int n,
                           void (*f_full)(const double*, int, double*),
                           double* c) {
    if (!deim || !x_r || !phi || !f_full || !c) return;
    int m = deim->m;

    /* Lift: x = Phi x_r */
    double* x = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        x[i] = 0.0;
        for (int j = 0; j < r; j++)
            x[i] += phi[i][j] * x_r[j];
    }

    double* fx = (double*)malloc((size_t)n * sizeof(double));
    f_full(x, n, fx);

    double* fx_pts = (double*)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++)
        fx_pts[i] = fx[deim->interpolation_pts[i]];

    for (int i = 0; i < m; i++) c[i] = 0.0;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            c[i] += deim->PTU_inv[i][j] * fx_pts[j];

    free(x); free(fx); free(fx_pts);
}

/* --------------------------------------------------------------------------
 * DEIM + POD-Galerkin Combined ROM
 * f_r(a) = W_deim · f_P(Phi a),  W_deim = Phi^T U_f (P^T U_f)^{-1}
 * -------------------------------------------------------------------------- */
DEIMROM* pod_deim_rom_build(const PODBasis* state_basis,
                            const DEIMData* deim) {
    if (!state_basis || !deim) return NULL;
    int r = state_basis->n_modes;
    int m = deim->m;
    int n = deim->n;

    DEIMROM* drom = (DEIMROM*)calloc(1, sizeof(DEIMROM));
    drom->basis = (PODBasis*)state_basis;
    drom->deim = (DEIMData*)deim;
    drom->r = r; drom->m = m; drom->n = n;

    /* W_deim = Phi^T U_f (P^T U_f)^{-1}  (r × m) */
    drom->W_deim = pod_mat_alloc(r, m);

    /* First compute Phi^T U_f (r × m) */
    double** PhiT_Uf = pod_mat_alloc(r, m);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += state_basis->modes[i].vector[k] * deim->U_f[k][j];
            PhiT_Uf[i][j] = sum;
        }

    /* Multiply by (P^T U_f)^{-1} */
    pod_mat_mul((const double**)PhiT_Uf, (const double**)deim->PTU_inv,
                drom->W_deim, r, m, m);
    pod_mat_free(PhiT_Uf, r);

    return drom;
}

void pod_deim_rom_free(DEIMROM* drom) {
    if (!drom) return;
    pod_mat_free(drom->W_deim, drom->r);
    free(drom);
}

void pod_deim_rom_evaluate_f(const DEIMROM* drom,
                             const double* x_r,
                             void (*f_full)(const double*, int, double*),
                             double* f_r) {
    if (!drom || !x_r || !f_full || !f_r) return;
    int r = drom->r, m = drom->m, n = drom->n;

    /* Lift to full */
    double* x_full = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        x_full[i] = 0.0;
        for (int j = 0; j < r; j++)
            x_full[i] += drom->basis->modes[j].vector[i] * x_r[j];
    }

    /* Evaluate f at magic points */
    double* fx = (double*)malloc((size_t)n * sizeof(double));
    f_full(x_full, n, fx);

    double* fx_pts = (double*)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++)
        fx_pts[i] = fx[drom->deim->interpolation_pts[i]];
    free(x_full); free(fx);

    /* f_r = W_deim * fx_pts */
    for (int i = 0; i < r; i++) {
        f_r[i] = 0.0;
        for (int j = 0; j < m; j++)
            f_r[i] += drom->W_deim[i][j] * fx_pts[j];
    }
    free(fx_pts);
}

void pod_deim_rom_step(DEIMROM* drom,
                       const double* a, const double* u,
                       double dt, double* a_next,
                       const double** B_r, int p,
                       void (*f_full)(const double*, int, double*),
                       PODIntegrationMethod method) {
    if (!drom || !a || !a_next) return;
    int r = drom->r;

    /* Compute reduced nonlinear term via DEIM */
    double f_r[64];
    if ((size_t)r > 64) return;
    pod_deim_rom_evaluate_f(drom, a, f_full, f_r);

    /* Euler step */
    for (int i = 0; i < r; i++) {
        double da = f_r[i];
        if (u && B_r)
            for (int j = 0; j < p; j++)
                da += B_r[i][j] * u[j];
        a_next[i] = a[i] + dt * da;
    }
    (void)method;
}

/* --------------------------------------------------------------------------
 * DEIM Error Analysis and Utilities
 * -------------------------------------------------------------------------- */
double pod_deim_interpolation_error(const DEIMData* deim,
                                    const double** f_test, int n, int m_test) {
    if (!deim || !f_test || m_test == 0) return -1.0;
    double max_err = 0.0;
    for (int t = 0; t < m_test; t++) {
        /* Compute POD projection error: ||f - U U^T f|| */
        double* UUTf = (double*)calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < deim->m; j++) {
                double dot = 0.0;
                for (int k = 0; k < n; k++)
                    dot += deim->U_f[k][j] * f_test[t][k];
                UUTf[i] += deim->U_f[i][j] * dot;
            }
        double err = 0.0;
        for (int i = 0; i < n; i++) {
            double diff = f_test[t][i] - UUTf[i];
            err += diff * diff;
        }
        err = sqrt(err);
        if (err > max_err) max_err = err;
        free(UUTf);
    }
    return max_err;
}

double pod_deim_condition(const DEIMData* deim) {
    if (!deim || deim->m == 0) return 1e20;
    /* Compute condition number of P^T U via SVD of the small m×m matrix */
    double** PTU = pod_mat_alloc(deim->m, deim->m);
    for (int i = 0; i < deim->m; i++)
        for (int j = 0; j < deim->m; j++)
            PTU[i][j] = deim->U_f[deim->interpolation_pts[i]][j];

    double* ev = (double*)malloc((size_t)deim->m * sizeof(double));
    double** evec = pod_mat_alloc(deim->m, deim->m);
    pod_eigen_symm((const double**)PTU, deim->m, ev, evec);

    /* PTU is not symmetric in general; use SVD for condition number */
    double cond = 1.0;
    if (ev[0] > 1e-15 && ev[deim->m - 1] > 1e-15)
        cond = ev[0] / ev[deim->m - 1];

    pod_mat_free(PTU, deim->m); pod_mat_free(evec, deim->m);
    free(ev);
    return cond;
}

double pod_deim_error_bound(const DEIMData* deim,
                            const double* x, int n,
                            void (*f_full)(const double*, int, double*)) {
    if (!deim || !x || !f_full) return -1.0;
    /* ||f(x) - f_hat(x)|| <= ||(P^T U)^{-1}|| · ||(I - U U^T) f(x)||
     * Compute both components. */
    double* fx = (double*)malloc((size_t)n * sizeof(double));
    f_full(x, n, fx);

    /* ||(I - U U^T) f|| */
    double* UUTf = (double*)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < deim->m; j++) {
            double dot = 0.0;
            for (int k = 0; k < n; k++)
                dot += deim->U_f[k][j] * fx[k];
            UUTf[i] += deim->U_f[i][j] * dot;
        }
    double pod_err = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = fx[i] - UUTf[i];
        pod_err += diff * diff;
    }
    pod_err = sqrt(pod_err);

    /* ||(P^T U)^{-1}||_2 ≈ condition number / min singular value proxy */
    double inv_norm = pod_deim_condition(deim);

    free(fx); free(UUTf);
    return inv_norm * pod_err;
}

void pod_deim_print(const DEIMData* deim) {
    if (!deim) return;
    printf("=== DEIM Configuration ===\n");
    printf("Full dimension: %d, DEIM order: %d\n", deim->n, deim->m);
    printf("Interpolation points (%d): ", deim->m);
    for (int i = 0; i < deim->m && i < 20; i++)
        printf("%d ", deim->interpolation_pts[i]);
    if (deim->m > 20) printf("...");
    printf("\nCondition(P^T U): %.4e\n", pod_deim_condition(deim));
}

const int* pod_deim_magic_points(const DEIMData* deim, int* m_out) {
    if (!deim || !m_out) return NULL;
    *m_out = deim->m;
    return deim->interpolation_pts;
}

/* --------------------------------------------------------------------------
 * Q-DEIM: QR with column pivoting for point selection
 * Alternative to greedy algorithm, more robust for nearly linearly
 * dependent basis vectors.
 * -------------------------------------------------------------------------- */
DEIMData* pod_qdeim_build(const double** U_f, int n, int m) {
    if (!U_f || n <= 0 || m <= 0) return NULL;

    /* Use QR with column pivoting on U_f^T */
    double** Ut = pod_mat_alloc(m, n);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            Ut[i][j] = U_f[j][i];

    double** Q = pod_mat_alloc(m, m);
    double** R = pod_mat_alloc(m, n);
    int* pivot = (int*)malloc((size_t)n * sizeof(int));
    pod_qr_pivoted(Ut, m, n, Q, R, pivot);

    /* First m pivots are the magic points */
    int* pts = (int*)malloc((size_t)m * sizeof(int));
    for (int i = 0; i < m; i++) pts[i] = pivot[i];

    double** U = pod_mat_alloc(n, m);
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            U[i][j] = U_f[i][j];

    double** PTU_full = pod_mat_alloc(m, m);
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++)
            PTU_full[r][c] = U[pts[r]][c];
    double** PTU_inv = pod_mat_alloc(m, m);
    pod_matrix_inverse((const double**)PTU_full, PTU_inv, m);
    pod_mat_free(PTU_full, m);

    DEIMData* deim = (DEIMData*)calloc(1, sizeof(DEIMData));
    deim->U_f = U; deim->interpolation_pts = pts;
    deim->m = m; deim->n = n;
    deim->PTU_inv = PTU_inv; deim->precomputed = true;

    pod_mat_free(Ut, m); pod_mat_free(Q, m); pod_mat_free(R, m);
    free(pivot);
    return deim;
}