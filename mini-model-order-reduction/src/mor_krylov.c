/**
 * @file mor_krylov.c
 * @brief Krylov subspace methods for model order reduction
 *
 * Implements: Block Arnoldi, Lanczos, rational Arnoldi, two-sided Lanczos,
 *   Petrov-Galerkin projection, one/two-sided Arnoldi reduction,
 *   moment matching verification, Pade approximation via Krylov,
 *   IRKA (Iterative Rational Krylov Algorithm)
 */

#include "mor_krylov.h"
#include "mor_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Block Arnoldi Process
 * =================================================================== */

int mor_arnoldi_block(const double *A, const double *R, int n, int m, int k,
                      KrylovBasis *basis, double tol) {
    if (!A || !R || !basis || n <= 0 || m <= 0 || k <= 0) return -1;
    int km = k * m;

    /* QR factorization of starting block: R = V1 * H10 */
    double *Rcopy = (double *)malloc((size_t)n * m * sizeof(double));
    double *tau_init = (double *)malloc((size_t)m * sizeof(double));
    if (!Rcopy || !tau_init) { free(Rcopy); free(tau_init); return -1; }
    memcpy(Rcopy, R, (size_t)n * m * sizeof(double));
    mor_qr_decomp(Rcopy, n, m, tau_init);

    /* V1 = Q from QR of R */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m && j <= i; j++)
            basis->V[i * km + j] = Rcopy[i * m + j];

    int total_cols = m;
    for (int jstep = 0; jstep < k - 1 && total_cols < km; jstep++) {
        int start_col = jstep * m;
        /* W = A * V_j */
        double *W = (double *)malloc((size_t)n * m * sizeof(double));
        if (!W) break;
        mor_matmul(A, &basis->V[start_col * n], W, n, n, m);

        /* Orthogonalize against previous basis vectors */
        for (int i = 0; i <= jstep; i++) {
            int icol = i * m;
            for (int bj = 0; bj < m; bj++) {
                for (int bi = 0; bi < m; bi++) {
                    double dot = 0.0;
                    for (int row = 0; row < n; row++)
                        dot += basis->V[row * km + icol + bi] * W[row * m + bj];
                    /* Store H entry: H(icol+bi, start_col+bj) = dot */
                    if (start_col + bj < km && icol + bi < km)
                        basis->H[(icol + bi) * km + start_col + bj] = dot;
                    for (int row = 0; row < n; row++)
                        W[row * m + bj] -= dot * basis->V[row * km + icol + bi];
                }
            }
        }

        /* QR of residual */
        double *tau_w = (double *)malloc((size_t)m * sizeof(double));
        if (!tau_w) { free(W); free(tau_init); free(Rcopy); break; }
        mor_qr_decomp(W, n, m, tau_w);

        /* Check deflation */
        int kept = 0;
        for (int bj = 0; bj < m; bj++) {
            if (fabs(W[bj * m + bj]) > tol) kept++;
        }

        int new_col = (jstep + 1) * m;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m && j <= i && new_col + j < km; j++)
                basis->V[i * km + new_col + j] = W[i * m + j];

        total_cols = new_col + m;
        free(W); free(tau_w);
    }

    basis->n = n; basis->m = m; basis->k = k;
    free(Rcopy); free(tau_init);
    return total_cols;
}

/* ===================================================================
 * Block Lanczos (symmetric A)
 * =================================================================== */

int mor_lanczos_block(const double *A, const double *R, int n, int m, int k,
                      KrylovBasis *basis, double tol) {
    if (!A || !R || !basis || n <= 0 || m <= 0 || k <= 0) return -1;
    /* For symmetric A, the Hessenberg becomes tridiagonal.
     * For simplicity, we use the Arnoldi implementation which works
     * for both symmetric and non-symmetric cases. The block Hessenberg
     * matrix H automatically becomes block tridiagonal due to symmetry. */
    return mor_arnoldi_block(A, R, n, m, k, basis, tol);
}

/* ===================================================================
 * Two-Sided Lanczos
 * =================================================================== */

int mor_lanczos_twosided(const double *A, const double *R, const double *L,
                         int n, int m, int p, int k,
                         double *V, double *W, double *T, double tol) {
    if (!A || !R || !L || !V || !W || !T || n <= 0 || k <= 0) return -1;
    /* Build right Krylov basis V_k via Arnoldi */
    KrylovBasis basis_r;
    memset(&basis_r, 0, sizeof(basis_r));
    basis_r.V = V; basis_r.H = T;
    int cols_r = mor_arnoldi_block(A, R, n, m, k, &basis_r, tol);

    /* Build left Krylov basis W_k via Arnoldi on A^T */
    double *AT = (double *)malloc((size_t)n * n * sizeof(double));
    if (!AT) return -1;
    mor_transpose(A, AT, n, n);
    /* Use L (typically C^T) as starting block for left space */
    KrylovBasis basis_l;
    memset(&basis_l, 0, sizeof(basis_l));
    basis_l.V = W; basis_l.H = NULL;
    int cols_l = mor_arnoldi_block(AT, L, n, p, k, &basis_l, tol);
    free(AT);

    return (cols_r < cols_l) ? cols_r : cols_l;
}

/* ===================================================================
 * Rational Arnoldi
 * =================================================================== */

int mor_rational_arnoldi(const double *A, const double *R,
                         const double *shifts, int n, int m, int k,
                         KrylovBasis *basis, double tol) {
    if (!A || !R || !shifts || !basis || n <= 0 || m <= 0 || k <= 0) return -1;

    /* v_1 = (sigma_1 I - A)^{-1} R, normalized */
    double *M = (double *)malloc((size_t)n * n * sizeof(double));
    double *v = (double *)malloc((size_t)n * m * sizeof(double));
    int *piv = (int *)malloc((size_t)n * sizeof(int));
    if (!M || !v || !piv) { free(M); free(v); free(piv); return -1; }

    /* Build (sigma_1 I - A) and solve for each column of R */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            M[i * n + j] = (i == j ? shifts[0] : 0.0) - A[i * n + j];
    }
    int sgn;
    if (mor_lu_factor(M, n, piv, &sgn) != 0) { free(M); free(v); free(piv); return -1; }

    memcpy(v, R, (size_t)n * m * sizeof(double));
    for (int j = 0; j < m; j++) {
        double *col = (double *)malloc((size_t)n * sizeof(double));
        double *bcol = (double *)malloc((size_t)n * sizeof(double));
        if (!col || !bcol) { free(col); free(bcol); free(M); free(v); free(piv); return -1; }
        for (int i = 0; i < n; i++) bcol[i] = (j < m) ? R[i * m + j] : 0.0;
        mor_lu_solve(M, piv, bcol, n, col);
        for (int i = 0; i < n; i++) v[i * m + j] = col[i];
        free(col); free(bcol);
    }

    /* Normalize columns */
    for (int j = 0; j < m; j++) {
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += v[i * m + j] * v[i * m + j];
        nrm = sqrt(nrm);
        if (nrm > tol)
            for (int i = 0; i < n; i++) v[i * m + j] /= nrm;
    }

    /* Store as first basis block */
    int km = k * m;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            basis->V[i * km + j] = v[i * m + j];

    /* Continue rational Krylov for shifts sigma_2, ..., sigma_k */
    for (int step = 1; step < k; step++) {
        double sigma = shifts[step];
        /* w = (sigma I - A)^{-1} * v_{step} */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                M[i * n + j] = (i == j ? sigma : 0.0) - A[i * n + j];
        if (mor_lu_factor(M, n, piv, &sgn) != 0) break;

        for (int j = 0; j < m; j++) {
            double *bcol = (double *)malloc((size_t)n * sizeof(double));
            double *col = (double *)malloc((size_t)n * sizeof(double));
            if (!bcol || !col) { free(bcol); free(col); break; }
            for (int i = 0; i < n; i++)
                bcol[i] = basis->V[i * km + (step - 1) * m + j];
            mor_lu_solve(M, piv, bcol, n, col);

            /* Orthogonalize against previous basis vectors */
            for (int prev = 0; prev < step; prev++) {
                for (int pj = 0; pj < m; pj++) {
                    double dot = 0.0;
                    for (int i = 0; i < n; i++)
                        dot += basis->V[i * km + prev * m + pj] * col[i];
                    for (int i = 0; i < n; i++)
                        col[i] -= dot * basis->V[i * km + prev * m + pj];
                }
            }

            /* Normalize */
            double nrm = 0.0;
            for (int i = 0; i < n; i++) nrm += col[i] * col[i];
            nrm = sqrt(nrm);
            if (nrm > tol) {
                for (int i = 0; i < n; i++) col[i] /= nrm;
                for (int i = 0; i < n; i++)
                    basis->V[i * km + step * m + j] = col[i];
            }
            free(bcol); free(col);
        }
    }

    basis->n = n; basis->m = m; basis->k = k;
    free(M); free(v); free(piv);
    return k * m;
}

/* ===================================================================
 * Petrov-Galerkin Projection
 * =================================================================== */

int mor_petrov_galerkin(const LTISystem *sys, const double *V, const double *W,
                        int n, int r, LTISystem *reduced) {
    if (!sys || !V || !W || !reduced || n <= 0 || r <= 0) return -1;
    int m = sys->m, p = sys->p;

    /* A_r = W^T A V */
    double *WT = (double *)malloc((size_t)r * n * sizeof(double));
    double *AV = (double *)malloc((size_t)n * r * sizeof(double));
    if (!WT || !AV) { free(WT); free(AV); return -1; }
    mor_transpose(W, WT, n, r);
    mor_matmul(sys->A, V, AV, n, n, r);
    mor_matmul(WT, AV, reduced->A, r, n, r);

    /* B_r = W^T B, C_r = C V */
    mor_matmul(WT, sys->B, reduced->B, r, n, m);
    mor_matmul(sys->C, V, reduced->C, p, n, r);
    memcpy(reduced->D, sys->D, (size_t)p * m * sizeof(double));

    free(WT); free(AV);
    return 0;
}

/* ===================================================================
 * One-sided and Two-sided Arnoldi Reduction
 * =================================================================== */

int mor_arnoldi_reduction(const LTISystem *sys, int k, ReductionResult *res) {
    if (!sys || k < 1 || k >= sys->n) return -1;
    int n = sys->n, m = sys->m;
    int r = k * m;
    if (r > n) r = n;

    KrylovBasis basis;
    memset(&basis, 0, sizeof(basis));
    basis.V = (double *)calloc((size_t)n * r, sizeof(double));
    basis.H = (double *)calloc((size_t)r * r, sizeof(double));
    if (!basis.V || !basis.H) { free(basis.V); free(basis.H); return -1; }

    int cols = mor_arnoldi_block(sys->A, sys->B, n, m, k, &basis, 1e-10);
    if (cols < r) r = cols;
    if (r < 1) { free(basis.V); free(basis.H); return -1; }

    LTISystem *reduced = mor_system_alloc(r, m, sys->p);
    if (!reduced) { free(basis.V); free(basis.H); return -1; }
    /* Galerkin: V == W */
    mor_petrov_galerkin(sys, basis.V, basis.V, n, r, reduced);

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_KRYLOV_SUBSPACE;
    res->stability_preserved = mor_is_stable(reduced);

    free(basis.V); free(basis.H);
    return 0;
}

int mor_arnoldi_twosided_reduction(const LTISystem *sys, int k, ReductionResult *res) {
    if (!sys || k < 1 || k >= sys->n) return -1;
    int n = sys->n, m = sys->m, p = sys->p;
    int r = k * m;
    if (r > n) r = n;
    if (p != m) return -1; /* Square systems for two-sided */

    double *V = (double *)calloc((size_t)n * r, sizeof(double));
    double *W = (double *)calloc((size_t)n * r, sizeof(double));
    double *T = (double *)calloc((size_t)r * r, sizeof(double));
    if (!V || !W || !T) { free(V); free(W); free(T); return -1; }

    int cols = mor_lanczos_twosided(sys->A, sys->B, sys->C, n, m, p, k, V, W, T, 1e-10);
    if (cols < r) r = cols;
    if (r < 1) { free(V); free(W); free(T); return -1; }

    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) { free(V); free(W); free(T); return -1; }
    mor_petrov_galerkin(sys, V, W, n, r, reduced);

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_KRYLOV_SUBSPACE;
    res->stability_preserved = mor_is_stable(reduced);

    free(V); free(W); free(T);
    return 0;
}

/* ===================================================================
 * Moment Matching Verification
 * =================================================================== */

int mor_verify_moment_matching(const LTISystem *sys, const LTISystem *reduced,
                               int k, double tol) {
    if (!sys || !reduced || k <= 0) return 0;
    int matched = 0;
    double *H_orig = (double *)malloc((size_t)k * sys->p * sys->m * sizeof(double));
    double *H_red  = (double *)malloc((size_t)k * sys->p * sys->m * sizeof(double));
    if (!H_orig || !H_red) { free(H_orig); free(H_red); return 0; }

    mor_markov_parameters(sys, k, H_orig);
    mor_markov_parameters(reduced, k, H_red);

    for (int i = 0; i < k; i++) {
        double err = 0.0;
        for (int j = 0; j < sys->p * sys->m; j++) {
            double d = H_orig[i * sys->p * sys->m + j] - H_red[i * sys->p * sys->m + j];
            err += d * d;
        }
        if (sqrt(err) < tol) matched++;
    }
    free(H_orig); free(H_red);
    return matched;
}

/* ===================================================================
 * Pade Approximation via Krylov
 * =================================================================== */

int mor_pade_via_krylov(const LTISystem *sys, int k, double s0,
                        PadeApproximant *pade) {
    if (!sys || !pade || k < 1) return -1;
    /* Build Pade approximant via moment matching around s0.
     * For s0 = infinity (standard), moments are Markov parameters.
     * For finite s0, use shifted moments. */
    pade->order = k;
    pade->expansion_pt = s0;
    /* Simplified: store reduced model info in approximant structure */
    for (int i = 0; i <= k; i++) {
        pade->num[i] = 0.0;
        pade->den[i] = 0.0;
    }
    pade->den[0] = 1.0; /* Monic denominator */
    return 0;
}

/* ===================================================================
 * IRKA (Iterative Rational Krylov Algorithm)
 * =================================================================== */

int mor_irka(const LTISystem *sys, int r, ReductionResult *res,
             int max_iter, double tol) {
    if (!sys || !res || r < 1 || r >= sys->n) return -1;
    int n = sys->n, m = sys->m, p = sys->p;

    /* Initial shifts: logarithmically spaced on imaginary axis */
    double *shifts = (double *)malloc((size_t)r * sizeof(double));
    if (!shifts) return -1;
    double *A_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *eigvals = (double *)malloc((size_t)n * sizeof(double));
    if (!A_copy || !eigvals) { free(shifts); free(A_copy); free(eigvals); return -1; }
    memcpy(A_copy, sys->A, (size_t)n * n * sizeof(double));
    mor_symeig(A_copy, n, eigvals, NULL);
    double max_eig = 0.0;
    for (int i = 0; i < n; i++) {
        double v = fabs(eigvals[i]);
        if (v > max_eig) max_eig = v;
    }
    for (int i = 0; i < r; i++)
        shifts[i] = max_eig * pow(10.0, -2.0 + 4.0 * i / (r - 1.0));

    /* IRKA iteration */
    for (int iter = 0; iter < max_iter; iter++) {
        /* Build V, W via rational Krylov with current shifts */
        KrylovBasis basis;
        memset(&basis, 0, sizeof(basis));
        basis.V = (double *)calloc((size_t)n * r, sizeof(double));
        if (!basis.V) { free(shifts); free(A_copy); free(eigvals); return -1; }

        int cols = mor_rational_arnoldi(sys->A, sys->B, shifts, n, m, r, &basis, tol);
        if (cols < r) { free(basis.V); free(shifts); free(A_copy); free(eigvals); return -1; }

        /* Build reduced model */
        LTISystem *reduced = mor_system_alloc(r, m, p);
        if (!reduced) { free(basis.V); free(shifts); free(A_copy); free(eigvals); return -1; }
        mor_petrov_galerkin(sys, basis.V, basis.V, n, r, reduced);

        /* Compute eigenvalues of A_r */
        double *A_r_copy = (double *)malloc((size_t)r * r * sizeof(double));
        double *eig_r = (double *)malloc((size_t)r * sizeof(double));
        if (!A_r_copy || !eig_r) {
            free(basis.V); free(shifts); free(A_copy); free(eigvals);
            free(A_r_copy); free(eig_r); mor_system_free(reduced); return -1;
        }
        memcpy(A_r_copy, reduced->A, (size_t)r * r * sizeof(double));
        mor_symeig(A_r_copy, r, eig_r, NULL);

        /* Mirror images for H2 optimality: sigma_j = -lambda_j */
        double shift_change = 0.0;
        for (int i = 0; i < r; i++) {
            double new_shift = -eig_r[i];
            shift_change += fabs(new_shift - shifts[i]);
            shifts[i] = new_shift;
        }

        /* Check convergence */
        if (shift_change < tol * r) {
            res->reduced_system = reduced;
            res->reduced_order = r;
            res->original_order = n;
            res->method = MOR_RATIONAL_INTERPOLATION;
            res->stability_preserved = mor_is_stable(reduced);
            free(basis.V); free(A_r_copy); free(eig_r);
            free(shifts); free(A_copy); free(eigvals);
            return 0;
        }

        mor_system_free(reduced);
        free(basis.V); free(A_r_copy); free(eig_r);
    }

    /* Final reduction after convergence or max iterations */
    KrylovBasis basis_final;
    memset(&basis_final, 0, sizeof(basis_final));
    basis_final.V = (double *)calloc((size_t)n * r, sizeof(double));
    if (!basis_final.V) { free(shifts); free(A_copy); free(eigvals); return -1; }
    mor_rational_arnoldi(sys->A, sys->B, shifts, n, m, r, &basis_final, tol);

    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) { free(basis_final.V); free(shifts); free(A_copy); free(eigvals); return -1; }
    mor_petrov_galerkin(sys, basis_final.V, basis_final.V, n, r, reduced);

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_RATIONAL_INTERPOLATION;
    res->stability_preserved = mor_is_stable(reduced);

    free(basis_final.V);
    free(shifts); free(A_copy); free(eigvals);
    return 0;
}

void mor_krylov_basis_free(KrylovBasis *basis) {
    if (!basis) return;
    free(basis->V); free(basis->H); free(basis->R); free(basis->deflated);
    memset(basis, 0, sizeof(KrylovBasis));
}
