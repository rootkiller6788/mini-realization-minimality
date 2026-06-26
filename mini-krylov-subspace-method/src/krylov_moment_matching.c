#include "krylov_moment_matching.h"
#include "krylov_arnoldi.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * Krylov-based moment matching for model order reduction
 * Reference: Grimme (1997), Antoulas (2005), Freund (2000)
 */

int ksp_compute_moments(const ksp_realization_t *sys,
                         const ksp_moment_spec_t *spec)
{
    /* Compute moments m_k = C (sigma I - A)^{-(k+1)} B
     * via successive linear system solves.
     */
    if (!sys || !spec || !sys->A.data || !sys->B.data || !sys->C.data)
        return -1;
    if (!spec->moments || spec->order == 0) return -1;

    size_t n = sys->n;
    size_t m_in = sys->m;
    size_t p_out = sys->p;

    /* Build (sigma I - A) */
    ksp_matrix_t As = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++)
            As.data[i + j * n] = -sys->A.data[i + j * n];
        As.data[j + j * n] += spec->sigma;
    }

    /* P = As^{-1} B (n x m) */
    ksp_matrix_t P = ksp_matrix_alloc(n, m_in);

    /* For each column of B, solve As * P(:,col) = B(:,col) */
    for (size_t col = 0; col < m_in; col++) {
        ksp_matrix_t M = ksp_matrix_copy(&As);
        ksp_vector_t rhs = ksp_vector_alloc(n);
        for (size_t i = 0; i < n; i++)
            rhs.data[i] = sys->B.data[i + col * n];

        /* Gaussian elimination */
        for (size_t k = 0; k < n; k++) {
            size_t pv = k; double mv = fabs(M.data[k + k * n]);
            for (size_t i = k + 1; i < n; i++) {
                double v = fabs(M.data[i + k * n]);
                if (v > mv) { mv = v; pv = i; }
            }
            if (mv < 1e-15) { ksp_matrix_free(&M); ksp_vector_free(&rhs); ksp_matrix_free(&As); ksp_matrix_free(&P); return -2; }
            if (pv != k) {
                for (size_t jj = 0; jj < n; jj++) {
                    double t = M.data[k + jj * n]; M.data[k + jj * n] = M.data[pv + jj * n]; M.data[pv + jj * n] = t;
                }
                double t = rhs.data[k]; rhs.data[k] = rhs.data[pv]; rhs.data[pv] = t;
            }
            for (size_t i = k + 1; i < n; i++) {
                double f = M.data[i + k * n] / M.data[k + k * n];
                rhs.data[i] -= f * rhs.data[k];
                for (size_t jj = k; jj < n; jj++) M.data[i + jj * n] -= f * M.data[k + jj * n];
            }
        }
        for (size_t k = n; k > 0; k--) {
            size_t i = k - 1; double s = rhs.data[i];
            for (size_t jj = i + 1; jj < n; jj++) s -= M.data[i + jj * n] * rhs.data[jj];
            rhs.data[i] = s / M.data[i + i * n];
        }
        for (size_t i = 0; i < n; i++) P.data[i + col * n] = rhs.data[i];
        ksp_matrix_free(&M); ksp_vector_free(&rhs);
    }

    /* Compute moments: m_k = C * P, then P = As^{-1} * P for next moment */
    for (size_t k = 0; k < spec->order; k++) {
        /* m_k = C * P (p x m) -> store as scalar for SISO */
        double moment = 0.0;
        for (size_t col = 0; col < m_in; col++)
            for (size_t i = 0; i < p_out; i++)
                for (size_t r = 0; r < n; r++)
                    moment += sys->C.data[i + r * p_out] * P.data[r + col * n];
        spec->moments[k] = moment;

        /* P = As^{-1} * P for next moment */
        if (k + 1 < spec->order) {
            ksp_matrix_t P_next = ksp_matrix_alloc(n, m_in);
            for (size_t col = 0; col < m_in; col++) {
                ksp_matrix_t M = ksp_matrix_copy(&As);
                ksp_vector_t rhs = ksp_vector_alloc(n);
                for (size_t i = 0; i < n; i++) rhs.data[i] = P.data[i + col * n];
                for (size_t kk = 0; kk < n; kk++) {
                    size_t pv = kk; double mv = fabs(M.data[kk + kk * n]);
                    for (size_t i = kk + 1; i < n; i++) { double v = fabs(M.data[i + kk * n]); if (v > mv) { mv = v; pv = i; } }
                    if (mv < 1e-15) { ksp_matrix_free(&M); ksp_vector_free(&rhs); ksp_matrix_free(&P_next); ksp_matrix_free(&As); ksp_matrix_free(&P); return -2; }
                    if (pv != kk) { for (size_t jj = 0; jj < n; jj++) { double t = M.data[kk + jj * n]; M.data[kk + jj * n] = M.data[pv + jj * n]; M.data[pv + jj * n] = t; } double t = rhs.data[kk]; rhs.data[kk] = rhs.data[pv]; rhs.data[pv] = t; }
                    for (size_t i = kk + 1; i < n; i++) { double f = M.data[i + kk * n] / M.data[kk + kk * n]; rhs.data[i] -= f * rhs.data[kk]; for (size_t jj = kk; jj < n; jj++) M.data[i + jj * n] -= f * M.data[kk + jj * n]; }
                }
                for (size_t kk = n; kk > 0; kk--) { size_t i = kk - 1; double s = rhs.data[i]; for (size_t jj = i + 1; jj < n; jj++) s -= M.data[i + jj * n] * rhs.data[jj]; rhs.data[i] = s / M.data[i + i * n]; }
                for (size_t i = 0; i < n; i++) P_next.data[i + col * n] = rhs.data[i];
                ksp_matrix_free(&M); ksp_vector_free(&rhs);
            }
            ksp_matrix_free(&P);
            P = P_next;
        }
    }

    ksp_matrix_free(&As);
    ksp_matrix_free(&P);
    return 0;
}

int ksp_build_moment_subspace(const ksp_realization_t *sys,
                               double sigma, size_t q,
                               ksp_matrix_t *V)
{
    /* Build V = K_q((sigma I - A)^{-1}, (sigma I - A)^{-1} B)
     *
     * This is the input Krylov subspace for moment matching.
     * Algorithm: Arnoldi on (sigma I - A)^{-1} with starting vector
     *            (sigma I - A)^{-1} B first column.
     */
    if (!sys || !V || !sys->A.data) return -1;
    size_t n = sys->n;
    if (q == 0 || n == 0) return -1;

    /* Build inverse matrix (sigma I - A)^{-1} explicitly for small n */
    ksp_matrix_t As = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++)
            As.data[i + j * n] = -sys->A.data[i + j * n];
        As.data[j + j * n] += sigma;
    }

    /* Compute Ainv * B first column as starting vector */
    ksp_vector_t rhs = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) rhs.data[i] = sys->B.data[i];
    /* Simple Gaussian solve for rhs */
    ksp_matrix_t M = ksp_matrix_copy(&As);
    for (size_t k = 0; k < n; k++) {
        size_t pv = k; double mv = fabs(M.data[k + k * n]);
        for (size_t i = k + 1; i < n; i++) { double v = fabs(M.data[i + k * n]); if (v > mv) { mv = v; pv = i; } }
        if (mv < 1e-15) break;
        if (pv != k) { for (size_t jj = 0; jj < n; jj++) { double t = M.data[k + jj * n]; M.data[k + jj * n] = M.data[pv + jj * n]; M.data[pv + jj * n] = t; } double t = rhs.data[k]; rhs.data[k] = rhs.data[pv]; rhs.data[pv] = t; }
        for (size_t i = k + 1; i < n; i++) { double f = M.data[i + k * n] / M.data[k + k * n]; rhs.data[i] -= f * rhs.data[k]; for (size_t jj = k; jj < n; jj++) M.data[i + jj * n] -= f * M.data[k + jj * n]; }
    }
    for (size_t k = n; k > 0; k--) { size_t i = k - 1; double s = rhs.data[i]; for (size_t jj = i + 1; jj < n; jj++) s -= M.data[i + jj * n] * rhs.data[jj]; rhs.data[i] = s / M.data[i + i * n]; }
    ksp_matrix_free(&M);

    /* Compute Krylov basis using Arnoldi with matrix Ainv explicitly */
    /* For small n, compute Ainv explicitly and use standard Arnoldi */
    ksp_matrix_t Ainv = ksp_matrix_copy(&As);
    /* Gauss-Jordan to invert (brief, direct approach) */
    ksp_matrix_t I_mat = ksp_matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) I_mat.data[i + i * n] = 1.0;
    /* Augmented solve: for each column, solve As * x = e_i */
    for (size_t col = 0; col < n; col++) {
        ksp_matrix_t M2 = ksp_matrix_copy(&As);
        ksp_vector_t e = ksp_vector_alloc(n);
        e.data[col] = 1.0;
        for (size_t k = 0; k < n; k++) {
            size_t pv = k; double mv = fabs(M2.data[k + k * n]);
            for (size_t i = k + 1; i < n; i++) { double v = fabs(M2.data[i + k * n]); if (v > mv) { mv = v; pv = i; } }
            if (pv != k) { for (size_t jj = 0; jj < n; jj++) { double t = M2.data[k + jj * n]; M2.data[k + jj * n] = M2.data[pv + jj * n]; M2.data[pv + jj * n] = t; } double t = e.data[k]; e.data[k] = e.data[pv]; e.data[pv] = t; }
            for (size_t i = k + 1; i < n; i++) { double f = M2.data[i + k * n] / M2.data[k + k * n]; e.data[i] -= f * e.data[k]; for (size_t jj = k; jj < n; jj++) M2.data[i + jj * n] -= f * M2.data[k + jj * n]; }
        }
        for (size_t k = n; k > 0; k--) { size_t i = k - 1; double s = e.data[i]; for (size_t jj = i + 1; jj < n; jj++) s -= M2.data[i + jj * n] * e.data[jj]; e.data[i] = s / M2.data[i + i * n]; }
        for (size_t i = 0; i < n; i++) Ainv.data[i + col * n] = e.data[i];
        ksp_matrix_free(&M2); ksp_vector_free(&e);
    }
    ksp_matrix_free(&I_mat);

    /* Standard Arnoldi on Ainv with starting vector rhs */
    ksp_krylov_basis_t K_basis;
    ksp_arnoldi_mgs(&Ainv, &rhs, q, &K_basis);

    *V = K_basis.V; /* Transfer ownership */
    K_basis.V.owns_data = 0; /* Prevent double-free */
    ksp_krylov_basis_free(&K_basis);
    ksp_matrix_free(&As);
    ksp_matrix_free(&Ainv);
    ksp_vector_free(&rhs);

    return 0;
}

int ksp_one_sided_reduction(const ksp_realization_t *sys,
                             const ksp_matrix_t *V,
                             ksp_rom_t *rom)
{
    /* Ar = V^T A V, Br = V^T B, Cr = C V */
    if (!sys || !V || !rom || !sys->A.data || !V->data) return -1;
    size_t n = sys->n, r = V->n;

    /* Ar = V^T * A * V */
    ksp_matrix_t AV = ksp_matrix_alloc(n, r);
    ksp_matmul(&sys->A, V, &AV);
    rom->Ar = ksp_matrix_alloc(r, r);
    ksp_matmul_at_b(V, &AV, &rom->Ar);
    ksp_matrix_free(&AV);

    /* Br = V^T * B */
    rom->Br = ksp_matrix_alloc(r, sys->m);
    ksp_matmul_at_b(V, &sys->B, &rom->Br);

    /* Cr = C * V */
    rom->Cr = ksp_matrix_alloc(sys->p, r);
    ksp_matmul(&sys->C, V, &rom->Cr);

    rom->r = r; rom->m = sys->m; rom->p = sys->p;
    return 0;
}

int ksp_two_sided_reduction(const ksp_realization_t *sys,
                             const ksp_matrix_t *V,
                             const ksp_matrix_t *W,
                             ksp_rom_t *rom)
{
    /* Ar = W^T A V, Br = W^T B, Cr = C V */
    if (!sys || !V || !W || !rom) return -1;
    size_t n = sys->n, r = V->n;

    ksp_matrix_t AV = ksp_matrix_alloc(n, r);
    ksp_matmul(&sys->A, V, &AV);
    rom->Ar = ksp_matrix_alloc(r, r);
    ksp_matmul_at_b(W, &AV, &rom->Ar);
    ksp_matrix_free(&AV);

    rom->Br = ksp_matrix_alloc(r, sys->m);
    ksp_matmul_at_b(W, &sys->B, &rom->Br);

    rom->Cr = ksp_matrix_alloc(sys->p, r);
    ksp_matmul(&sys->C, V, &rom->Cr);

    rom->r = r; rom->m = sys->m; rom->p = sys->p;
    return 0;
}

int ksp_model_error_freq(const ksp_realization_t *sys,
                          const ksp_rom_t *rom,
                          const double *freqs, size_t nfreqs,
                          double *err)
{
    /* Compute |H(jw) - H_r(jw)| at each frequency point
     * For simplicity, use a real frequency sweep approximation. */
    if (!sys || !rom || !freqs || !err) return -1;

    for (size_t i = 0; i < nfreqs; i++) {
        double w = freqs[i];
        double H_orig = ksp_transfer_function_eval(sys, 0.0, w);
        /* H_r evaluated at jw */
        ksp_realization_t rom_full;
        rom_full.A = rom->Ar; rom_full.B = rom->Br; rom_full.C = rom->Cr;
        rom_full.n = rom->r; rom_full.m = rom->m; rom_full.p = rom->p;
        double H_red = ksp_transfer_function_eval(&rom_full, 0.0, w);
        err[i] = fabs(H_orig - H_red);
    }
    return 0;
}

ksp_realization_t ksp_test_realization(size_t n, size_t m_in, size_t p_out)
{
    /* Creates a simple controllable/observable system:
     * A = companion matrix with eigenvalues at -1, -2, ...
     * B = [1, 0, ..., 0]^T
     * C = [1, 0, ..., 0]
     */
    ksp_realization_t sys;
    sys.n = n; sys.m = m_in; sys.p = p_out;
    sys.A = ksp_matrix_alloc(n, n);
    sys.B = ksp_matrix_alloc(n, m_in);
    sys.C = ksp_matrix_alloc(p_out, n);

    /* A: upper Hessenberg with negatives on diagonal */
    for (size_t j = 0; j < n; j++) {
        sys.A.data[j + j * n] = -(double)(j + 1);
        if (j + 1 < n) sys.A.data[(j + 1) + j * n] = 1.0;
    }

    /* B: first column is e1 */
    sys.B.data[0] = 1.0;
    for (size_t col = 1; col < m_in; col++)
        sys.B.data[col] = 0.5;

    /* C: first row is e1^T */
    sys.C.data[0] = 1.0;
    for (size_t row = 1; row < p_out; row++)
        sys.C.data[row * n] = 0.5;

    return sys;
}

void ksp_rom_free(ksp_rom_t *rom)
{
    if (!rom) return;
    ksp_matrix_free(&rom->Ar);
    ksp_matrix_free(&rom->Br);
    ksp_matrix_free(&rom->Cr);
    rom->r = 0; rom->m = 0; rom->p = 0;
}

void ksp_realization_free(ksp_realization_t *sys)
{
    if (!sys) return;
    ksp_matrix_free(&sys->A);
    ksp_matrix_free(&sys->B);
    ksp_matrix_free(&sys->C);
    sys->n = 0; sys->m = 0; sys->p = 0;
}
