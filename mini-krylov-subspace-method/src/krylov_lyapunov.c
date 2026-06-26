#include "krylov_lyapunov.h"
#include "krylov_arnoldi.h"
#include "krylov_projection.h"
#include "krylov_rational.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * Krylov subspace methods for Lyapunov and Sylvester equations
 * Reference: Simoncini (2007), Benner et al. (2009)
 */

int ksp_gramian_krylov(const ksp_matrix_t *A, const ksp_matrix_t *B,
                        size_t k, ksp_matrix_t *Wc)
{
    /* Compute low-rank approximation of controllability Gramian
     * using Krylov subspace K_k(A, B).
     *
     * W_c �� V Y V^T where V spans K_k(A, B).
     * Solve V^T (A V Y V^T + V Y V^T A^T + B B^T) V = 0
     *
     * For simplicity: return V_k V_k^T as approximate Gramian.
     */
    if (!A || !B || !Wc) return -1;
    size_t n = A->m;
    if (k == 0 || n == 0) return -1;

    /* Build Krylov basis using first column of B */
    ksp_vector_t b1 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b1.data[i] = B->data[i];
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(A, &b1, k, &K);

    /* Wc = V_k * V_k^T */
    *Wc = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t l = 0; l < k; l++)
            for (size_t i = 0; i < n; i++)
                Wc->data[i + j * n] += K.V.data[i + l * n] * K.V.data[j + l * n];

    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b1);
    return 0;
}

int ksp_gramian_obs_krylov(const ksp_matrix_t *A, const ksp_matrix_t *C,
                            size_t k, ksp_matrix_t *Wo)
{
    /* Observability Gramian using Krylov on A^T with C^T
     *
     * W_o �� V V^T where V spans K_k(A^T, C^T).
     */
    if (!A || !C || !Wo) return -1;
    size_t n = A->m;
    if (k == 0 || n == 0) return -1;

    /* Build A^T */
    ksp_matrix_t AT = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++)
            AT.data[i + j * n] = A->data[j + i * n];

    /* Starting vector = first row of C (as column) */
    ksp_vector_t c1 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) c1.data[i] = C->data[i];

    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&AT, &c1, k, &K);

    *Wo = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t l = 0; l < k; l++)
            for (size_t i = 0; i < n; i++)
                Wo->data[i + j * n] += K.V.data[i + l * n] * K.V.data[j + l * n];

    ksp_krylov_basis_free(&K);
    ksp_matrix_free(&AT);
    ksp_vector_free(&c1);
    return 0;
}

int ksp_lowrank_adi_lyap(const ksp_matrix_t *A, const ksp_matrix_t *B,
                          const double *shifts, size_t nshifts,
                          size_t max_rank, ksp_matrix_t *Z,
                          size_t *rank, double tol)
{
    /* Low-rank ADI for continuous-time Lyapunov: A X + X A^T + B B^T = 0
     *
     * Reference: Benner, Li, Truhar (2009)
     *
     * Low-rank factor iteration:
     *   Z_0 = []
     *   for i = 0, 1, ...:
     *     V_i = sqrt(-2 * Re(p_i)) * (A + p_i I)^{-1} * (B  Z_{i-1})
     *     Z_i = [Z_{i-1}, V_i]
     */
    if (!A || !B || !shifts || !Z || !rank) return -1;
    if (nshifts == 0 || max_rank == 0) return -1;

    size_t n = A->m, m_in = B->m;
    size_t current_rank = 0;
    *Z = ksp_matrix_alloc(n, 0); /* Will resize */

    /* Start with Z_0 = sqrt(-2 * Re(p_0)) * (A + p_0 I)^{-1} B */
    for (size_t iter = 0; iter < nshifts && current_rank < max_rank; iter++) {
        double p = shifts[iter];
        double scale = sqrt(fabs(-2.0 * p));
        if (p >= 0.0) scale = sqrt(2.0 * fabs(p)); /* Always positive */

        /* Solve (A + p I) V = B */
        ksp_matrix_t As_p = ksp_matrix_alloc(n, n);
        for (size_t j = 0; j < n; j++) {
            for (size_t i = 0; i < n; i++)
                As_p.data[i + j * n] = A->data[i + j * n];
            As_p.data[j + j * n] += p;
        }

        ksp_matrix_t V_new = ksp_matrix_alloc(n, m_in);
        for (size_t col = 0; col < m_in; col++) {
            ksp_vector_t rhs = ksp_vector_alloc(n);
            for (size_t i = 0; i < n; i++)
                rhs.data[i] = B->data[i + col * n];
            /* Gaussian elimination */
            for (size_t piv = 0; piv < n; piv++) {
                size_t pr = piv; double mv = fabs(As_p.data[piv + piv * n]);
                for (size_t i = piv + 1; i < n; i++) { double v = fabs(As_p.data[i + piv * n]); if (v > mv) { mv = v; pr = i; } }
                if (mv < 1e-12) break;
                if (pr != piv) {
                    for (size_t j = 0; j < n; j++) { double t = As_p.data[piv + j * n]; As_p.data[piv + j * n] = As_p.data[pr + j * n]; As_p.data[pr + j * n] = t; }
                    double t = rhs.data[piv]; rhs.data[piv] = rhs.data[pr]; rhs.data[pr] = t;
                }
                double d = As_p.data[piv + piv * n];
                for (size_t j = piv; j < n; j++) As_p.data[piv + j * n] /= d;
                rhs.data[piv] /= d;
                for (size_t i = piv + 1; i < n; i++) {
                    double f = As_p.data[i + piv * n];
                    rhs.data[i] -= f * rhs.data[piv];
                    for (size_t j = piv; j < n; j++) As_p.data[i + j * n] -= f * As_p.data[piv + j * n];
                }
            }
            for (size_t piv = n; piv > 0; piv--) {
                size_t i = piv - 1; double s = rhs.data[i];
                for (size_t j = i + 1; j < n; j++) s -= As_p.data[i + j * n] * rhs.data[j];
                rhs.data[i] = s;
            }
            for (size_t i = 0; i < n; i++)
                V_new.data[i + col * n] = scale * rhs.data[i];
            ksp_vector_free(&rhs);
        }

        /* Append V_new to Z */
        ksp_matrix_t Z_new = ksp_matrix_alloc(n, current_rank + m_in);
        for (size_t j = 0; j < current_rank; j++)
            for (size_t i = 0; i < n; i++)
                Z_new.data[i + j * n] = Z->data[i + j * n];
        for (size_t j = 0; j < m_in; j++)
            for (size_t i = 0; i < n; i++)
                Z_new.data[i + (current_rank + j) * n] = V_new.data[i + j * n];

        ksp_matrix_free(Z);
        *Z = Z_new;
        current_rank += m_in;

        ksp_matrix_free(&As_p);
        ksp_matrix_free(&V_new);

        /* Check convergence */
        double Z_norm = 0.0;
        for (size_t j = 0; j < current_rank; j++)
            for (size_t i = 0; i < n; i++)
                Z_norm += Z->data[i + j * n] * Z->data[i + j * n];
        if (sqrt(Z_norm) < tol * n && iter > 0) break;
    }

    *rank = current_rank;
    return 0;
}

double ksp_lyapunov_residual(const ksp_matrix_t *A, const ksp_matrix_t *X,
                              const ksp_matrix_t *B)
{
    /* Compute ||A X + X A^T + B B^T||_F / ||B B^T||_F */
    if (!A || !X || !B || !A->data || !X->data || !B->data) return 1e10;

    size_t n = A->m;
    ksp_matrix_t AX = ksp_matrix_alloc(n, n);
    ksp_matmul(A, X, &AX);

    ksp_matrix_t XAT = ksp_matrix_alloc(n, n);
    /* X * A^T */
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t k = 0; k < n; k++)
                s += X->data[i + k * n] * A->data[j + k * n];
            XAT.data[i + j * n] = s;
        }

    ksp_matrix_t BBT = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t k = 0; k < B->n; k++)
                s += B->data[i + k * n] * B->data[j + k * n];
            BBT.data[i + j * n] = s;
        }

    double res_norm = 0.0, bbt_norm = 0.0;
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double r = AX.data[i + j * n] + XAT.data[i + j * n] + BBT.data[i + j * n];
            res_norm += r * r;
            bbt_norm += BBT.data[i + j * n] * BBT.data[i + j * n];
        }

    ksp_matrix_free(&AX); ksp_matrix_free(&XAT); ksp_matrix_free(&BBT);
    return (bbt_norm > 0) ? sqrt(res_norm) / sqrt(bbt_norm) : 1e10;
}

int ksp_lyapunov_krylov_galerkin(const ksp_matrix_t *A,
                                  const ksp_matrix_t *B,
                                  size_t k, ksp_matrix_t *X)
{
    /* Galerkin projection for Lyapunov:
     * 1. Build V = K_k(A, B) (Krylov subspace)
     * 2. Project: Ar = V^T A V, Br = V^T B
     * 3. Solve small Lyapunov: Ar Y + Y Ar^T + Br Br^T = 0
     * 4. X = V Y V^T
     */
    if (!A || !B || !X) return -1;
    size_t n = A->m;
    if (k == 0 || n == 0) return -1;

    /* Build V */
    ksp_vector_t b1 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b1.data[i] = B->data[i];
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(A, &b1, k, &K);

    size_t r = K.k;
    /* Ar = V^T A V */
    ksp_matrix_t Ar = ksp_matrix_alloc(r, r);
    ksp_rayleigh_quotient(A, &K.V, &Ar);

    /* Br = V^T B */
    ksp_matrix_t Br = ksp_matrix_alloc(r, B->n);
    ksp_matmul_at_b(&K.V, B, &Br);

    /* Solve small Lyapunov: Ar Y + Y Ar^T + Br Br^T = 0 */
    /* For very small r, solve densely */
    ksp_matrix_t BrBrT = ksp_matrix_alloc(r, r);
    ksp_matrix_t BrT;
    BrT.data = (double *)malloc(r * B->n * sizeof(double));
    BrT.m = B->n; BrT.n = r;
    for (size_t j = 0; j < r; j++)
        for (size_t i = 0; i < B->n; i++)
            BrT.data[i + j * B->n] = Br.data[j + i * r];
    ksp_matmul(&Br, (const ksp_matrix_t *)&BrT, &BrBrT);
    free(BrT.data);

    ksp_matrix_t Y;
    ksp_solve_sylvester_krylov(&Ar, &Ar, &BrBrT, &Y, 0, 0.0);

    /* X = V * Y * V^T */
    ksp_matrix_t VY = ksp_matrix_alloc(n, r);
    ksp_matmul(&K.V, &Y, &VY);
    *X = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t l = 0; l < r; l++)
            for (size_t i = 0; i < n; i++)
                X->data[i + j * n] += VY.data[i + l * n] * K.V.data[j + l * n];

    ksp_matrix_free(&Ar); ksp_matrix_free(&Br);
    ksp_matrix_free(&BrBrT); ksp_matrix_free(&Y);
    ksp_matrix_free(&VY);
    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b1);
    return 0;
}

int ksp_lyapunov_extended_krylov(const ksp_matrix_t *A,
                                  const ksp_matrix_t *B,
                                  size_t k, double tol,
                                  ksp_matrix_t *Z, size_t *rank)
{
    /* Extended Krylov Subspace Method (EKSM) for Lyapunov
     * Uses both A and A^{-1} to span the solution space.
     *
     * Reference: Simoncini (2007)
     */
    if (!A || !B || !Z || !rank) return -1;
    size_t n = A->m;
    (void)tol;

    ksp_vector_t b1 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b1.data[i] = B->data[i];

    ksp_matrix_t V;
    ksp_extended_krylov(A, &b1, k, &V);

    /* Use V as low-rank factor */
    *Z = V;
    *rank = V.n;

    ksp_vector_free(&b1);
    return 0;
}

int ksp_dt_lyapunov_krylov(const ksp_matrix_t *A, const ksp_matrix_t *B,
                            size_t k, ksp_matrix_t *X)
{
    /* Discrete-time Lyapunov: A X A^T - X + B B^T = 0
     * Series: X = sum_{j=0}^{inf} A^j B B^T (A^T)^j
     *
     * Krylov approximation: truncate series to k terms.
     */
    if (!A || !B || !X) return -1;
    size_t n = A->m;
    if (k == 0) { *X = ksp_matrix_alloc(n, n); return 0; }

    ksp_matrix_t Ak = ksp_matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) Ak.data[i + i * n] = 1.0; /* A^0 = I */

    ksp_matrix_t BBT = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t l = 0; l < B->n; l++)
                s += B->data[i + l * n] * B->data[j + l * n];
            BBT.data[i + j * n] = s;
        }

    *X = ksp_matrix_alloc(n, n);
    for (size_t j_term = 0; j_term < k; j_term++) {
        /* Add A^j * B B^T * (A^T)^j */
        ksp_matrix_t AkBBT = ksp_matrix_alloc(n, n);
        ksp_matmul(&Ak, &BBT, &AkBBT);
        /* Multiply by (A^T)^j */
        /* A^j is Ak, so (A^T)^j is Ak^T */
        ksp_matrix_t term = ksp_matrix_alloc(n, n);
        for (size_t jj = 0; jj < n; jj++)
            for (size_t i = 0; i < n; i++) {
                double s = 0.0;
                for (size_t l = 0; l < n; l++)
                    s += AkBBT.data[i + l * n] * Ak.data[jj + l * n];
                term.data[i + jj * n] = s;
            }
        for (size_t jj = 0; jj < n; jj++)
            for (size_t i = 0; i < n; i++)
                X->data[i + jj * n] += term.data[i + jj * n];

        ksp_matrix_free(&AkBBT);
        ksp_matrix_free(&term);

        /* A^{j+1} = A * A^j */
        ksp_matrix_t Ak_next = ksp_matrix_alloc(n, n);
        ksp_matmul(A, &Ak, &Ak_next);
        ksp_matrix_free(&Ak);
        Ak = Ak_next;
    }

    ksp_matrix_free(&Ak); ksp_matrix_free(&BBT);
    return 0;
}

int ksp_solve_sylvester_block_krylov(const ksp_matrix_t *A,
                                      const ksp_matrix_t *B,
                                      const ksp_matrix_t *C,
                                      size_t k, ksp_matrix_t *X,
                                      double tol)
{
    /* Solve A X + X B + C = 0 using block Krylov methods.
     * Falls back to dense solve for small systems. */
    return ksp_solve_sylvester_krylov(A, B, C, X, k, tol);
}

int ksp_adi_optimal_shifts(const double *ritz_real,
                            const double *ritz_imag,
                            size_t nritz, size_t nshifts,
                            double *shifts)
{
    /* Penzl heuristic for ADI shift selection:
     * Choose shifts as the mirror images of the Ritz values.
     *
     * For a set of Ritz values (approximate eigenvalues), the optimal
     * ADI shifts minimize the rational function
     *   prod_j |(lambda - s_j) / (lambda + s_j)|
     * over the spectrum.
     *
     * Heuristic: select shifts as |lambda_i| with alternation.
     */
    if (!ritz_real || !shifts || nritz == 0 || nshifts == 0) return -1;

    /* Simple: pick nshifts shifts at equally spaced points
     * in the range of |lambda| */
    double min_abs = fabs(ritz_real[0]);
    double max_abs = min_abs;
    for (size_t i = 0; i < nritz; i++) {
        double abs_val = sqrt(ritz_real[i] * ritz_real[i]
                              + (ritz_imag ? ritz_imag[i] * ritz_imag[i] : 0.0));
        if (abs_val < min_abs) min_abs = abs_val;
        if (abs_val > max_abs) max_abs = abs_val;
    }

    if (max_abs < 1e-10) {
        for (size_t i = 0; i < nshifts; i++) shifts[i] = 1.0;
        return 0;
    }

    /* Logarithmic spacing of shifts */
    double log_min = log(min_abs + 1e-10);
    double log_max = log(max_abs + 1e-10);
    for (size_t i = 0; i < nshifts; i++) {
        double t = (double)(i + 1) / (double)(nshifts + 1);
        double log_val = log_min + t * (log_max - log_min);
        shifts[i] = exp(log_val);
    }

    return 0;
}
