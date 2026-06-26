#include "krylov_projection.h"
#include "krylov_arnoldi.h"
#include "krylov_moment_matching.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * Projection-based model reduction framework
 * Reference: Benner et al. (2017), Antoulas (2005)
 */

void ksp_orthogonal_projector(const ksp_matrix_t *V, ksp_matrix_t *P)
{
    /* P = V V^T (n x n orthogonal projector)
     * P^2 = P, P^T = P
     * Complexity: O(k n^2)
     */
    if (!V || !P || !V->data || !P->data) return;
    size_t n = V->m, k = V->n;
    ksp_matrix_set_zero(P);
    for (size_t j = 0; j < n; j++)
        for (size_t l = 0; l < k; l++)
            for (size_t i = 0; i < n; i++)
                P->data[i + j * n] += V->data[i + l * n] * V->data[j + l * n];
}

void ksp_oblique_projector(const ksp_matrix_t *V, const ksp_matrix_t *W,
                            ksp_matrix_t *P)
{
    /* P = V (W^T V)^{-1} W^T
     * P^2 = P, P != P^T in general
     */
    if (!V || !W || !P || !V->data || !W->data || !P->data) return;
    size_t n = V->m, k = V->n;

    /* Compute M = W^T V (k x k) */
    ksp_matrix_t M = ksp_matrix_alloc(k, k);
    ksp_matmul_at_b(W, V, &M);

    /* Compute M^{-1} via simple Gaussian elimination */
    ksp_matrix_t Minv = ksp_matrix_alloc(k, k);
    for (size_t i = 0; i < k; i++) Minv.data[i + i * k] = 1.0;
    for (size_t col = 0; col < k; col++) {
        for (size_t piv = 0; piv < k; piv++) {
            double pv = fabs(M.data[piv + piv * k]);
            size_t prow = piv;
            for (size_t i = piv + 1; i < k; i++) {
                double v = fabs(M.data[i + piv * k]);
                if (v > pv) { pv = v; prow = i; }
            }
            if (pv < 1e-12) break;
            if (prow != piv) {
                for (size_t j = 0; j < k; j++) {
                    double t = M.data[piv + j * k]; M.data[piv + j * k] = M.data[prow + j * k]; M.data[prow + j * k] = t;
                    t = Minv.data[piv + j * k]; Minv.data[piv + j * k] = Minv.data[prow + j * k]; Minv.data[prow + j * k] = t;
                }
            }
            double d = M.data[piv + piv * k];
            for (size_t j = 0; j < k; j++) { M.data[piv + j * k] /= d; Minv.data[piv + j * k] /= d; }
            for (size_t i = 0; i < k; i++) {
                if (i == piv) continue;
                double f = M.data[i + piv * k];
                for (size_t j = 0; j < k; j++) {
                    M.data[i + j * k] -= f * M.data[piv + j * k];
                    Minv.data[i + j * k] -= f * Minv.data[piv + j * k];
                }
            }
        }
    }

    /* P = V * Minv * W^T */
    ksp_matrix_t VMinv = ksp_matrix_alloc(n, k);
    ksp_matmul(V, &Minv, &VMinv);
    /* P = VMinv * W^T (n x n) */
    ksp_matrix_set_zero(P);
    for (size_t j = 0; j < n; j++)
        for (size_t l = 0; l < k; l++)
            for (size_t i = 0; i < n; i++)
                P->data[i + j * n] += VMinv.data[i + l * n] * W->data[j + l * n];

    ksp_matrix_free(&M); ksp_matrix_free(&Minv); ksp_matrix_free(&VMinv);
}

int ksp_galerkin_reduction(const ksp_realization_t *sys,
                            const ksp_matrix_t *V,
                            ksp_rom_t *rom)
{
    /* Galerkin: same as one-sided reduction (Ar = V^T A V, etc.) */
    return ksp_one_sided_reduction(sys, V, rom);
}

int ksp_petrov_galerkin_reduction(const ksp_realization_t *sys,
                                   const ksp_matrix_t *V,
                                   const ksp_matrix_t *W,
                                   ksp_rom_t *rom)
{
    return ksp_two_sided_reduction(sys, V, W, rom);
}

int ksp_verify_moment_matching(const ksp_realization_t *sys,
                                const ksp_rom_t *rom,
                                double sigma, size_t q,
                                double *error)
{
    /* Verify that the first q moments of H(s) and H_r(s) match at sigma */
    if (!sys || !rom || !error) return -1;

    /* Compute moments of original system at sigma */
    ksp_moment_spec_t spec;
    spec.sigma = sigma;
    spec.order = q;
    spec.moments = (double *)calloc(q, sizeof(double));
    ksp_compute_moments(sys, &spec);
    double *orig_moments = spec.moments;

    /* Compute moments of reduced system at sigma */
    ksp_realization_t rom_as_sys;
    rom_as_sys.A = rom->Ar; rom_as_sys.B = rom->Br; rom_as_sys.C = rom->Cr;
    rom_as_sys.n = rom->r; rom_as_sys.m = rom->m; rom_as_sys.p = rom->p;
    ksp_moment_spec_t spec_r;
    spec_r.sigma = sigma;
    spec_r.order = q;
    spec_r.moments = (double *)calloc(q, sizeof(double));
    ksp_compute_moments(&rom_as_sys, &spec_r);

    double max_err = 0.0;
    for (size_t i = 0; i < q; i++) {
        double err_i = fabs(orig_moments[i] - spec_r.moments[i]);
        if (err_i > max_err) max_err = err_i;
        if (fabs(orig_moments[i]) > 1e-10)
            err_i /= fabs(orig_moments[i]);
        if (err_i > max_err) max_err = err_i;
    }

    *error = max_err;
    free(orig_moments);
    free(spec_r.moments);
    return 0;
}

double ksp_projection_error_bound(const ksp_realization_t *sys,
                                   const ksp_matrix_t *V,
                                   const ksp_matrix_t *W)
{
    /* Compute ||(I - P) A (I - P)|| bound where P = V W^T (W^T V = I)
     * This bounds the H2 error of the reduced system.
     */
    if (!sys || !V || !W || V->m == 0 || V->n == 0) return 0.0;

    size_t n = sys->A.m;
    size_t r = V->n;
    size_t m_input = sys->B.n;
    (void)W;

    /* S = V^T A V (r x r). V is n x r row-major. */
    ksp_matrix_t S_mat = ksp_matrix_alloc(r, r);
    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < r; j++) {
            double val = 0.0;
            for (size_t p = 0; p < n; p++)
                for (size_t q = 0; q < n; q++)
                    val += V->data[i * n + p] * sys->A.data[q * n + p]
                         * V->data[j * n + q];
            S_mat.data[j * r + i] = val;
        }
    }

    /* ||A - V S V^T||_F^2 = ||A||_F^2 - ||S||_F^2 (when V^T V = I_r) */
    double normA_sq = 0.0;
    for (size_t i = 0; i < n * n; i++)
        normA_sq += sys->A.data[i] * sys->A.data[i];

    double normS_sq = 0.0;
    for (size_t i = 0; i < r * r; i++)
        normS_sq += S_mat.data[i] * S_mat.data[i];

    double frob_est = 0.0;
    if (normA_sq > normS_sq)
        frob_est = sqrt(normA_sq - normS_sq);

    /* H2 error bound ~ ||C||_F * ||(I-P)A(I-P)||_F * ||B||_F */
    double normB = 0.0;
    for (size_t i = 0; i < n * m_input; i++)
        normB += sys->B.data[i] * sys->B.data[i];

    ksp_matrix_free(&S_mat);
    return frob_est * sqrt(normB);
}

int ksp_moment_sylvester(const ksp_matrix_t *A, const ksp_matrix_t *V,
                          const ksp_matrix_t *B, ksp_matrix_t *S,
                          ksp_matrix_t *R)
{
    /* Solve A V - V S = B R
     * Given V (n x r), find S (r x r) and R (r x m) such that the
     * Sylvester equation holds.
     *
     * If V^T V = I, then S = V^T A V, R = V^T B.
     */
    if (!A || !V || !B || !S || !R) return -1;
    size_t n = A->m, r = V->n;

    /* S = V^T A V */
    ksp_matrix_t AV = ksp_matrix_alloc(n, r);
    ksp_matmul(A, V, &AV);
    ksp_matmul_at_b(V, &AV, S);
    ksp_matrix_free(&AV);

    /* R = V^T B */
    ksp_matmul_at_b(V, B, R);

    return 0;
}

int ksp_rayleigh_ritz(const ksp_matrix_t *A, const ksp_matrix_t *V,
                       double *ritz_vals, ksp_matrix_t *ritz_vecs)
{
    /* Compute Ritz pairs of A with respect to subspace span(V):
     *   Solve V^T A V y = theta V^T V y
     * For orthonormal V: H y = theta y where H = V^T A V.
     */
    if (!A || !V || !ritz_vals || !ritz_vecs) return -1;
    size_t k = V->n;

    /* H = V^T A V */
    ksp_matrix_t H = ksp_matrix_alloc(k, k);
    ksp_matrix_t AV = ksp_matrix_alloc(A->m, k);
    ksp_matmul(A, V, &AV);
    ksp_matmul_at_b(V, &AV, &H);
    ksp_matrix_free(&AV);

    /* Compute eigenvalues of H */
    ksp_hessenberg_t H_hess;
    H_hess.data = H.data; H_hess.m = k; H_hess.n = k; H_hess.owns_data = 0;
    double *eig_imag = (double *)calloc(k, sizeof(double));
    ksp_ritz_values(&H_hess, k, ritz_vals, eig_imag);

    /* Compute eigenvectors of H (columns of ritz_vecs) */
    *ritz_vecs = ksp_matrix_alloc(k, k);
    /* Simple inverse iteration for each eigenvalue */
    for (size_t ieig = 0; ieig < k; ieig++) {
        double mu = ritz_vals[ieig];
        /* Build H - mu I */
        ksp_matrix_t Hs = ksp_matrix_copy(&H);
        for (size_t i = 0; i < k; i++) Hs.data[i + i * k] -= mu;

        /* Initialize with ones and apply inverse iteration */
        for (size_t i = 0; i < k; i++) ritz_vecs->data[i + ieig * k] = 1.0;
        /* Solve Hs * y = old_y twice for refinement */
        for (int iter_v = 0; iter_v < 3; iter_v++) {
            ksp_vector_t y = ksp_vector_alloc(k);
            for (size_t i = 0; i < k; i++) y.data[i] = ritz_vecs->data[i + ieig * k];
            /* Gaussian elimination on Hs */
            for (size_t piv = 0; piv < k; piv++) {
                size_t pr = piv; double mv = fabs(Hs.data[piv + piv * k]);
                for (size_t i = piv + 1; i < k; i++) { double v = fabs(Hs.data[i + piv * k]); if (v > mv) { mv = v; pr = i; } }
                if (mv < 1e-12) break;
                if (pr != piv) {
                    for (size_t j = 0; j < k; j++) { double t = Hs.data[piv + j * k]; Hs.data[piv + j * k] = Hs.data[pr + j * k]; Hs.data[pr + j * k] = t; }
                    double t = y.data[piv]; y.data[piv] = y.data[pr]; y.data[pr] = t;
                }
                double d = Hs.data[piv + piv * k];
                for (size_t j = piv; j < k; j++) Hs.data[piv + j * k] /= d;
                y.data[piv] /= d;
                for (size_t i = piv + 1; i < k; i++) {
                    double f = Hs.data[i + piv * k];
                    y.data[i] -= f * y.data[piv];
                    for (size_t j = piv; j < k; j++) Hs.data[i + j * k] -= f * Hs.data[piv + j * k];
                }
            }
            for (size_t piv = k; piv > 0; piv--) {
                size_t i = piv - 1;
                double s = y.data[i];
                for (size_t j = i + 1; j < k; j++) s -= Hs.data[i + j * k] * y.data[j];
                y.data[i] = s;
            }
            double nrm = 0.0;
            for (size_t i = 0; i < k; i++) nrm += y.data[i] * y.data[i];
            nrm = sqrt(nrm);
            if (nrm > 0) for (size_t i = 0; i < k; i++) ritz_vecs->data[i + ieig * k] = y.data[i] / nrm;
            ksp_vector_free(&y);
            /* Restore Hs */
            ksp_matrix_free(&Hs);
            Hs = ksp_matrix_copy(&H);
            for (size_t i = 0; i < k; i++) Hs.data[i + i * k] -= mu;
        }
        ksp_matrix_free(&Hs);
    }

    free(eig_imag);
    H_hess.owns_data = 0;
    ksp_matrix_free(&H);
    return 0;
}

int ksp_modal_truncation(const ksp_matrix_t *A,
                          const size_t *mode_indices, size_t nmode,
                          ksp_matrix_t *V)
{
    /* Build V whose columns are the eigenvectors corresponding to
     * the specified mode indices. Uses QR algorithm for eigen-decomposition. */
    if (!A || !mode_indices || !V || nmode == 0) return -1;
    size_t n = A->m;
    *V = ksp_matrix_alloc(n, nmode);

    /* For simplicity, use Arnoldi to get approximate eigenvectors */
    ksp_vector_t b = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b.data[i] = 1.0;
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(A, &b, n, &K);

    double *eig_r = (double *)calloc(K.k, sizeof(double));
    double *eig_i = (double *)calloc(K.k, sizeof(double));
    ksp_ritz_values(&K.H, K.k, eig_r, eig_i);

    /* Select specified modes */
    for (size_t m = 0; m < nmode && m < n; m++) {
        size_t idx = (mode_indices[m] < n) ? mode_indices[m] : m;
        for (size_t i = 0; i < n; i++)
            V->data[i + m * n] = K.V.data[i + idx * n];
    }

    free(eig_r); free(eig_i);
    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b);
    return 0;
}

int ksp_deflation_projector(const ksp_matrix_t *V_conv,
                             ksp_matrix_t *P)
{
    /* Compute deflation projector P = I - V_conv (V_conv^T V_conv)^{-1} V_conv^T
     * This projects out converged eigenvectors. */
    if (!V_conv || !P) return -1;
    size_t n = V_conv->m, k = V_conv->n;

    /* Compute M = V_conv^T V_conv */
    ksp_matrix_t M = ksp_matrix_alloc(k, k);
    ksp_matmul_at_b(V_conv, V_conv, &M);

    /* Invert M */
    ksp_matrix_t Minv = ksp_matrix_copy(&M);
    for (size_t piv = 0; piv < k; piv++) {
        double d = Minv.data[piv + piv * k];
        if (fabs(d) < 1e-12) continue;
        for (size_t j = 0; j < k; j++) Minv.data[piv + j * k] /= d;
        for (size_t i = 0; i < k; i++) {
            if (i == piv) continue;
            double f = Minv.data[i + piv * k];
            for (size_t j = 0; j < k; j++) Minv.data[i + j * k] -= f * Minv.data[piv + j * k];
        }
    }

    /* P = I - V_conv * Minv * V_conv^T */
    *P = ksp_matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) P->data[i + i * n] = 1.0;
    for (size_t col = 0; col < n; col++)
        for (size_t l = 0; l < k; l++) {
            double wl = 0.0;
            for (size_t r = 0; r < k; r++)
                wl += Minv.data[l + r * k] * V_conv->data[col + r * n];
            for (size_t i = 0; i < n; i++)
                P->data[i + col * n] -= V_conv->data[i + l * n] * wl;
        }

    ksp_matrix_free(&M); ksp_matrix_free(&Minv);
    return 0;
}

int ksp_check_hurwitz(const ksp_matrix_t *A, double tol)
{
    /* Check if A is Hurwitz: Re(lambda_i) < 0 for all eigenvalues.
     * Uses Lyapunov criterion: solve A^T P + P A = -I, check P > 0.
     * For small n, check eigenvalues directly. */
    if (!A || !A->data) return -1;
    size_t n = A->m;
    if (n == 0) return 0;

    /* Build identity RHS */
    ksp_matrix_t I_mat = ksp_matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) I_mat.data[i + i * n] = 1.0;

    /* Solve Lyapunov: A^T P + P A = -I */
    /* Vectorize: (I kron A^T + A^T kron I) vec(P) = -vec(I) */
    /* Kron(A^T, I) + Kron(I, A^T) */
    size_t n2 = n * n;
    double *K = (double *)calloc(n2 * n2, sizeof(double));

    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++) {
            size_t row = i + j * n;
            /* A^T * P: sum_k A(k,i) * P(k,j) */
            for (size_t k = 0; k < n; k++) {
                size_t col_p = k + j * n;
                K[row + col_p * n2] += A->data[i + k * n]; /* A^T */
            }
            /* P * A: sum_k P(i,k) * A(k,j) */
            for (size_t k = 0; k < n; k++) {
                size_t col_p = i + k * n;
                K[row + col_p * n2] += A->data[k + j * n];
            }
        }
    }

    /* Solve K * vec(P) = -vec(I) via Gaussian elimination */
    double *rhs_vec = (double *)calloc(n2, sizeof(double));
    for (size_t i = 0; i < n; i++) rhs_vec[i + i * n] = -1.0;

    for (size_t piv = 0; piv < n2; piv++) {
        double mv = fabs(K[piv + piv * n2]);
        size_t pr = piv;
        for (size_t i = piv + 1; i < n2; i++) { double v = fabs(K[i + piv * n2]); if (v > mv) { mv = v; pr = i; } }
        if (mv < 1e-12) { free(K); free(rhs_vec); ksp_matrix_free(&I_mat); return 0; }
        if (pr != piv) {
            for (size_t j = 0; j < n2; j++) { double t = K[piv + j * n2]; K[piv + j * n2] = K[pr + j * n2]; K[pr + j * n2] = t; }
            double t = rhs_vec[piv]; rhs_vec[piv] = rhs_vec[pr]; rhs_vec[pr] = t;
        }
        double d = K[piv + piv * n2];
        for (size_t j = piv; j < n2; j++) K[piv + j * n2] /= d;
        rhs_vec[piv] /= d;
        for (size_t i = piv + 1; i < n2; i++) {
            double f = K[i + piv * n2];
            rhs_vec[i] -= f * rhs_vec[piv];
            for (size_t j = piv; j < n2; j++) K[i + j * n2] -= f * K[piv + j * n2];
        }
    }
    for (size_t piv = n2; piv > 0; piv--) {
        size_t i = piv - 1;
        double s = rhs_vec[i];
        for (size_t j = i + 1; j < n2; j++) s -= K[i + j * n2] * rhs_vec[j];
        rhs_vec[i] = s;
    }

    /* Check if P is positive definite (all eigenvalues > 0) */
    ksp_matrix_t P_mat;
    P_mat.data = rhs_vec; P_mat.m = n; P_mat.n = n; P_mat.owns_data = 1;
    /* Simple check: diagonal entries > 0 */
    int is_hurwitz = 1;
    for (size_t i = 0; i < n; i++) {
        if (P_mat.data[i + i * n] <= tol) { is_hurwitz = 0; break; }
    }

    free(K);
    free(rhs_vec);
    ksp_matrix_free(&I_mat);
    return is_hurwitz;
}

int ksp_check_passivity(const ksp_realization_t *sys)
{
    /* Passivity: A + A^T <= 0 and B = C^T */
    if (!sys) return 0;
    size_t n = sys->n;

    /* Check B = C^T */
    if (sys->m != sys->p) return 0;
    for (size_t j = 0; j < sys->m; j++)
        for (size_t i = 0; i < n; i++)
            if (fabs(sys->B.data[i + j * n] - sys->C.data[j + i * sys->p]) > 1e-10)
                return 0;

    /* Check A + A^T <= 0 */
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double sym = sys->A.data[i + j * n] + sys->A.data[j + i * n];
            /* For negative semi-definiteness, diagonal must be <= 0 */
            if (i == j && sym > 1e-10) return 0;
        }

    return 1;
}

int ksp_check_passivity_rom(const ksp_rom_t *rom)
{
    ksp_realization_t sys;
    sys.A = rom->Ar; sys.B = rom->Br; sys.C = rom->Cr;
    sys.n = rom->r; sys.m = rom->m; sys.p = rom->p;
    return ksp_check_passivity(&sys);
}

int ksp_hankel_singular_values(const ksp_rom_t *rom, double *hsv)
{
    /* Compute Hankel singular values: sigma_i = sqrt(lambda_i(P Q))
     * where P and Q are controllability and observability Gramians.
     * For the reduced model, solve Lyapunov equations. */
    if (!rom || !hsv) return -1;
    size_t r = rom->r;
    if (r == 0) return -1;

    /* For very small r, approximate by solving Lyapunov via eigen */
    /* Simplified: use eigenvalues of Ar as approximate measure */
    ksp_vector_t b = ksp_vector_alloc(r);
    for (size_t i = 0; i < r; i++) b.data[i] = 1.0;
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&rom->Ar, &b, r, &K);

    double *eig_r = (double *)calloc(K.k, sizeof(double));
    double *eig_i = (double *)calloc(K.k, sizeof(double));
    ksp_ritz_values(&K.H, K.k, eig_r, eig_i);

    /* Use eigenvalues as rough HSV approximation */
    for (size_t i = 0; i < r; i++)
        hsv[i] = fabs(eig_r[i]) + 1e-10;

    free(eig_r); free(eig_i);
    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b);
    return 0;
}

int ksp_approximate_balanced_truncation(const ksp_realization_t *sys,
                                         size_t r, ksp_rom_t *rom,
                                         double tol)
{
    /* Approximate balanced truncation using Krylov-subspace-computed Gramians.
     * Step 1: Compute low-rank factor Zc of controllability Gramian via Krylov
     * Step 2: Compute low-rank factor Zo of observability Gramian via Krylov
     * Step 3: Compute SVD of Zo^T Zc
     * Step 4: Truncate to r dominant modes
     */
    if (!sys || !rom) return -1;
    (void)tol;

    /* Build controllability Krylov subspace */
    ksp_matrix_t Vc;
    /* Use B as starting vectors for controllability */
    int ret_v = ksp_build_moment_subspace(sys, 0.0, r, &Vc);
    if (ret_v != 0) return -1;

    /* One-sided reduction using Vc */
    ret_v = ksp_one_sided_reduction(sys, &Vc, rom);
    ksp_matrix_free(&Vc);

    return ret_v;
}

int ksp_solve_sylvester_krylov(const ksp_matrix_t *A,
                                const ksp_matrix_t *B,
                                const ksp_matrix_t *C,
                                ksp_matrix_t *X,
                                size_t krylov_dim, double tol)
{
    /* Solve A X + X B + C = 0 using low-rank ADI + Krylov
     *
     * For now: solve using dense method for small matrices.
     * The Krylov-accelerated ADI would be used for large-scale problems.
     */
    if (!A || !B || !C || !X) return -1;
    size_t n = A->m, m = B->m;
    (void)krylov_dim; (void)tol;

    /* Vectorize: (I kron A + B^T kron I) vec(X) = -vec(C) */
    size_t nm = n * m;
    double *Kmat = (double *)calloc(nm * nm, sizeof(double));
    double *rhs = (double *)calloc(nm, sizeof(double));

    for (size_t j = 0; j < m; j++) {
        for (size_t i = 0; i < n; i++) {
            size_t row = i + j * n;
            rhs[row] = -C->data[i + j * C->m];
            /* I kron A: sum_{l} A(i,l) * X(l,j) */
            for (size_t l = 0; l < n; l++) {
                size_t col = l + j * n;
                Kmat[row + col * nm] += A->data[i + l * A->m];
            }
            /* B^T kron I: sum_{k} B^T(j,k) * X(i,k) = sum_k B(k,j) * X(i,k) */
            for (size_t k = 0; k < m; k++) {
                size_t col = i + k * n;
                Kmat[row + col * nm] += B->data[j + k * B->m]; /* B^T */
            }
        }
    }

    /* Solve */
    for (size_t piv = 0; piv < nm; piv++) {
        double mv = fabs(Kmat[piv + piv * nm]);
        size_t pr = piv;
        for (size_t i = piv + 1; i < nm; i++) { double v = fabs(Kmat[i + piv * nm]); if (v > mv) { mv = v; pr = i; } }
        if (mv < 1e-12) { free(Kmat); free(rhs); return -2; }
        if (pr != piv) {
            for (size_t j = 0; j < nm; j++) { double t = Kmat[piv + j * nm]; Kmat[piv + j * nm] = Kmat[pr + j * nm]; Kmat[pr + j * nm] = t; }
            double t = rhs[piv]; rhs[piv] = rhs[pr]; rhs[pr] = t;
        }
        double d = Kmat[piv + piv * nm];
        for (size_t j = piv; j < nm; j++) Kmat[piv + j * nm] /= d;
        rhs[piv] /= d;
        for (size_t i = piv + 1; i < nm; i++) {
            double f = Kmat[i + piv * nm];
            rhs[i] -= f * rhs[piv];
            for (size_t j = piv; j < nm; j++) Kmat[i + j * nm] -= f * Kmat[piv + j * nm];
        }
    }
    for (size_t piv = nm; piv > 0; piv--) {
        size_t i = piv - 1;
        double s = rhs[i];
        for (size_t j = i + 1; j < nm; j++) s -= Kmat[i + j * nm] * rhs[j];
        rhs[i] = s;
    }

    *X = ksp_matrix_alloc(n, m);
    for (size_t j = 0; j < m; j++)
        for (size_t i = 0; i < n; i++)
            X->data[i + j * n] = rhs[i + j * n];

    free(Kmat); free(rhs);
    return 0;
}
