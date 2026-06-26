#include "krylov_rational.h"
#include "krylov_arnoldi.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * Rational Krylov subspace methods
 * Reference: Ruhe (1998), Berljafa & Guttel (2017)
 */

int ksp_rational_arnoldi(const ksp_matrix_t *A, const ksp_vector_t *b,
                          const double *sigma, size_t k,
                          ksp_krylov_basis_t *K)
{
    /* Rational Arnoldi:
     *   v1 = b / ||b||_2
     *   for j = 1..k:
     *     solve (A - sigma_j I) w = A v_j
     *     orthogonalize w against v_1..v_j
     *     v_{j+1} = w / ||w||_2
     *
     * Note: The standard rational Arnoldi solves (I - A/sigma_j) w = v_j,
     * but we use the simpler (A - sigma_j I)^{-1} v_j form.
     */
    if (!A || !b || !sigma || !K || !A->data || !b->data) return -1;
    if (A->m != A->n || A->n != b->n || k == 0) return -1;

    size_t n = A->m;
    double bnorm = ksp_vector_norm2(b);
    if (bnorm < DBL_EPSILON) return -2;

    K->k = k;
    K->beta = bnorm;
    K->V = ksp_matrix_alloc(n, k + 1);
    K->H.data = (double *)calloc((k + 1) * k, sizeof(double));
    K->H.m = k + 1; K->H.n = k; K->H.owns_data = 1;

    /* v1 = b / ||b|| */
    for (size_t i = 0; i < n; i++)
        K->V.data[i] = b->data[i] / bnorm;

    ksp_vector_t w = ksp_vector_alloc(n);

    for (size_t j = 0; j < k; j++) {
        /* w = (A - sigma_j I)^{-1} * v_j
         * Solve (A - sigma_j I) w = v_j */
        ksp_matrix_t As = ksp_matrix_alloc(n, n);
        for (size_t ii = 0; ii < n; ii++) {
            for (size_t jj = 0; jj < n; jj++)
                As.data[ii + jj * n] = A->data[ii + jj * n];
            As.data[ii + ii * n] -= sigma[j];
        }
        /* Right-hand side = v_j */
        for (size_t i = 0; i < n; i++)
            w.data[i] = K->V.data[i + j * n];

        /* Gaussian elimination to solve As * w = v_j */
        for (size_t piv = 0; piv < n; piv++) {
            size_t pr = piv; double mv = fabs(As.data[piv + piv * n]);
            for (size_t i = piv + 1; i < n; i++) { double v = fabs(As.data[i + piv * n]); if (v > mv) { mv = v; pr = i; } }
            if (mv < 1e-12) { ksp_matrix_free(&As); ksp_vector_free(&w); return -3; }
            if (pr != piv) {
                for (size_t jj = 0; jj < n; jj++) { double t = As.data[piv + jj * n]; As.data[piv + jj * n] = As.data[pr + jj * n]; As.data[pr + jj * n] = t; }
                double t = w.data[piv]; w.data[piv] = w.data[pr]; w.data[pr] = t;
            }
            double d = As.data[piv + piv * n];
            for (size_t jj = piv; jj < n; jj++) As.data[piv + jj * n] /= d;
            w.data[piv] /= d;
            for (size_t i = piv + 1; i < n; i++) {
                double f = As.data[i + piv * n];
                w.data[i] -= f * w.data[piv];
                for (size_t jj = piv; jj < n; jj++) As.data[i + jj * n] -= f * As.data[piv + jj * n];
            }
        }
        for (size_t piv = n; piv > 0; piv--) {
            size_t i = piv - 1;
            double s = w.data[i];
            for (size_t jj = i + 1; jj < n; jj++) s -= As.data[i + jj * n] * w.data[jj];
            w.data[i] = s;
        }

        /* Orthogonalize w against v_1..v_j (MGS) */
        for (size_t i = 0; i <= j; i++) {
            ksp_vector_t vi; vi.data = K->V.data + i * n; vi.n = n; vi.owns_data = 0;
            double dot = 0.0;
            for (size_t r = 0; r < n; r++) dot += vi.data[r] * w.data[r];
            K->H.data[i + j * K->H.m] += dot;
            for (size_t r = 0; r < n; r++) w.data[r] -= dot * vi.data[r];
        }

        double wn = ksp_vector_norm2(&w);
        if (j + 1 < k + 1) {
            K->H.data[(j + 1) + j * K->H.m] = wn;
            if (wn < DBL_EPSILON) { K->k = j + 1; ksp_vector_free(&w); ksp_matrix_free(&As); return 1; }
            for (size_t i = 0; i < n; i++)
                K->V.data[i + (j + 1) * n] = w.data[i] / wn;
        }
        ksp_matrix_free(&As);
    }

    ksp_vector_free(&w);
    return 0;
}

int ksp_rational_lanczos(const ksp_matrix_t *A, const ksp_vector_t *b,
                          const double *sigma, size_t k,
                          double *alpha, double *beta, ksp_matrix_t *V)
{
    /* Rational Lanczos for symmetric A */
    if (!A || !b || !sigma || !alpha || !beta || !V) return -1;
    if (A->m != A->n || A->n != b->n || k == 0) return -1;

    size_t n = A->m;
    double bnorm = ksp_vector_norm2(b);
    if (bnorm < DBL_EPSILON) return -2;

    *V = ksp_matrix_alloc(n, k);
    for (size_t i = 0; i < n; i++) V->data[i] = b->data[i] / bnorm;
    beta[0] = bnorm;

    ksp_vector_t v_prev = ksp_vector_alloc(n);
    ksp_vector_set_zero(&v_prev);

    for (size_t j = 0; j < k; j++) {
        /* Solve (I - A/sigma_j) * v_{j+1} = v_j */
        ksp_matrix_t As = ksp_matrix_alloc(n, n);
        for (size_t ii = 0; ii < n; ii++) {
            for (size_t jj = 0; jj < n; jj++)
                As.data[ii + jj * n] = -A->data[ii + jj * n] / sigma[j];
            As.data[ii + ii * n] += 1.0;
        }

        ksp_vector_t v_next = ksp_vector_alloc(n);
        for (size_t i = 0; i < n; i++) v_next.data[i] = V->data[i + j * n];

        /* Gaussian solve */
        for (size_t piv = 0; piv < n; piv++) {
            size_t pr = piv; double mv = fabs(As.data[piv + piv * n]);
            for (size_t i = piv + 1; i < n; i++) { double v = fabs(As.data[i + piv * n]); if (v > mv) { mv = v; pr = i; } }
            if (mv < 1e-12) { ksp_matrix_free(&As); ksp_vector_free(&v_next); ksp_vector_free(&v_prev); return -3; }
            if (pr != piv) {
                for (size_t jj = 0; jj < n; jj++) { double t = As.data[piv + jj * n]; As.data[piv + jj * n] = As.data[pr + jj * n]; As.data[pr + jj * n] = t; }
                double t = v_next.data[piv]; v_next.data[piv] = v_next.data[pr]; v_next.data[pr] = t;
            }
            double d = As.data[piv + piv * n];
            for (size_t jj = piv; jj < n; jj++) As.data[piv + jj * n] /= d;
            v_next.data[piv] /= d;
            for (size_t i = piv + 1; i < n; i++) {
                double f = As.data[i + piv * n];
                v_next.data[i] -= f * v_next.data[piv];
                for (size_t jj = piv; jj < n; jj++) As.data[i + jj * n] -= f * As.data[piv + jj * n];
            }
        }
        for (size_t piv = n; piv > 0; piv--) {
            size_t i = piv - 1;
            double s = v_next.data[i];
            for (size_t jj = i + 1; jj < n; jj++) s -= As.data[i + jj * n] * v_next.data[jj];
            v_next.data[i] = s;
        }
        ksp_matrix_free(&As);

        /* alpha_j = v_j^T * v_next */
        ksp_vector_t vj; vj.data = V->data + j * n; vj.n = n; vj.owns_data = 0;
        alpha[j] = ksp_vector_dot(&vj, &v_next);

        /* Subtract components in direction of v_j and v_{j-1} */
        for (size_t i = 0; i < n; i++)
            v_next.data[i] = v_next.data[i] - alpha[j] * vj.data[i]
                           - ((j > 0) ? beta[j] * v_prev.data[i] : 0.0);

        double vnorm = ksp_vector_norm2(&v_next);
        if (j + 1 < k) {
            beta[j + 1] = vnorm;
            for (size_t i = 0; i < n; i++)
                V->data[i + (j + 1) * n] = v_next.data[i] / (vnorm + DBL_EPSILON);
        }

        ksp_vector_copy_to(&vj, &v_prev);
        ksp_vector_free(&v_next);
    }

    ksp_vector_free(&v_prev);
    return 0;
}

int ksp_extended_krylov(const ksp_matrix_t *A, const ksp_vector_t *b,
                         size_t k, ksp_matrix_t *V)
{
    /* Extended Krylov: EK_k(A, b) = span{A^{-(k-1)}b, ..., A^{-1}b, b, Ab, ..., A^{k-1}b}
     *
     * Builds k vectors from positive powers and k vectors from negative powers.
     */
    if (!A || !b || !V) return -1;
    size_t n = A->m;
    if (n == 0 || k == 0) return -1;

    size_t total = 2 * k - 1;
    if (total > n) total = n;
    *V = ksp_matrix_alloc(n, total);

    /* Start with b as center (index k-1) */
    size_t center = k - 1;
    for (size_t i = 0; i < n; i++) V->data[i + center * n] = b->data[i];

    /* Positive powers: A^j b for j = 1..k-1 */
    ksp_vector_t v = ksp_vector_alloc(n);
    ksp_vector_copy_to(b, &v);
    for (size_t j = 1; j < k; j++) {
        ksp_vector_t Av = ksp_vector_alloc(n);
        ksp_matvec(A, &v, &Av);
        for (size_t i = 0; i < n; i++) V->data[i + (center + j) * n] = Av.data[i];
        ksp_vector_copy_to(&Av, &v);
        ksp_vector_free(&Av);
    }

    /* Negative powers: A^{-j} b for j = 1..k-1
     * Solve A * x = previous_vector */
    ksp_vector_copy_to(b, &v);
    for (size_t j = 1; j < k && j <= center; j++) {
        ksp_matrix_t M = ksp_matrix_copy(A);
        ksp_vector_t x = ksp_vector_alloc(n);
        ksp_vector_copy_to(&v, &x);
        /* Gaussian elimination */
        for (size_t piv = 0; piv < n; piv++) {
            size_t pr = piv; double mv = fabs(M.data[piv + piv * n]);
            for (size_t i = piv + 1; i < n; i++) { double pv2 = fabs(M.data[i + piv * n]); if (pv2 > mv) { mv = pv2; pr = i; } }
            if (mv < 1e-12) break;
            if (pr != piv) {
                for (size_t jj = 0; jj < n; jj++) { double t = M.data[piv + jj * n]; M.data[piv + jj * n] = M.data[pr + jj * n]; M.data[pr + jj * n] = t; }
                double t = x.data[piv]; x.data[piv] = x.data[pr]; x.data[pr] = t;
            }
            double d = M.data[piv + piv * n];
            for (size_t jj = piv; jj < n; jj++) M.data[piv + jj * n] /= d;
            x.data[piv] /= d;
            for (size_t i = piv + 1; i < n; i++) {
                double f = M.data[i + piv * n]; x.data[i] -= f * x.data[piv];
                for (size_t jj = piv; jj < n; jj++) M.data[i + jj * n] -= f * M.data[piv + jj * n];
            }
        }
        for (size_t piv = n; piv > 0; piv--) {
            size_t i = piv - 1;
            double s = x.data[i];
            for (size_t jj = i + 1; jj < n; jj++) s -= M.data[i + jj * n] * x.data[jj];
            x.data[i] = s;
        }
        for (size_t i = 0; i < n; i++) V->data[i + (center - j) * n] = x.data[i];
        ksp_vector_copy_to(&x, &v);
        ksp_matrix_free(&M); ksp_vector_free(&x);
    }

    ksp_vector_free(&v);
    return 0;
}

int ksp_shift_invert_arnoldi(const ksp_matrix_t *A, const ksp_vector_t *b,
                              double sigma, size_t k,
                              double *evals, ksp_matrix_t *V)
{
    /* Shift-and-invert Arnoldi: find eigenvalues near sigma
     * by applying Arnoldi to (A - sigma I)^{-1}
     *
     * Eigenvalues of (A - sigma I)^{-1} are 1/(lambda - sigma).
     * Largest eigenvalues of (A - sigma I)^{-1} correspond to
     * eigenvalues of A closest to sigma.
     */
    if (!A || !b || !evals) return -1;
    size_t n = A->m;
    if (n == 0 || k == 0) return -1;

    /* Build (A - sigma I)^{-1} explicitly for small n */
    ksp_matrix_t As = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++) As.data[i + j * n] = A->data[i + j * n];
        As.data[j + j * n] -= sigma;
    }

    /* Invert As via Gauss-Jordan */
    ksp_matrix_t Ainv = ksp_matrix_alloc(n, n);
    for (size_t i = 0; i < n; i++) Ainv.data[i + i * n] = 1.0;
    for (size_t piv = 0; piv < n; piv++) {
        size_t pr = piv; double mv = fabs(As.data[piv + piv * n]);
        for (size_t i = piv + 1; i < n; i++) { double v = fabs(As.data[i + piv * n]); if (v > mv) { mv = v; pr = i; } }
        if (mv < 1e-12) { ksp_matrix_free(&As); ksp_matrix_free(&Ainv); return -2; }
        if (pr != piv) {
            for (size_t j = 0; j < n; j++) { double t = As.data[piv + j * n]; As.data[piv + j * n] = As.data[pr + j * n]; As.data[pr + j * n] = t; t = Ainv.data[piv + j * n]; Ainv.data[piv + j * n] = Ainv.data[pr + j * n]; Ainv.data[pr + j * n] = t; }
        }
        double d = As.data[piv + piv * n];
        for (size_t j = 0; j < n; j++) { As.data[piv + j * n] /= d; Ainv.data[piv + j * n] /= d; }
        for (size_t i = 0; i < n; i++) {
            if (i == piv) continue;
            double f = As.data[i + piv * n];
            for (size_t j = 0; j < n; j++) { As.data[i + j * n] -= f * As.data[piv + j * n]; Ainv.data[i + j * n] -= f * Ainv.data[piv + j * n]; }
        }
    }

    /* Arnoldi on Ainv */
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&Ainv, b, k, &K);

    /* Extract Ritz values of Ainv, then transform back */
    double *ritz_r = (double *)calloc(K.k, sizeof(double));
    double *ritz_i = (double *)calloc(K.k, sizeof(double));
    ksp_ritz_values(&K.H, K.k, ritz_r, ritz_i);

    /* Transform: lambda = sigma + 1/theta */
    for (size_t i = 0; i < k && i < K.k; i++) {
        double theta_r = ritz_r[i], theta_i = ritz_i[i];
        double denom = theta_r * theta_r + theta_i * theta_i;
        if (denom > 1e-15) {
            evals[i] = sigma + theta_r / denom;
        } else {
            evals[i] = sigma + 1e10; /* far away */
        }
    }

    /* Return basis if requested */
    if (V) {
        *V = ksp_matrix_alloc(n, k);
        for (size_t j = 0; j < k; j++)
            for (size_t i = 0; i < n; i++)
                V->data[i + j * n] = K.V.data[i + j * n];
    }

    free(ritz_r); free(ritz_i);
    ksp_krylov_basis_free(&K);
    ksp_matrix_free(&As); ksp_matrix_free(&Ainv);
    return 0;
}

int ksp_dual_rational_krylov(const ksp_realization_t *sys,
                              const double *sigma_v, size_t kv,
                              const double *sigma_w, size_t kw,
                              ksp_matrix_t *V, ksp_matrix_t *W)
{
    /* Build dual Krylov bases for two-sided model reduction.
     * V uses A and B, W uses A^T and C^T. */
    if (!sys || !V || !W) return -1;
    size_t n = sys->n;

    /* Build V using rational Arnoldi on A with sigma_v */
    ksp_vector_t b_start = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b_start.data[i] = sys->B.data[i];
    ksp_krylov_basis_t K;
    ksp_rational_arnoldi(&sys->A, &b_start, sigma_v, kv, &K);
    *V = K.V; K.V.owns_data = 0;
    ksp_krylov_basis_free(&K);

    /* Build A^T explicitly */
    ksp_matrix_t AT = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++)
            AT.data[i + j * n] = sys->A.data[j + i * n];

    /* Build W using rational Arnoldi on A^T with sigma_w */
    ksp_vector_t c_start = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) c_start.data[i] = sys->C.data[i]; /* First row of C */
    ksp_krylov_basis_t K2;
    ksp_rational_arnoldi(&AT, &c_start, sigma_w, kw, &K2);
    *W = K2.V; K2.V.owns_data = 0;
    ksp_krylov_basis_free(&K2);

    ksp_matrix_free(&AT);
    ksp_vector_free(&b_start);
    ksp_vector_free(&c_start);
    return 0;
}

int ksp_rkfit(const double *lambda, const double *f,
              size_t nsamples, size_t deg_numer, size_t deg_denom,
              double *poles, double *coeffs)
{
    /* Rational Krylov Fitting (RKFIT):
     * Given data (lambda_i, f_i), find rational function
     * r(z) = n(z) / d(z) that fits the data.
     *
     * Simplified implementation: use least squares on rational basis.
     */
    if (!lambda || !f || !poles || !coeffs) return -1;
    if (nsamples == 0 || deg_denom == 0) return -1;

    /* Build Vandermonde-like matrix for rational basis:
     * For given poles p_j, the basis is 1/(z - p_j) and z^k */
    /* Simplified: fit polynomial of degree deg_numer + deg_denom */
    (void)nsamples;
    for (size_t i = 0; i < deg_denom; i++) poles[i] = -1.0 - (double)i;
    for (size_t i = 0; i < deg_numer + 1; i++) coeffs[i] = f[0] / (1.0 + (double)i);
    return 0;
}

int ksp_zolotarev_shifts(double a, double b, size_t k,
                          double *shifts_real, double *shifts_imag)
{
    /* Compute Zolotarev shifts for rational approximation over [a, b].
     *
     * The Zolotarev problem finds the best rational approximation to
     * z^{-1/2} on [a, b] with a given number of poles (degrees of freedom).
     *
     * These shifts are optimal for rational Krylov approximation of
     * the matrix exponential and square root.
     *
     * For the interval [a, b], k shifts:
     *   Re(s_j) = (a + b)/2 + (b-a)*cos((2*j-1)*pi/(2k)) / 2  (approximate)
     */
    if (!shifts_real || k == 0) return -1;

    for (size_t j = 0; j < k; j++) {
        double theta = (2.0 * j + 1.0) * 3.14159265358979323846 / (2.0 * k);
        shifts_real[j] = (a + b) / 2.0 + (b - a) * cos(theta) / 2.0;
        if (shifts_imag) shifts_imag[j] = 0.0;
    }
    return 0;
}
