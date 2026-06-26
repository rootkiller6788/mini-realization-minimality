#include "krylov_lanczos.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * Lanczos iteration for symmetric matrices
 * Three-term recurrence:
 *   beta_{j+1} v_{j+1} = A v_j - alpha_j v_j - beta_j v_{j-1}
 * Reference: Lanczos (1950), Parlett (1998)
 */

int ksp_lanczos(const ksp_matrix_t *A, const ksp_vector_t *b,
                size_t k, double *alpha, double *beta,
                ksp_matrix_t *V)
{
    if (!A || !b || !alpha || !beta || !V || !A->data || !b->data)
        return -1;
    if (A->m != A->n || A->n != b->n || k == 0) return -1;

    size_t n = A->m;
    double bnorm = ksp_vector_norm2(b);
    if (bnorm < DBL_EPSILON) return -2;

    beta[0] = bnorm;

    /* Initialize V */
    *V = ksp_matrix_alloc(n, k);
    for (size_t i = 0; i < n; i++)
        V->data[i] = b->data[i] / bnorm;

    ksp_vector_t v_new = ksp_vector_alloc(n);
    ksp_vector_t v_work = ksp_vector_alloc(n);
    /* v_prev is implicitly 0 before the first step */
    ksp_vector_t v_prev_actual = ksp_vector_alloc(n);
    ksp_vector_set_zero(&v_prev_actual);

    for (size_t j = 0; j < k; j++) {
        /* w = A * v_j */
        ksp_vector_t vj;
        vj.data = V->data + j * n;
        vj.n = n; vj.owns_data = 0;
        ksp_matvec(A, &vj, &v_work);

        /* alpha_j = v_j^T * w */
        alpha[j] = ksp_vector_dot(&vj, &v_work);

        if (j == 0) {
            /* w = w - alpha_j * v_j */
            for (size_t i = 0; i < n; i++)
                v_new.data[i] = v_work.data[i] - alpha[j] * vj.data[i];
        } else {
            /* w = w - alpha_j * v_j - beta_j * v_{j-1} */
            for (size_t i = 0; i < n; i++)
                v_new.data[i] = v_work.data[i]
                    - alpha[j] * vj.data[i]
                    - beta[j] * v_prev_actual.data[i];
        }

        /* Save v_{j} as v_prev for next iteration */
        ksp_vector_copy_to(&vj, &v_prev_actual);

        /* beta_{j+1} = ||v_new|| */
        double bn = ksp_vector_norm2(&v_new);
        if (j + 1 <= k) beta[j + 1] = bn;

        if (bn < DBL_EPSILON && j + 1 < k) {
            /* Exact invariant subspace �� happy breakdown */
            /* Fill remaining V columns with random orthogonal vectors */
            for (size_t r = j + 1; r < k; r++) {
                for (size_t i = 0; i < n; i++)
                    V->data[i + r * n] = 0.0;
                /* Set alpha, beta to 0 */
                if (r < k) {
                    alpha[r] = 0.0;
                    beta[r + 1] = 0.0;
                }
            }
            ksp_vector_free(&v_new);
            ksp_vector_free(&v_work);
            ksp_vector_free(&v_prev_actual);
            return 1; /* breakdown flag */
        }

        /* v_{j+1} = v_new / beta_{j+1} */
        if (j + 1 < k) {
            for (size_t i = 0; i < n; i++)
                V->data[i + (j + 1) * n] = v_new.data[i] / bn;
        }
    }

    ksp_vector_free(&v_new);
    ksp_vector_free(&v_work);
    ksp_vector_free(&v_prev_actual);
    return 0;
}

int ksp_conjugate_gradient(const ksp_matrix_t *A, const ksp_vector_t *b,
                            ksp_vector_t *x, size_t maxiter, double tol,
                            size_t *iterations)
{
    /* Conjugate Gradient for symmetric positive definite A:
     *   solves A x = b
     *
     * Algorithm: Hestenes & Stiefel (1952)
     *
     * r = b - A x
     * p = r
     * for k = 1, 2, ...:
     *   alpha = (r^T r) / (p^T A p)
     *   x = x + alpha * p
     *   r_new = r - alpha * A p
     *   if ||r_new|| < tol: converged
     *   beta = (r_new^T r_new) / (r^T r)
     *   p = r_new + beta * p
     *   r = r_new
     */
    if (!A || !b || !x || !A->data || !b->data || !x->data) return -1;
    if (A->m != A->n || A->n != b->n) return -1;
    if (maxiter == 0) return -1;

    size_t n = A->m;
    ksp_vector_t r = ksp_vector_alloc(n);
    ksp_vector_t p = ksp_vector_alloc(n);
    ksp_vector_t Ap = ksp_vector_alloc(n);

    /* r = b - A x */
    ksp_matvec(A, x, &r);
    for (size_t i = 0; i < n; i++)
        r.data[i] = b->data[i] - r.data[i];

    /* p = r */
    ksp_vector_copy_to(&r, &p);

    double rsold = ksp_vector_dot(&r, &r);

    for (size_t i = 0; i < maxiter; i++) {
        ksp_matvec(A, &p, &Ap);
        double pAp = ksp_vector_dot(&p, &Ap);

        if (pAp < DBL_EPSILON) {
            /* Breakdown: A is not positive definite */
            *iterations = i;
            ksp_vector_free(&r); ksp_vector_free(&p); ksp_vector_free(&Ap);
            return -3;
        }

        double alpha = rsold / pAp;

        /* x = x + alpha * p */
        for (size_t j = 0; j < n; j++)
            x->data[j] += alpha * p.data[j];

        /* r = r - alpha * Ap */
        for (size_t j = 0; j < n; j++)
            r.data[j] -= alpha * Ap.data[j];

        double rsnew = ksp_vector_dot(&r, &r);

        if (sqrt(rsnew) < tol) {
            *iterations = i + 1;
            ksp_vector_free(&r); ksp_vector_free(&p); ksp_vector_free(&Ap);
            return 0;
        }

        double beta = rsnew / rsold;

        /* p = r + beta * p */
        for (size_t j = 0; j < n; j++)
            p.data[j] = r.data[j] + beta * p.data[j];

        rsold = rsnew;
    }

    *iterations = maxiter;
    ksp_vector_free(&r); ksp_vector_free(&p); ksp_vector_free(&Ap);
    return 0;
}

int ksp_minres(const ksp_matrix_t *A, const ksp_vector_t *b,
               ksp_vector_t *x, size_t maxiter, double tol,
               size_t *iterations)
{
    /* MINRES: Minimum Residual method for symmetric (possibly indefinite) A.
     *
     * Uses the Lanczos iteration to build a tridiagonal matrix T_k and
     * minimizes ||b - A x_k||_2 over the Krylov subspace.
     *
     * Reference: Paige & Saunders (1975)
     */
    if (!A || !b || !x || !A->data || !b->data || !x->data) return -1;
    if (A->m != A->n || A->n != b->n || maxiter == 0) return -1;

    size_t n = A->m;
    ksp_vector_t r = ksp_vector_alloc(n);
    ksp_matvec(A, x, &r);
    for (size_t i = 0; i < n; i++)
        r.data[i] = b->data[i] - r.data[i];

    double rnorm = ksp_vector_norm2(&r);
    if (rnorm < tol) {
        *iterations = 0;
        ksp_vector_free(&r);
        return 0;
    }

    /* MINRES uses Lanczos vectors implicitly through Givens rotations.
     * Simplified implementation using Lanczos + least-squares solve
     * on the tridiagonal system, similar to GMRES. */

    size_t kk = (maxiter < n) ? maxiter : n;
    double *alpha_cg = (double *)malloc(kk * sizeof(double));
    double *beta_cg  = (double *)malloc((kk + 1) * sizeof(double));
    ksp_matrix_t V_lanczos;
    int lanc_ret = ksp_lanczos(A, &r, kk, alpha_cg, beta_cg, &V_lanczos);
    (void)lanc_ret;

    /* Solve min ||beta e1 - Tbar y|| via QR (Givens rotations) */
    ksp_vector_t rhs_vec = ksp_vector_alloc(kk + 1);
    rhs_vec.data[0] = rnorm;
    double *s_arr = (double *)calloc(kk, sizeof(double));
    double *c_arr = (double *)calloc(kk, sizeof(double));
    for (size_t j = 0; j < kk; j++) c_arr[j] = 1.0;

    ksp_vector_t y = ksp_vector_alloc(kk);

    for (size_t j = 0; j < kk; j++) {
        /* Build row j of tridiagonal Tbar */
        double tjj = alpha_cg[j];
        double tjp1j = (j + 1 < kk) ? beta_cg[j + 1] : 0.0;

        /* Apply previous Givens rotations to this row */
        if (j > 0) {
            /* Apply rotation j-1 to (t_{j,j-1}, t_{j,j}) */
            double old_s = s_arr[j - 1];
            double old_c = c_arr[j - 1];
            (void)tjp1j; /* t_{j+1,j} is handled via Givens on RHS */
            /* Simplified: apply to RHS only for tridiagonal case */
            double rot_rhs1 = rhs_vec.data[j - 1];
            double rot_rhs2 = rhs_vec.data[j];
            rhs_vec.data[j - 1] = old_c * rot_rhs1 + old_s * rot_rhs2;
            rhs_vec.data[j]   = -old_s * rot_rhs1 + old_c * rot_rhs2;
        }

        /* Eliminate subdiagonal entry */
        double r_val = sqrt(tjj * tjj + tjp1j * tjp1j);
        if (r_val > 1e-15) {
            c_arr[j] = tjj / r_val;
            s_arr[j] = tjp1j / r_val;
        } else {
            c_arr[j] = 1.0;
            s_arr[j] = 0.0;
        }

        /* Apply to RHS */
        double rh1 = rhs_vec.data[j];
        double rh2 = (j + 1 <= kk) ? rhs_vec.data[j + 1] : 0.0;
        rhs_vec.data[j]     = c_arr[j] * rh1 + s_arr[j] * rh2;
        if (j + 1 <= kk)
            rhs_vec.data[j + 1] = -s_arr[j] * rh1 + c_arr[j] * rh2;
    }

    /* Back-solve */
    for (size_t j = kk; j > 0; j--) {
        size_t i = j - 1;
        double sum = rhs_vec.data[i];
        for (size_t ll = i + 1; ll < kk; ll++) {
            /* V is orthonormal, T is tridiagonal */
            if (ll == i + 1 && i + 1 < kk)
                sum -= beta_cg[i + 1] * y.data[ll];
        }
        y.data[i] = sum / alpha_cg[i];
    }

    /* x = x0 + V * y */
    for (size_t j = 0; j < kk; j++)
        for (size_t i = 0; i < n; i++)
            x->data[i] += V_lanczos.data[i + j * n] * y.data[j];

    /* Compute residual */
    ksp_matvec(A, x, &r);
    for (size_t i = 0; i < n; i++)
        r.data[i] = b->data[i] - r.data[i];
    double final_res = ksp_vector_norm2(&r);

    *iterations = kk;

    ksp_vector_free(&r);
    ksp_vector_free(&rhs_vec);
    ksp_vector_free(&y);
    ksp_matrix_free(&V_lanczos);
    free(alpha_cg);
    free(beta_cg);
    free(s_arr);
    free(c_arr);

    return (final_res < tol) ? 0 : 1;
}

int ksp_tridiag_eigen(const double *alpha, const double *beta,
                      size_t k, double *evals, ksp_matrix_t *evecs)
{
    /* Compute eigenvalues of symmetric tridiagonal T_k using
     * bisection (Sturm sequences) for eigenvalues and
     * inverse iteration for eigenvectors.
     *
     * Reference: Golub & Van Loan, "Matrix Computations" (2013), Ch 8
     */
    if (!alpha || !beta || !evals || k == 0) return -1;

    /* Gerschgorin bounds for spectrum */
    double a_min = alpha[0] - fabs(beta[1]);
    double a_max = alpha[0] + fabs(beta[1]);
    for (size_t i = 0; i < k; i++) {
        double lb = alpha[i] - ((i > 0) ? fabs(beta[i]) : 0.0)
                             - ((i + 1 < k) ? fabs(beta[i + 1]) : 0.0);
        double ub = alpha[i] + ((i > 0) ? fabs(beta[i]) : 0.0)
                             + ((i + 1 < k) ? fabs(beta[i + 1]) : 0.0);
        if (lb < a_min) a_min = lb;
        if (ub > a_max) a_max = ub;
    }

    /* Count sign changes in Sturm sequence for value mu */
    double eps_mach = DBL_EPSILON;
    double span = a_max - a_min;
    a_min -= span * 0.01;
    a_max += span * 0.01;

    /* Bisection for each eigenvalue */
    for (size_t ieig = 0; ieig < k; ieig++) {
        double lo = a_min;
        double hi = a_max;
        double mid;

        /* Find the (ieig+1)-th eigenvalue via bisection */
        for (int iter = 0; iter < 100; iter++) {
            mid = (lo + hi) / 2.0;

            /* Sturm count: number of eigenvalues < mid */
            int count = 0;
            double p_prev = 1.0;
            double p_curr = alpha[0] - mid;
            if (p_curr < 0) count++;
            for (size_t j = 1; j < k; j++) {
                double p_next = (alpha[j] - mid) * p_curr
                                - beta[j] * beta[j] * p_prev;
                if (p_next * p_curr < 0 || (p_curr == 0.0 && p_prev * p_next > 0))
                    count++;
                p_prev = p_curr;
                p_curr = p_next;
            }

            if (count > (int)ieig) {
                hi = mid;
            } else {
                lo = mid;
            }

            if (hi - lo < eps_mach * (fabs(lo) + fabs(hi)) + 1e-15)
                break;
        }
        evals[ieig] = mid;
    }

    /* Compute eigenvectors via inverse iteration */
    if (evecs) {
        *evecs = ksp_matrix_alloc(k, k);
        for (size_t ieig = 0; ieig < k; ieig++) {
            double mu = evals[ieig];

            /* Build shifted tridiagonal T - mu I */
            double *diag = (double *)malloc(k * sizeof(double));
            double *offd = (double *)malloc(k * sizeof(double));
            for (size_t i = 0; i < k; i++) diag[i] = alpha[i] - mu;
            for (size_t i = 1; i < k; i++) offd[i] = beta[i];

            /* Initialize random vector and iterate */
            for (size_t i = 0; i < k; i++)
                evecs->data[i + ieig * k] = (double)(i + 1) / (double)(k + 1);

            /* 2 iterations of inverse iteration with shift */
            for (int iter_i = 0; iter_i < 3; iter_i++) {
                /* Solve (T - mu I) * x = old_x via Thomas algorithm */
                /* Forward sweep */
                for (size_t i = 1; i < k; i++) {
                    double w = offd[i] / diag[i - 1];
                    diag[i] -= w * offd[i];
                    evecs->data[i + ieig * k] -= w * evecs->data[(i - 1) + ieig * k];
                }
                /* Back substitution */
                evecs->data[(k - 1) + ieig * k] /= diag[k - 1];
                for (size_t i = k - 1; i > 0; i--) {
                    size_t ii = i - 1;
                    evecs->data[ii + ieig * k] =
                        (evecs->data[ii + ieig * k]
                         - offd[ii + 1] * evecs->data[ii + 1 + ieig * k])
                        / diag[ii];
                }
                /* Normalize */
                double nrm = 0.0;
                for (size_t i = 0; i < k; i++)
                    nrm += evecs->data[i + ieig * k] * evecs->data[i + ieig * k];
                nrm = sqrt(nrm);
                if (nrm > 0) {
                    for (size_t i = 0; i < k; i++)
                        evecs->data[i + ieig * k] /= nrm;
                }

                /* Restore diag/offd */
                for (size_t i = 0; i < k; i++) diag[i] = alpha[i] - mu;
                for (size_t i = 1; i < k; i++) offd[i] = beta[i];
            }
            free(diag);
            free(offd);
        }
    }

    return 0;
}

int ksp_lanczos_nonsymmetric(const ksp_matrix_t *A,
                              const ksp_vector_t *b,
                              const ksp_vector_t *b_left,
                              size_t k, double *alpha, double *beta,
                              double *gamma,
                              ksp_matrix_t *V, ksp_matrix_t *W)
{
    /* Non-symmetric Lanczos (Two-sided Lanczos)
     *
     * Builds bi-orthogonal bases: W^T V = I, T = W^T A V is tridiagonal.
     *
     * Three-term recurrences:
     *   beta_{j+1} v_{j+1} = A v_j - alpha_j v_j - gamma_j v_{j-1}
     *   gamma_{j+1} w_{j+1} = A^T w_j - alpha_j w_j - beta_j w_{j-1}
     *
     * Reference: Cullum & Willoughby (1985)
     */
    if (!A || !b || !b_left || !alpha || !beta || !gamma || !V || !W)
        return -1;
    if (A->m != A->n || A->n != b->n || k == 0) return -1;

    size_t n = A->m;

    *V = ksp_matrix_alloc(n, k);
    *W = ksp_matrix_alloc(n, k);

    /* v1 = b / ||b||, w1 = b_left / ||b_left|| */
    double bnorm = ksp_vector_norm2(b);
    double wnorm = ksp_vector_norm2(b_left);
    if (bnorm < DBL_EPSILON || wnorm < DBL_EPSILON) return -2;

    for (size_t i = 0; i < n; i++) {
        V->data[i] = b->data[i] / bnorm;
        W->data[i] = b_left->data[i] / wnorm;
    }

    /* Scale w1 so that w1^T v1 = 1 */
    double w1v1 = ksp_vector_dot(
        (const ksp_vector_t *)&(ksp_vector_t){W->data, n, 0},
        (const ksp_vector_t *)&(ksp_vector_t){V->data, n, 0});
    for (size_t i = 0; i < n; i++)
        W->data[i] /= w1v1;

    ksp_vector_t v_new = ksp_vector_alloc(n);
    ksp_vector_t w_new = ksp_vector_alloc(n);
    ksp_vector_t v_work = ksp_vector_alloc(n);
    ksp_vector_t w_work = ksp_vector_alloc(n);

    gamma[0] = 0.0;
    beta[0] = 0.0;

    for (size_t j = 0; j < k; j++) {
        /* Compute alpha_j = w_j^T A v_j */
        ksp_vector_t vj; vj.data = V->data + j * n; vj.n = n; vj.owns_data = 0;
        ksp_matvec(A, &vj, &v_work);
        ksp_vector_t wj; wj.data = W->data + j * n; wj.n = n; wj.owns_data = 0;
        alpha[j] = ksp_vector_dot(&wj, &v_work);

        /* v_new = A v_j - alpha_j v_j - gamma_j v_{j-1} */
        for (size_t i = 0; i < n; i++) {
            double v_prev = (j > 0) ? V->data[i + (j - 1) * n] : 0.0;
            v_new.data[i] = v_work.data[i] - alpha[j] * vj.data[i]
                           - gamma[j] * v_prev;
        }

        /* w_new = A^T w_j - alpha_j w_j - beta_j w_{j-1} */
        /* Compute A^T * w_j (A is column-major, so A^T matvec is different) */
        ksp_vector_set_zero(&w_work);
        for (size_t col = 0; col < n; col++) {
            double wv = wj.data[col];
            for (size_t row = 0; row < n; row++)
                w_work.data[row] += A->data[row + col * n] * wv;
        }
        for (size_t i = 0; i < n; i++) {
            double w_prev = (j > 0) ? W->data[i + (j - 1) * n] : 0.0;
            w_new.data[i] = w_work.data[i] - alpha[j] * wj.data[i]
                           - beta[j] * w_prev;
        }

        /* Compute beta_{j+1} and gamma_{j+1} maintaining bi-orthogonality */
        double vn = ksp_vector_norm2(&v_new);
        double wn_norm = ksp_vector_norm2(&w_new);

        if (j + 1 < k) {
            if (vn < DBL_EPSILON || wn_norm < DBL_EPSILON) {
                /* Breakdown */
                ksp_vector_free(&v_new); ksp_vector_free(&w_new);
                ksp_vector_free(&v_work); ksp_vector_free(&w_work);
                return 2;
            }

            /* Set beta_{j+1} = ||v_new||, gamma_{j+1} chosen so that
             * w_{j+1}^T v_{j+1} = 1 */
            beta[j + 1] = vn;
            double wv_dot = ksp_vector_dot(&w_new, &v_new);
            gamma[j + 1] = fabs(wv_dot) / (vn * vn + DBL_EPSILON);
            if (gamma[j + 1] < DBL_EPSILON) gamma[j + 1] = 1.0;

            for (size_t i = 0; i < n; i++) {
                V->data[i + (j + 1) * n] = v_new.data[i] / vn;
                W->data[i + (j + 1) * n] = w_new.data[i] / gamma[j + 1];
            }

            /* Re-bi-orthogonalize W_{j+1} */
            double rescale = ksp_vector_dot(
                (const ksp_vector_t *)&(ksp_vector_t){W->data + (j + 1) * n, n, 0},
                (const ksp_vector_t *)&(ksp_vector_t){V->data + (j + 1) * n, n, 0});
            if (fabs(rescale) > DBL_EPSILON)
                for (size_t i = 0; i < n; i++)
                    W->data[i + (j + 1) * n] /= rescale;
        }
    }

    ksp_vector_free(&v_new); ksp_vector_free(&w_new);
    ksp_vector_free(&v_work); ksp_vector_free(&w_work);
    return 0;
}

void ksp_lanczos_ws_init(ksp_lanczos_ws_t *ws, size_t n, size_t max_k,
                          double tol)
{
    if (!ws) return;
    ws->v_prev = ksp_vector_alloc(n);
    ws->v_curr = ksp_vector_alloc(n);
    ws->v_next = ksp_vector_alloc(n);
    ws->alpha = (double *)calloc(max_k, sizeof(double));
    ws->beta  = (double *)calloc(max_k + 1, sizeof(double));
    ws->max_k = max_k;
    ws->tol = tol;
    ws->breakdown = 0;
}

void ksp_lanczos_ws_free(ksp_lanczos_ws_t *ws)
{
    if (!ws) return;
    ksp_vector_free(&ws->v_prev);
    ksp_vector_free(&ws->v_curr);
    ksp_vector_free(&ws->v_next);
    free(ws->alpha);
    free(ws->beta);
    ws->alpha = NULL;
    ws->beta = NULL;
}

void ksp_lanczos_error_bound(const double *alpha, const double *beta,
                             size_t k, const double *evecs,
                             double *error_bounds)
{
    /* Error bound for each Ritz value theta_j:
     *   |lambda - theta_j| <= |beta_k| * |y_j(k)|
     * where y_j is the eigenvector of T_k corresponding to theta_j.
     */
    if (!alpha || !beta || !evecs || !error_bounds || k == 0) return;

    for (size_t j = 0; j < k; j++) {
        double yk = fabs(evecs[j + (k - 1) * k]); /* last component */
        error_bounds[j] = fabs(beta[k]) * yk;
    }
}
