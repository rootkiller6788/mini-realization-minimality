#include "pod_core.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ============================================================================
 * POD Utility — Linear Algebra Backend
 *
 * Core numerical methods: SVD, eigendecomposition, QR, Gram-Schmidt,
 * matrix/vector operations, random number generation.
 *
 * References:
 *   Golub & Van Loan (2013) — Matrix Computations, 4th ed.
 *   Demmel & Kahan (1990) — Accurate SVD
 * ============================================================================ */

/* --------------------------------------------------------------------------
 * SVD via Method of Snapshots (Sirovich, 1987)
 *
 * For X (n×m) with n ≫ m:
 *   1. C = X^T X (m×m)             O(n m²)
 *   2. C = V Λ V^T                 O(m³)
 *   3. σ_i = √λ_i
 *   4. U = X V Σ^{-1}              O(n m²)
 * -------------------------------------------------------------------------- */
SVDecomposition* pod_svd_method_of_snapshots(const double** X, int n, int m) {
    if (!X || n <= 0 || m <= 0) return NULL;

    /* Build correlation matrix C = X^T X */
    double** C = pod_mat_alloc(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += X[i][k] * X[j][k];
            C[i][j] = sum;
        }

    /* Eigendecomposition of symmetric C */
    double* lambda = (double*)malloc((size_t)m * sizeof(double));
    double** V = pod_mat_alloc(m, m);
    pod_eigen_symm((const double**)C, m, lambda, V);
    pod_mat_free(C, m);

    /* Sort eigenvalues/eigenvectors descending */
    for (int i = 0; i < m - 1; i++) {
        int max_j = i;
        for (int j = i + 1; j < m; j++)
            if (lambda[j] > lambda[max_j]) max_j = j;
        if (max_j != i) {
            double tmp = lambda[i]; lambda[i] = lambda[max_j]; lambda[max_j] = tmp;
            for (int k = 0; k < m; k++) {
                double tv = V[k][i]; V[k][i] = V[k][max_j]; V[k][max_j] = tv;
            }
        }
    }

    /* Compute singular values and rank */
    double* sigma = (double*)malloc((size_t)m * sizeof(double));
    int rank = 0;
    for (int i = 0; i < m; i++) {
        if (lambda[i] > 1e-14) {
            sigma[i] = sqrt(lambda[i]);
            rank++;
        } else {
            sigma[i] = 0.0;
        }
    }

    /* Compute U = X V Sigma^{-1} */
    double** U = pod_mat_alloc(n, m);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < rank; j++) {
            double sum = 0.0;
            for (int k = 0; k < m; k++)
                sum += X[k][i] * V[k][j];
            U[i][j] = sum / sigma[j];
        }

    /* Fill remaining U columns with zeros */
    for (int i = 0; i < n; i++)
        for (int j = rank; j < m; j++)
            U[i][j] = 0.0;

    double** Vt = pod_mat_alloc(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            Vt[i][j] = V[j][i];

    SVDecomposition* svd = (SVDecomposition*)calloc(1, sizeof(SVDecomposition));
    svd->U = U; svd->S = sigma; svd->Vt = Vt;
    svd->n = n; svd->m = m; svd->rank = rank;

    pod_mat_free(V, m);
    free(lambda);
    return svd;
}

/* --------------------------------------------------------------------------
 * Economy SVD via QR + Jacobi
 * X = Q R, then SVD(R) = Ur S Vt, then U = Q Ur
 * -------------------------------------------------------------------------- */
SVDecomposition* pod_svd_economy(const double** X, int n, int m) {
    if (n < m) {
        /* If n < m, just use method of snapshots */
        return pod_svd_method_of_snapshots(X, n, m);
    }
    /* QR factorization of X */
    double** Xcopy = pod_mat_alloc(n, m);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            Xcopy[i][j] = X[j][i]; /* Transpose for column-major QR */

    double** Q = pod_mat_alloc(n, m);
    double** R = pod_mat_alloc(m, m);
    pod_qr_householder(Xcopy, n, m, Q, R);
    pod_mat_free(Xcopy, n);

    /* SVD of small R (m×m) via eigendecomposition of R^T R */
    double** RtR = pod_mat_alloc(m, m);
    pod_mat_mul_at_b((const double**)R, (const double**)R, RtR, m, m, m);

    double* lambda = (double*)malloc((size_t)m * sizeof(double));
    double** Vr = pod_mat_alloc(m, m);
    pod_eigen_symm((const double**)RtR, m, lambda, Vr);
    pod_mat_free(RtR, m);

    /* Sort */
    for (int i = 0; i < m - 1; i++) {
        int maxj = i;
        for (int j = i + 1; j < m; j++)
            if (lambda[j] > lambda[maxj]) maxj = j;
        if (maxj != i) {
            double t = lambda[i]; lambda[i] = lambda[maxj]; lambda[maxj] = t;
            for (int k = 0; k < m; k++) {
                double tv = Vr[k][i]; Vr[k][i] = Vr[k][maxj]; Vr[k][maxj] = tv;
            }
        }
    }

    double* sigma = (double*)malloc((size_t)m * sizeof(double));
    int rank = 0;
    for (int i = 0; i < m; i++) {
        sigma[i] = (lambda[i] > 1e-14) ? sqrt(lambda[i]) : 0.0;
        if (sigma[i] > 1e-14) rank++;
    }

    /* Ur = R Vr Sigma^{-1} */
    double** Ur = pod_mat_alloc(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < rank; j++) {
            double sum = 0.0;
            for (int k = 0; k < m; k++)
                sum += R[i][k] * Vr[k][j];
            Ur[i][j] = sum / sigma[j];
        }
    for (int i = 0; i < m; i++)
        for (int j = rank; j < m; j++)
            Ur[i][j] = 0.0;

    /* U = Q Ur */
    double** U = pod_mat_alloc(n, m);
    pod_mat_mul((const double**)Q, (const double**)Ur, U, n, m, m);

    double** Vt = pod_mat_alloc(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            Vt[i][j] = Vr[j][i];

    SVDecomposition* svd = (SVDecomposition*)calloc(1, sizeof(SVDecomposition));
    svd->U = U; svd->S = sigma; svd->Vt = Vt;
    svd->n = n; svd->m = m; svd->rank = rank;

    pod_mat_free(Q, n); pod_mat_free(R, m);
    pod_mat_free(Ur, m); pod_mat_free(Vr, m);
    free(lambda);
    return svd;
}

SVDecomposition* pod_svd_golub_reinsch(const double** X, int n, int m) {
    return pod_svd_economy(X, n, m);
}

SVDecomposition* pod_svd_truncated(const double** X, int n, int m, int k) {
    SVDecomposition* full = pod_svd_economy(X, n, m);
    if (!full) return NULL;
    if (k >= full->rank) return full;
    full->rank = k;
    return full;
}

SVDecomposition* pod_svd_compute(const double** X, int n, int m) {
    return pod_svd_economy(X, n, m);
}

/* --------------------------------------------------------------------------
 * Eigenvalue Decomposition for Symmetric Matrices (Jacobi Method)
 *
 * Cyclic Jacobi: iteratively zeroes off-diagonal elements via Givens
 * rotations until convergence. Guarantees orthonormal eigenvectors.
 * Complexity: O(m³) for dense, ~3-5 sweeps typically.
 * -------------------------------------------------------------------------- */
/* --------------------------------------------------------------------------
 * Power Iteration with Deflation for Symmetric Matrices
 *
 * Computes all eigenvalues and eigenvectors of a symmetric m×m matrix.
 * Robust for any matrix including rank-deficient and nearly singular.
 *
 * Algorithm:
 *   For i = 1..m:
 *     1. Power iteration to find dominant eigenpair (λ_i, v_i) of deflated A
 *     2. Orthogonalize v_i against previous eigenvectors
 *     3. Deflate: A = A - λ_i · v_i · v_i^T
 *
 * Complexity: O(m³ · n_iter) where n_iter ≈ 30-50 per eigenvalue.
 * For correlation matrices (m ≪ n, typical m ≤ 100), this is fast enough.
 * -------------------------------------------------------------------------- */
void pod_eigen_symm(const double** A, int m, double* evals, double** evecs) {
    int max_iter = 100;
    double tol = 1e-14;

    /* Working copy of A for deflation */
    double** W = pod_mat_alloc(m, m);
    pod_mat_copy(A, W, m, m);

    for (int ieval = 0; ieval < m; ieval++) {
        /* Initialize random vector */
        double* v = (double*)malloc((size_t)m * sizeof(double));
        for (int i = 0; i < m; i++)
            v[i] = pod_rand_normal();

        /* Orthogonalize against previous eigenvectors */
        for (int p = 0; p < ieval; p++) {
            double dot = 0.0;
            for (int i = 0; i < m; i++)
                dot += v[i] * evecs[i][p];
            for (int i = 0; i < m; i++)
                v[i] -= dot * evecs[i][p];
        }

        /* Normalize */
        double nrm = 0.0;
        for (int i = 0; i < m; i++) nrm += v[i] * v[i];
        nrm = sqrt(nrm);
        if (nrm < 1e-30) {
            /* Degenerate: all remaining eigenvalues are zero */
            for (int i = 0; i < m; i++) v[i] = 0.0;
            v[ieval % m] = 1.0;
            /* Orthogonalize again */
            for (int p = 0; p < ieval; p++) {
                double dot = 0.0;
                for (int i = 0; i < m; i++)
                    dot += v[i] * evecs[i][p];
                for (int i = 0; i < m; i++)
                    v[i] -= dot * evecs[i][p];
            }
            nrm = 0.0;
            for (int i = 0; i < m; i++) nrm += v[i] * v[i];
            nrm = sqrt(nrm);
        }
        if (nrm > 1e-30)
            for (int i = 0; i < m; i++) v[i] /= nrm;

        /* Power iteration */
        double lambda = 0.0;
        for (int iter = 0; iter < max_iter; iter++) {
            /* w = W * v */
            double* w = (double*)calloc((size_t)m, sizeof(double));
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    w[i] += W[i][j] * v[j];

            /* Rayleigh quotient: λ = v^T W v */
            lambda = 0.0;
            for (int i = 0; i < m; i++)
                lambda += v[i] * w[i];

            /* Normalize w */
            double w_nrm = 0.0;
            for (int i = 0; i < m; i++) w_nrm += w[i] * w[i];
            w_nrm = sqrt(w_nrm);

            if (w_nrm < 1e-30) {
                lambda = 0.0;
                free(w);
                break;
            }

            /* Convergence check */
            double diff = 0.0;
            for (int i = 0; i < m; i++) {
                double new_vi = w[i] / w_nrm;
                diff += (new_vi - v[i]) * (new_vi - v[i]);
                v[i] = new_vi;
            }
            free(w);

            if (sqrt(diff) < tol) break;
        }

        /* Store eigenvalue and eigenvector */
        evals[ieval] = lambda;
        for (int i = 0; i < m; i++)
            evecs[i][ieval] = v[i];

        /* Deflate: W = W - lambda * v * v^T */
        if (fabs(lambda) > 1e-30) {
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    W[i][j] -= lambda * v[i] * v[j];
        } else {
            /* Zero eigenvalue: deflation would be no-op, but we should
             * remove any remaining structure. Set W to zero. */
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    W[i][j] = 0.0;
        }

        free(v);
    }

    pod_mat_free(W, m);

    /* Sort eigenvalues and eigenvectors descending */
    for (int i = 0; i < m - 1; i++) {
        int max_j = i;
        for (int j = i + 1; j < m; j++)
            if (evals[j] > evals[max_j]) max_j = j;
        if (max_j != i) {
            double tmp = evals[i]; evals[i] = evals[max_j]; evals[max_j] = tmp;
            for (int k = 0; k < m; k++) {
                double tv = evecs[k][i];
                evecs[k][i] = evecs[k][max_j];
                evecs[k][max_j] = tv;
            }
        }
    }
}

void pod_tridiagonalize(const double** A, int m,
                        double** Q, double* diag, double* subdiag) {
    /* Householder tridiagonalization */
    double** H = pod_mat_alloc(m, m);
    pod_mat_copy(A, H, m, m);
    pod_mat_set_identity(Q, m);

    for (int k = 0; k < m - 2; k++) {
        double alpha = 0.0;
        for (int i = k + 1; i < m; i++)
            alpha += H[i][k] * H[i][k];
        alpha = sqrt(alpha);
        if (alpha < 1e-15) continue;

        double beta = alpha * (alpha + fabs(H[k + 1][k]));
        double* v = (double*)calloc((size_t)m, sizeof(double));
        v[k + 1] = H[k + 1][k] + (H[k + 1][k] >= 0 ? alpha : -alpha);
        for (int i = k + 2; i < m; i++) v[i] = H[i][k];

        /* Compute P = I - 2 v v^T / (v^T v) */
        double vtv = 0.0;
        for (int i = 0; i < m; i++) vtv += v[i] * v[i];
        if (vtv < 1e-15) { free(v); continue; }

        /* Apply to H */
        for (int i = 0; i < m; i++) {
            double pv = 0.0;
            for (int j = 0; j < m; j++) pv += H[i][j] * v[j];
            double* Hi = H[i];
            for (int j = 0; j < m; j++) Hi[j] -= 2.0 * pv * v[j] / vtv;
        }
        for (int j = 0; j < m; j++) {
            double pv = 0.0;
            for (int i = 0; i < m; i++) pv += H[i][j] * v[i];
            for (int i = 0; i < m; i++) H[i][j] -= 2.0 * v[i] * pv / vtv;
        }

        /* Accumulate Q */
        for (int i = 0; i < m; i++) {
            double pv = 0.0;
            for (int j = 0; j < m; j++) pv += Q[i][j] * v[j];
            for (int j = 0; j < m; j++) Q[i][j] -= 2.0 * pv * v[j] / vtv;
        }
        free(v);
    }

    for (int i = 0; i < m; i++) {
        diag[i] = H[i][i];
        if (i < m - 1) subdiag[i] = H[i + 1][i];
    }
    pod_mat_free(H, m);
}

void pod_eigen_tridiag(const double* diag, const double* subdiag,
                       int m, double* evals, double** evecs) {
    /* Copy to working arrays */
    double* d = (double*)malloc((size_t)m * sizeof(double));
    double* e = (double*)malloc((size_t)(m - 1) * sizeof(double));
    for (int i = 0; i < m; i++) d[i] = diag[i];
    for (int i = 0; i < m - 1; i++) e[i] = subdiag[i];
    pod_mat_set_identity(evecs, m);

    /* Implicit QL algorithm with Wilkinson shifts */
    for (int l = 0; l < m - 1; l++) {
        int iter = 0;
        while (iter < 30) {
            int mm = m - 1;
            for (; mm > l; mm--) {
                double eps_mach = 1e-15;
                if (fabs(e[mm - 1]) <= eps_mach * (fabs(d[mm - 1]) + fabs(d[mm])))
                    break;
            }
            if (mm == l) break;

            /* Wilkinson shift: handle zero subdiagonal */
            double g, r, s = 1.0, c = 1.0, p = 0.0;
            if (fabs(e[l]) < 1e-30) {
                /* Subdiagonal is zero — matrix is already split */
                g = d[l];
                p = 0.0;
            } else {
                g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                r = sqrt(g * g + 1.0);
                if (g < 0.0) r = -r;
                g = d[mm] - d[l] + e[l] / (g + r);
            }

            for (int i = mm - 1; i >= l; i--) {
                double f = s * e[i];
                double b = c * e[i];
                if (fabs(f) >= fabs(g)) {
                    c = g / f;
                    r = sqrt(c * c + 1.0);
                    e[i + 1] = f * r;
                    s = 1.0 / r;
                    c *= s;
                } else {
                    s = f / g;
                    r = sqrt(s * s + 1.0);
                    e[i + 1] = g * r;
                    c = 1.0 / r;
                    s *= c;
                }
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;

                /* Update eigenvectors */
                for (int k = 0; k < m; k++) {
                    f = evecs[k][i + 1];
                    evecs[k][i + 1] = s * evecs[k][i] + c * f;
                    evecs[k][i] = c * evecs[k][i] - s * f;
                }
            }
            d[l] -= p;
            e[l] = g;
            e[mm - 1] = 0.0;
            iter++;
        }
    }

    /* Sort eigenvalues */
    for (int i = 0; i < m; i++) evals[i] = d[i];
    free(d); free(e);
}

/* --------------------------------------------------------------------------
 * QR Decomposition via Householder Reflections
 * -------------------------------------------------------------------------- */
void pod_qr_householder(double** A, int n, int m,
                        double** Q, double** R) {
    /* Copy A to R */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            R[i][j] = A[i][j];

    pod_mat_set_identity(Q, n);

    for (int k = 0; k < m; k++) {
        /* Compute Householder vector for column k */
        double alpha = 0.0;
        for (int i = k; i < n; i++)
            alpha += R[i][k] * R[i][k];
        alpha = sqrt(alpha);
        if (alpha < 1e-15) continue;

        double v1 = R[k][k] + (R[k][k] >= 0 ? alpha : -alpha);
        double* v = (double*)calloc((size_t)n, sizeof(double));
        v[k] = v1;
        for (int i = k + 1; i < n; i++) v[i] = R[i][k];

        double vtv = 0.0;
        for (int i = 0; i < n; i++) vtv += v[i] * v[i];
        if (vtv < 1e-15) { free(v); continue; }

        /* Apply to R */
        for (int j = k; j < m; j++) {
            double pv = 0.0;
            for (int i = k; i < n; i++) pv += v[i] * R[i][j];
            double beta = 2.0 * pv / vtv;
            for (int i = k; i < n; i++) R[i][j] -= beta * v[i];
        }

        /* Apply to Q^T */
        for (int i = 0; i < n; i++) {
            double pv = 0.0;
            for (int jj = k; jj < n; jj++) pv += v[jj] * Q[i][jj];
            double beta = 2.0 * pv / vtv;
            for (int jj = k; jj < n; jj++) Q[i][jj] -= beta * v[jj];
        }
        free(v);
    }
}

void pod_qr_pivoted(double** A, int n, int m,
                    double** Q, double** R, int* pivot) {
    /* Copy to R */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            R[i][j] = A[i][j];
    pod_mat_set_identity(Q, n);
    for (int i = 0; i < m; i++) pivot[i] = i;

    double* col_norms = (double*)malloc((size_t)m * sizeof(double));
    for (int j = 0; j < m; j++) {
        col_norms[j] = 0.0;
        for (int i = 0; i < n; i++)
            col_norms[j] += R[i][j] * R[i][j];
    }

    for (int k = 0; k < m && k < n; k++) {
        /* Find pivot column with max norm */
        int maxj = k;
        double max_nrm = col_norms[k];
        for (int j = k + 1; j < m; j++) {
            if (col_norms[j] > max_nrm) {
                max_nrm = col_norms[j]; maxj = j;
            }
        }
        if (max_nrm < 1e-15) break;

        /* Swap columns */
        if (maxj != k) {
            for (int i = 0; i < n; i++) {
                double t = R[i][k]; R[i][k] = R[i][maxj]; R[i][maxj] = t;
            }
            double tn = col_norms[k]; col_norms[k] = col_norms[maxj]; col_norms[maxj] = tn;
            int tp = pivot[k]; pivot[k] = pivot[maxj]; pivot[maxj] = tp;
        }

        /* Householder on column k */
        double alpha = 0.0;
        for (int i = k; i < n; i++) alpha += R[i][k] * R[i][k];
        alpha = sqrt(alpha);
        if (alpha < 1e-15) continue;

        double* v = (double*)calloc((size_t)n, sizeof(double));
        v[k] = R[k][k] + (R[k][k] >= 0 ? alpha : -alpha);
        for (int i = k + 1; i < n; i++) v[i] = R[i][k];
        double vtv = v[k]*v[k];
        for (int i = k + 1; i < n; i++) vtv += v[i]*v[i];
        if (vtv < 1e-15) { free(v); continue; }

        for (int j = k; j < m; j++) {
            double pv = 0.0;
            for (int i = k; i < n; i++) pv += v[i] * R[i][j];
            double beta = 2.0 * pv / vtv;
            for (int i = k; i < n; i++) R[i][j] -= beta * v[i];
            /* Update column norms */
            if (j > k) {
                col_norms[j] -= R[k][j] * R[k][j];
                col_norms[j] = col_norms[j] > 0 ? col_norms[j] : 0.0;
            }
        }
        for (int i = 0; i < n; i++) {
            double pv = 0.0;
            for (int jj = k; jj < n; jj++) pv += v[jj] * Q[i][jj];
            double beta = 2.0 * pv / vtv;
            for (int jj = k; jj < n; jj++) Q[i][jj] -= beta * v[jj];
        }
        free(v);
    }
    free(col_norms);
}

/* ============================================================================
 * Matrix/Vector Operations
 * ============================================================================ */

void pod_mat_mul(const double** A, const double** B, double** C,
                 int m, int k, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++)
                sum += A[i][l] * B[l][j];
            C[i][j] = sum;
        }
}

void pod_mat_mul_at_b(const double** A, const double** B, double** C,
                      int k, int m, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++)
                sum += A[l][i] * B[l][j];
            C[i][j] = sum;
        }
}

void pod_mat_mul_a_bt(const double** A, const double** B, double** C,
                      int m, int k, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++)
                sum += A[i][l] * B[j][l];
            C[i][j] = sum;
        }
}

int pod_linear_solve(const double** A, const double* b, double* x, int m) {
    /* LU decomposition with partial pivoting */
    double** LU = pod_mat_alloc(m, m);
    int* perm = (int*)malloc((size_t)m * sizeof(int));
    for (int i = 0; i < m; i++) {
        perm[i] = i;
        for (int j = 0; j < m; j++) LU[i][j] = A[i][j];
    }

    for (int k = 0; k < m; k++) {
        /* Pivot */
        double pmax = fabs(LU[k][k]);
        int pidx = k;
        for (int i = k + 1; i < m; i++) {
            if (fabs(LU[i][k]) > pmax) {
                pmax = fabs(LU[i][k]); pidx = i;
            }
        }
        if (pmax < 1e-15) {
            pod_mat_free(LU, m); free(perm); return 1;
        }
        if (pidx != k) {
            for (int j = 0; j < m; j++) {
                double t = LU[k][j]; LU[k][j] = LU[pidx][j]; LU[pidx][j] = t;
            }
            int tp = perm[k]; perm[k] = perm[pidx]; perm[pidx] = tp;
        }

        for (int i = k + 1; i < m; i++) {
            LU[i][k] /= LU[k][k];
            for (int j = k + 1; j < m; j++)
                LU[i][j] -= LU[i][k] * LU[k][j];
        }
    }

    /* Forward substitution: L y = P b */
    double* y = (double*)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++) {
        y[i] = b[perm[i]];
        for (int j = 0; j < i; j++)
            y[i] -= LU[i][j] * y[j];
    }

    /* Back substitution: U x = y */
    for (int i = m - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < m; j++)
            x[i] -= LU[i][j] * x[j];
        if (fabs(LU[i][i]) > 1e-15)
            x[i] /= LU[i][i];
        else
            x[i] = 0.0;
    }

    pod_mat_free(LU, m); free(perm); free(y);
    return 0;
}

int pod_matrix_inverse(const double** A, double** Ainv, int m) {
    /* Invert via LU solve for each column of identity */
    double** I = pod_mat_alloc(m, m);
    pod_mat_set_identity(I, m);
    for (int j = 0; j < m; j++) {
        double* rhs = (double*)malloc((size_t)m * sizeof(double));
        double* sol = (double*)malloc((size_t)m * sizeof(double));
        for (int i = 0; i < m; i++) rhs[i] = I[i][j];
        int ret = pod_linear_solve(A, rhs, sol, m);
        for (int i = 0; i < m; i++) Ainv[i][j] = sol[i];
        free(rhs); free(sol);
        if (ret != 0) { pod_mat_free(I, m); return ret; }
    }
    pod_mat_free(I, m);
    return 0;
}

/* --------------------------------------------------------------------------
 * Vector Operations
 * -------------------------------------------------------------------------- */
double pod_vector_l2(const double* v, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += v[i] * v[i];
    return sqrt(sum);
}
double pod_vector_l1(const double* v, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += fabs(v[i]);
    return s;
}
double pod_vector_linf(const double* v, int n) {
    double m = 0.0;
    for (int i = 0; i < n; i++) if (fabs(v[i]) > m) m = fabs(v[i]);
    return m;
}
double pod_vector_dot(const double* a, const double* b, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}
void pod_vector_axpy(double alpha, const double* x, double* y, int n) {
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}
void pod_vector_scale(double alpha, double* v, int n) {
    for (int i = 0; i < n; i++) v[i] *= alpha;
}
void pod_vector_copy(const double* src, double* dst, int n) {
    for (int i = 0; i < n; i++) dst[i] = src[i];
}
void pod_vector_sub(const double* a, const double* b, double* c, int n) {
    for (int i = 0; i < n; i++) c[i] = a[i] - b[i];
}

/* --------------------------------------------------------------------------
 * Gram-Schmidt Orthogonalization
 * -------------------------------------------------------------------------- */
void pod_gram_schmidt_classical(double** vectors, int n, int m) {
    for (int j = 0; j < m; j++) {
        for (int i = 0; i < j; i++) {
            double dot = 0.0;
            for (int k = 0; k < n; k++)
                dot += vectors[k][j] * vectors[k][i];
            for (int k = 0; k < n; k++)
                vectors[k][j] -= dot * vectors[k][i];
        }
        double nrm = 0.0;
        for (int k = 0; k < n; k++)
            nrm += vectors[k][j] * vectors[k][j];
        nrm = sqrt(nrm);
        if (nrm > 1e-15)
            for (int k = 0; k < n; k++)
                vectors[k][j] /= nrm;
    }
}

void pod_gram_schmidt_modified(double** vectors, int n, int m) {
    for (int j = 0; j < m; j++) {
        /* Project out previous vectors one at a time */
        for (int i = 0; i < j; i++) {
            double dot = 0.0;
            for (int k = 0; k < n; k++)
                dot += vectors[k][j] * vectors[k][i];
            for (int k = 0; k < n; k++)
                vectors[k][j] -= dot * vectors[k][i];
        }
        double nrm = 0.0;
        for (int k = 0; k < n; k++)
            nrm += vectors[k][j] * vectors[k][j];
        nrm = sqrt(nrm);
        if (nrm > 1e-15)
            for (int k = 0; k < n; k++)
                vectors[k][j] /= nrm;
    }
}

void pod_gram_schmidt_mgs2(double** vectors, int n, int m) {
    /* First pass: MGS */
    pod_gram_schmidt_modified(vectors, n, m);
    /* Second pass: reorthogonalization */
    pod_gram_schmidt_modified(vectors, n, m);
}

/* --------------------------------------------------------------------------
 * Memory Management
 * -------------------------------------------------------------------------- */
double** pod_mat_alloc(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    double** m = (double**)malloc((size_t)rows * sizeof(double*));
    m[0] = (double*)calloc((size_t)(rows * cols), sizeof(double));
    for (int i = 1; i < rows; i++)
        m[i] = m[i - 1] + cols;
    return m;
}
void pod_mat_free(double** mat, int rows) {
    if (!mat) return;
    free(mat[0]);
    free(mat);
}
double* pod_vec_alloc(int n) {
    return (double*)calloc((size_t)n, sizeof(double));
}
void pod_vec_free(double* v) { free(v); }
void pod_mat_copy(const double** src, double** dst, int rows, int cols) {
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            dst[i][j] = src[i][j];
}
void pod_mat_set_identity(double** A, int n) {
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A[i][j] = (i == j) ? 1.0 : 0.0;
}
void pod_mat_zero(double** A, int rows, int cols) {
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            A[i][j] = 0.0;
}
double** pod_mat_clone(const double** src, int rows, int cols) {
    double** dst = pod_mat_alloc(rows, cols);
    pod_mat_copy(src, dst, rows, cols);
    return dst;
}

double pod_mat_trace(const double** A, int n) {
    double t = 0.0;
    for (int i = 0; i < n; i++) t += A[i][i];
    return t;
}
double pod_mat_det_2x2(double a, double b, double c, double d) {
    return a * d - b * c;
}
double pod_mat_det_3x3(const double** A) {
    return A[0][0] * (A[1][1]*A[2][2] - A[1][2]*A[2][1])
         - A[0][1] * (A[1][0]*A[2][2] - A[1][2]*A[2][0])
         + A[0][2] * (A[1][0]*A[2][1] - A[1][1]*A[2][0]);
}
void pod_mat_transpose(const double** A, double** At, int m, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            At[j][i] = A[i][j];
}

/* --------------------------------------------------------------------------
 * Random Numbers
 * -------------------------------------------------------------------------- */
static int _pod_rand_seeded = 0;
double pod_rand_uniform(void) {
    if (!_pod_rand_seeded) { srand((unsigned)time(NULL)); _pod_rand_seeded = 1; }
    return (double)rand() / (double)RAND_MAX;
}
double pod_rand_normal(void) {
    double u1 = pod_rand_uniform(), u2 = pod_rand_uniform();
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(6.283185307179586 * u2);
}
void pod_rand_normal_vector(double* v, int n) {
    for (int i = 0; i < n; i++) v[i] = pod_rand_normal();
}

/* --------------------------------------------------------------------------
 * Timing and Diagnostics
 * -------------------------------------------------------------------------- */
double pod_wallclock_ms(void) {
    static double ticks_per_ms = 0.0;
    if (ticks_per_ms == 0.0) ticks_per_ms = (double)CLOCKS_PER_SEC / 1000.0;
    return (double)clock() / ticks_per_ms;
}
void pod_progress_bar(int current, int total, const char* label) {
    if (total <= 0) return;
    int pct = (current * 100) / total;
    printf("\r%s [", label);
    for (int i = 0; i < 50; i++)
        printf("%c", (i < pct / 2) ? '=' : (i == pct / 2) ? '>' : ' ');
    printf("] %3d%%", pct);
    if (current >= total) printf("\n");
    fflush(stdout);
}