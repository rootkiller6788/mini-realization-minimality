#include "mor_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

const char *mor_method_name(MORMethod m) {
    static const char *names[] = {
        [MOR_BALANCED_TRUNCATION]      = "Balanced Truncation",
        [MOR_BALANCED_RESIDUALIZATION] = "Balanced Residualization",
        [MOR_PROPER_ORTHOGONAL_DECOMP] = "Proper Orthogonal Decomposition",
        [MOR_KRYLOV_SUBSPACE]          = "Krylov Subspace",
        [MOR_RATIONAL_INTERPOLATION]   = "Rational Interpolation",
        [MOR_MODAL_TRUNCATION]         = "Modal Truncation",
        [MOR_SINGULAR_PERTURBATION]    = "Singular Perturbation",
        [MOR_HANKEL_NORM]              = "Hankel Norm Approximation",
        [MOR_TPWL]                     = "Trajectory Piecewise-Linear",
        [MOR_DEIM]                     = "Discrete Empirical Interpolation"
    };
    if (m >= 0 && m < MOR_COUNT) return names[m];
    return "Unknown";
}

LTISystem *mor_system_alloc(int n, int m, int p) {
    LTISystem *sys = (LTISystem *)calloc(1, sizeof(LTISystem));
    if (!sys) return NULL;
    sys->n = n; sys->m = m; sys->p = p;
    sys->A = (double *)calloc((size_t)n * n, sizeof(double));
    sys->B = (double *)calloc((size_t)n * m, sizeof(double));
    sys->C = (double *)calloc((size_t)p * n, sizeof(double));
    sys->D = (double *)calloc((size_t)p * m, sizeof(double));
    if (!sys->A || !sys->B || !sys->C || !sys->D) {
        mor_system_free(sys); return NULL;
    }
    return sys;
}

void mor_system_free(LTISystem *sys) {
    if (!sys) return;
    free(sys->A); free(sys->B); free(sys->C); free(sys->D);
    free(sys);
}

DTLTISystem *mor_dt_system_alloc(int n, int m, int p) {
    DTLTISystem *sys = (DTLTISystem *)calloc(1, sizeof(DTLTISystem));
    if (!sys) return NULL;
    sys->n = n; sys->m = m; sys->p = p; sys->Ts = 1.0;
    sys->A = (double *)calloc((size_t)n * n, sizeof(double));
    sys->B = (double *)calloc((size_t)n * m, sizeof(double));
    sys->C = (double *)calloc((size_t)p * n, sizeof(double));
    sys->D = (double *)calloc((size_t)p * m, sizeof(double));
    if (!sys->A || !sys->B || !sys->C || !sys->D) {
        mor_dt_system_free(sys); return NULL;
    }
    return sys;
}

void mor_dt_system_free(DTLTISystem *sys) {
    if (!sys) return;
    free(sys->A); free(sys->B); free(sys->C); free(sys->D);
    free(sys);
}


ReductionResult *mor_reduction_result_alloc(int n, int r) {
    ReductionResult *res = (ReductionResult *)calloc(1, sizeof(ReductionResult));
    if (!res) return NULL;
    res->original_order = n; res->reduced_order = r;
    res->reduced_system = mor_system_alloc(r, 1, 1);
    if (r > 0 && n > 0) {
        res->projection_V = (double *)calloc((size_t)n * r, sizeof(double));
        res->projection_W = (double *)calloc((size_t)n * r, sizeof(double));
    }
    if (n > 0) res->hankel_sv = (double *)calloc((size_t)n, sizeof(double));
    return res;
}

void mor_reduction_result_free(ReductionResult *res) {
    if (!res) return;
    mor_system_free(res->reduced_system);
    free(res->projection_V); free(res->projection_W);
    free(res->hankel_sv); free(res);
}

HankelSingularValues *mor_hsv_alloc(int n) {
    HankelSingularValues *hsv = (HankelSingularValues *)calloc(1, sizeof(HankelSingularValues));
    if (!hsv) return NULL;
    hsv->n = n;
    hsv->sigma = (double *)calloc((size_t)n, sizeof(double));
    hsv->cum_energy = (double *)calloc((size_t)n, sizeof(double));
    return hsv;
}

void mor_hsv_free(HankelSingularValues *hsv) {
    if (!hsv) return;
    free(hsv->sigma); free(hsv->cum_energy); free(hsv);
}

void mor_gramian_free(void *gram) {
    if (!gram) return;
    free(((ControllabilityGramian *)gram)->P);
    free(gram);
}

ErrorSystem *mor_error_system_alloc(int nf, int nr, int m, int p) {
    ErrorSystem *es = (ErrorSystem *)calloc(1, sizeof(ErrorSystem));
    if (!es) return NULL;
    es->n_full = nf; es->n_reduced = nr; es->m = m; es->p = p;
    int na = nf + nr;
    es->A_aug = (double *)calloc((size_t)na * na, sizeof(double));
    es->B_aug = (double *)calloc((size_t)na * m, sizeof(double));
    es->C_aug = (double *)calloc((size_t)p * na, sizeof(double));
    return es;
}

void mor_error_system_free(ErrorSystem *es) {
    if (!es) return;
    free(es->A_aug); free(es->B_aug); free(es->C_aug); free(es);
}

void mor_matmul(const double *A, const double *B, double *C, int m, int k, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int l = 0; l < k; l++) sum += A[i * k + l] * B[l * n + j];
            C[i * n + j] = sum;
        }
}

void mor_transpose(const double *A, double *B, int m, int n) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            B[j * m + i] = A[i * n + j];
}

void mor_eye(double *A, int n) {
    memset(A, 0, (size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
}

void mor_matcopy(const double *A, double *B, int m, int n) {
    memcpy(B, A, (size_t)m * n * sizeof(double));
}

void mor_matscl(double *A, double alpha, int m, int n) {
    int total = m * n;
    for (int i = 0; i < total; i++) A[i] *= alpha;
}

void mor_matadd(const double *A, const double *B, double *C, int m, int n) {
    int total = m * n;
    for (int i = 0; i < total; i++) C[i] = A[i] + B[i];
}

void mor_matsub(const double *A, const double *B, double *C, int m, int n) {
    int total = m * n;
    for (int i = 0; i < total; i++) C[i] = A[i] - B[i];
}

double mor_frobenius_norm(const double *A, int m, int n) {
    double sum = 0.0;
    int total = m * n;
    for (int i = 0; i < total; i++) sum += A[i] * A[i];
    return sqrt(sum);
}

double mor_vec_norm2(const double *x, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += x[i] * x[i];
    return sqrt(sum);
}

double mor_vec_dot(const double *x, const double *y, int n) {
    double d = 0.0;
    for (int i = 0; i < n; i++) d += x[i] * y[i];
    return d;
}

double mor_spectral_radius(const double *A, int n, int max_iter, double tol) {
    double *x = (double *)calloc((size_t)n, sizeof(double));
    double *y = (double *)calloc((size_t)n, sizeof(double));
    if (!x || !y) { free(x); free(y); return -1.0; }
    for (int i = 0; i < n; i++) x[i] = 1.0 + 0.1 * i;
    double lambda = 0.0, lambda_old = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        mor_matmul(A, x, y, n, n, 1);
        double ny = mor_vec_norm2(y, n);
        if (ny < 1e-15) { lambda = 0.0; break; }
        for (int i = 0; i < n; i++) x[i] = y[i] / ny;
        lambda = ny;
        if (iter > 0 && fabs(lambda - lambda_old) < tol * fabs(lambda)) break;
        lambda_old = lambda;
    }
    free(x); free(y);
    return lambda;
}

int mor_lu_factor(double *A, int n, int *piv, int *sign) {
    *sign = 1;
    for (int i = 0; i < n; i++) piv[i] = i;
    for (int k = 0; k < n; k++) {
        double max_val = 0.0; int max_row = k;
        for (int i = k; i < n; i++) {
            double val = fabs(A[i * n + k]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < 1e-15) return -1;
        if (max_row != k) {
            *sign = -(*sign);
            int tp = piv[k]; piv[k] = piv[max_row]; piv[max_row] = tp;
            for (int j = 0; j < n; j++) {
                double t = A[k*n+j]; A[k*n+j] = A[max_row*n+j]; A[max_row*n+j] = t;
            }
        }
        for (int i = k + 1; i < n; i++) {
            A[i*n+k] /= A[k*n+k];
            for (int j = k + 1; j < n; j++)
                A[i*n+j] -= A[i*n+k] * A[k*n+j];
        }
    }
    return 0;
}

void mor_lu_solve(const double *A, const int *piv, const double *b, int n, double *x) {
    for (int i = 0; i < n; i++) x[i] = b[piv[i]];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            x[i] -= A[i*n+j] * x[j];
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            x[i] -= A[i*n+j] * x[j];
        x[i] /= A[i*n+i];
    }
}

int mor_linear_solve(double *A, double *b, int n) {
    int *piv = (int *)malloc((size_t)n * sizeof(int));
    if (!piv) return -1;
    int sign;
    if (mor_lu_factor(A, n, piv, &sign) != 0) { free(piv); return -1; }
    double *x = (double *)malloc((size_t)n * sizeof(double));
    if (!x) { free(piv); return -1; }
    mor_lu_solve(A, piv, b, n, x);
    memcpy(b, x, (size_t)n * sizeof(double));
    free(piv); free(x);
    return 0;
}

int mor_mat_inv(double *A, int n) {
    double *Acopy = (double *)malloc((size_t)n * n * sizeof(double));
    int *piv = (int *)malloc((size_t)n * sizeof(int));
    if (!Acopy || !piv) { free(Acopy); free(piv); return -1; }
    memcpy(Acopy, A, (size_t)n * n * sizeof(double));
    int sign;
    if (mor_lu_factor(A, n, piv, &sign) != 0) { free(Acopy); free(piv); return -1; }
    double *e = (double *)calloc((size_t)n, sizeof(double));
    double *inv = (double *)malloc((size_t)n * n * sizeof(double));
    if (!e || !inv) { free(Acopy); free(piv); free(e); free(inv); return -1; }
    for (int j = 0; j < n; j++) {
        memset(e, 0, (size_t)n * sizeof(double));
        e[j] = 1.0;
        mor_lu_solve(A, piv, e, n, &inv[j*n]);
    }
    memcpy(A, inv, (size_t)n * n * sizeof(double));
    free(Acopy); free(piv); free(e); free(inv);
    return 0;
}

static double mor_hh_sign(double x) { return (x >= 0.0) ? 1.0 : -1.0; }

int mor_qr_decomp(double *A, int m, int n, double *tau) {
    int k = (m < n) ? m : n;
    for (int j = 0; j < k; j++) {
        double nx = 0.0;
        for (int i = j; i < m; i++) nx += A[i*n+j] * A[i*n+j];
        nx = sqrt(nx);
        if (nx < 1e-15) { tau[j] = 0.0; continue; }
        double alpha = A[j*n+j];
        double sigma = mor_hh_sign(alpha) * nx;
        double beta = alpha + sigma;
        A[j*n+j] = -sigma;
        for (int i = j + 1; i < m; i++) A[i*n+j] /= beta;
        tau[j] = beta / sigma;
        for (int c = j + 1; c < n; c++) {
            double dot = A[j*n+c];
            for (int i = j + 1; i < m; i++) dot += A[i*n+j] * A[i*n+c];
            dot *= tau[j];
            A[j*n+c] -= dot;
            for (int i = j + 1; i < m; i++) A[i*n+c] -= A[i*n+j] * dot;
        }
    }
    return 0;
}

int mor_qr_form_Q(const double *A, int m, int n, const double *tau, double *Q) {
    mor_eye(Q, m);
    int k = (m < n) ? m : n;
    for (int j = k - 1; j >= 0; j--) {
        if (tau[j] == 0.0) continue;
        for (int c = 0; c < m; c++) {
            double dot = Q[j*m+c];
            for (int i = j + 1; i < m; i++) dot += A[i*n+j] * Q[i*m+c];
            dot *= tau[j];
            Q[j*m+c] -= dot;
            for (int i = j + 1; i < m; i++) Q[i*m+c] -= A[i*n+j] * dot;
        }
    }
    double *tmp = (double *)malloc((size_t)m * m * sizeof(double));
    if (tmp) {
        mor_transpose(Q, tmp, m, m);
        memcpy(Q, tmp, (size_t)m * m * sizeof(double));
        free(tmp);
    }
    return 0;
}

int mor_symeig(double *A, int n, double *eigvals, double *eigvecs) {
    if (eigvecs) mor_eye(eigvecs, n);
    double *a = (double *)malloc((size_t)n * n * sizeof(double));
    if (!a) return -1;
    memcpy(a, A, (size_t)n * n * sizeof(double));
    int max_iter = 50 * n;
    for (int iter = 0; iter < max_iter; iter++) {
        double max_off = 0.0; int p = 0, q = 1;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                double v = fabs(a[i*n+j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < 1e-14) break;
        double theta = (a[q*n+q] - a[p*n+p]) / (2.0 * a[p*n+q]);
        double t = 1.0;
        if (fabs(theta) > 1e-15) {
            double st = (theta >= 0.0) ? 1.0 : -1.0;
            t = st / (fabs(theta) + sqrt(theta*theta + 1.0));
        }
        double c = 1.0 / sqrt(1.0 + t*t);
        double s = t * c;
        double app = a[p*n+p], aqq = a[q*n+q], apq = a[p*n+q];
        a[p*n+p] = c*c*app + s*s*aqq - 2.0*s*c*apq;
        a[q*n+q] = s*s*app + c*c*aqq + 2.0*s*c*apq;
        a[p*n+q] = 0.0; a[q*n+p] = 0.0;
        for (int j = 0; j < n; j++) {
            if (j != p && j != q) {
                double apj = a[p*n+j], aqj = a[q*n+j];
                a[p*n+j] = c*apj - s*aqj;
                a[q*n+j] = s*apj + c*aqj;
                a[j*n+p] = a[p*n+j]; a[j*n+q] = a[q*n+j];
            }
        }
        if (eigvecs)
            for (int i = 0; i < n; i++) {
                double vip = eigvecs[i*n+p], viq = eigvecs[i*n+q];
                eigvecs[i*n+p] = c*vip - s*viq;
                eigvecs[i*n+q] = s*vip + c*viq;
            }
    }
    for (int i = 0; i < n; i++) eigvals[i] = a[i*n+i];
    free(a);
    return 0;
}

int mor_svd(double *A, int m, int n, double *S, double *U, double *Vt) {
    int r = (m < n) ? m : n;
    double *ATA = (double *)calloc((size_t)n*n, sizeof(double));
    double *eigvecs = (double *)calloc((size_t)n*n, sizeof(double));
    double *eigvals = (double *)malloc((size_t)n*sizeof(double));
    if (!ATA || !eigvecs || !eigvals) { free(ATA); free(eigvecs); free(eigvals); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++) s += A[k*n+i] * A[k*n+j];
            ATA[i*n+j] = s;
        }
    mor_symeig(ATA, n, eigvals, eigvecs);
    int *idx = (int *)malloc((size_t)n*sizeof(int));
    if (!idx) { free(ATA); free(eigvecs); free(eigvals); return -1; }
    for (int i = 0; i < n; i++) idx[i] = i;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            if (eigvals[idx[j]] > eigvals[idx[i]]) {
                int t = idx[i]; idx[i] = idx[j]; idx[j] = t;
            }
    for (int i = 0; i < r; i++)
        S[i] = (eigvals[idx[i]] > 0.0) ? sqrt(eigvals[idx[i]]) : 0.0;
    for (int i = 0; i < r; i++)
        for (int j = 0; j < n; j++)
            Vt[i*n+j] = eigvecs[j*n+idx[i]];
    for (int i = r; i < n; i++) {
        memset(&Vt[i*n], 0, (size_t)n*sizeof(double));
        Vt[i*n+i] = 1.0;
    }
    if (U) {
        memset(U, 0, (size_t)m*m*sizeof(double));
        for (int i = 0; i < r; i++)
            if (S[i] > 1e-14)
                for (int row = 0; row < m; row++) {
                    double s = 0.0;
                    for (int k = 0; k < n; k++) s += A[row*n+k] * eigvecs[k*n+idx[i]];
                    U[row*m+i] = s / S[i];
                }
        for (int i = r; i < m; i++) U[i*m+i] = 1.0;
    }
    free(ATA); free(eigvecs); free(eigvals); free(idx);
    return 0;
}

int mor_cholesky(const double *A, int n, double *L) {
    memset(L, 0, (size_t)n*n*sizeof(double));
    for (int j = 0; j < n; j++) {
        double sd = A[j*n+j];
        for (int k = 0; k < j; k++) sd -= L[j*n+k] * L[j*n+k];
        if (sd <= 0.0) return -1;
        L[j*n+j] = sqrt(sd);
        for (int i = j+1; i < n; i++) {
            double so = A[i*n+j];
            for (int k = 0; k < j; k++) so -= L[i*n+k] * L[j*n+k];
            L[i*n+j] = so / L[j*n+j];
        }
    }
    return 0;
}

int mor_schur(double *A, int n, double *T, double *Q) {
    memcpy(T, A, (size_t)n*n*sizeof(double));
    double *R = (double *)malloc((size_t)n*n*sizeof(double));
    double *tau = (double *)malloc((size_t)n*sizeof(double));
    if (!R || !tau) { free(R); free(tau); return -1; }
    for (int iter = 0; iter < 100*n; iter++) {
        memcpy(R, T, (size_t)n*n*sizeof(double));
        mor_qr_decomp(R, n, n, tau);
        double *Qt = (double *)malloc((size_t)n*n*sizeof(double));
        if (!Qt) break;
        mor_qr_form_Q(R, n, n, tau, Qt);
        double *Rm = (double *)calloc((size_t)n*n, sizeof(double));
        if (!Rm) { free(Qt); break; }
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++) Rm[i*n+j] = R[i*n+j];
        mor_matmul(Rm, Qt, T, n, n, n);
        if (Q && iter == 0) memcpy(Q, Qt, (size_t)n*n*sizeof(double));
        else if (Q) {
            double *Qn = (double *)malloc((size_t)n*n*sizeof(double));
            if (Qn) { mor_matmul(Q, Qt, Qn, n, n, n); memcpy(Q, Qn, (size_t)n*n*sizeof(double)); free(Qn); }
        }
        free(Qt); free(Rm);
        double off = 0.0;
        for (int i = 2; i < n; i++)
            for (int j = 0; j < i-1; j++) off += T[i*n+j]*T[i*n+j];
        if (off < 1e-12) break;
    }
    free(R); free(tau);
    return 0;
}

bool mor_is_stable(const LTISystem *sys) {
    if (!sys || sys->n <= 0) return false;
    int n = sys->n;
    double *A = (double *)malloc((size_t)n*n*sizeof(double));
    double *T = (double *)malloc((size_t)n*n*sizeof(double));
    if (!A || !T) { free(A); free(T); return false; }
    memcpy(A, sys->A, (size_t)n*n*sizeof(double));
    mor_schur(A, n, T, NULL);
    for (int i = 0; i < n; i++) {
        if (i < n-1 && fabs(T[(i+1)*n+i]) > 1e-10) {
            double a = T[i*n+i], d = T[(i+1)*n+i+1];
            if ((a+d) >= 0.0) { free(A); free(T); return false; }
            i++;
        } else {
            if (T[i*n+i] >= 0.0) { free(A); free(T); return false; }
        }
    }
    free(A); free(T);
    return true;
}

bool mor_is_controllable(const LTISystem *sys, double tol) {
    if (!sys || sys->n <= 0) return false;
    int n = sys->n, m = sys->m;
    if (m <= 0) return false;
    double *ctrb = (double *)malloc((size_t)n*n*m*sizeof(double));
    double *Apow = (double *)malloc((size_t)n*n*sizeof(double));
    if (!ctrb || !Apow) { free(ctrb); free(Apow); return false; }
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++) ctrb[i*(n*m)+j] = sys->B[i*m+j];
    mor_eye(Apow, n);
    for (int k = 1; k < n; k++) {
        double *An = (double *)malloc((size_t)n*n*sizeof(double));
        if (!An) break;
        mor_matmul(Apow, sys->A, An, n, n, n);
        memcpy(Apow, An, (size_t)n*n*sizeof(double)); free(An);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) {
                double s = 0.0;
                for (int l = 0; l < n; l++) s += Apow[i*n+l]*sys->B[l*m+j];
                ctrb[i*(n*m)+k*m+j] = s;
            }
    }
    int kk = n*m;
    int sc = (kk < n) ? kk : n;
    double *Ct = (double *)malloc((size_t)n*sc*sizeof(double));
    if (!Ct) { free(ctrb); free(Apow); return false; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < sc; j++) Ct[i*sc+j] = ctrb[i*kk+j];
    double *tau_ct = (double *)malloc((size_t)sc*sizeof(double));
    if (!tau_ct) { free(ctrb); free(Apow); free(Ct); return false; }
    mor_qr_decomp(Ct, n, sc, tau_ct);
    int rank = 0;
    for (int i = 0; i < sc && i < n; i++)
        if (fabs(Ct[i*sc+i]) > tol) rank++;
    free(ctrb); free(Apow); free(Ct); free(tau_ct);
    return (rank == n);
}

bool mor_is_observable(const LTISystem *sys, double tol) {
    if (!sys || sys->n <= 0) return false;
    int n = sys->n, p = sys->p;
    if (p <= 0) return false;
    double *AT = (double *)malloc((size_t)n*n*sizeof(double));
    double *CT = (double *)malloc((size_t)n*p*sizeof(double));
    if (!AT || !CT) { free(AT); free(CT); return false; }
    mor_transpose(sys->A, AT, n, n);
    mor_transpose(sys->C, CT, p, n);
    LTISystem dual = {.n=n,.m=p,.p=1,.A=AT,.B=CT,.C=NULL,.D=NULL};
    bool result = mor_is_controllable(&dual, tol);
    free(AT); free(CT);
    return result;
}

int mor_mcmillan_degree(const LTISystem *sys, double tol) {
    if (!sys || sys->n <= 0) return 0;
    int n = sys->n;
    ControllabilityGramian cg; cg.n = n;
    cg.P = (double *)calloc((size_t)n*n, sizeof(double));
    ObservabilityGramian og; og.n = n;
    og.Q = (double *)calloc((size_t)n*n, sizeof(double));
    if (!cg.P || !og.Q) { free(cg.P); free(og.Q); return 0; }
    if (mor_gramian_controllability(sys, &cg) != 0 || mor_gramian_observability(sys, &og) != 0)
        { free(cg.P); free(og.Q); return 0; }
    HankelSingularValues *hsv = mor_hsv_alloc(n);
    if (!hsv) { free(cg.P); free(og.Q); return 0; }
    int deg = 0;
    if (mor_hankel_singular_values(cg.P, og.Q, n, hsv) == 0)
        for (int i = 0; i < n; i++) if (hsv->sigma[i] > tol) deg++;
    mor_hsv_free(hsv); free(cg.P); free(og.Q);
    return deg;
}

int mor_ctrb_matrix(const LTISystem *sys, double *Ctrb) {
    if (!sys || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m;
    double *Ak = (double *)malloc((size_t)n*n*sizeof(double));
    if (!Ak) return -1;
    mor_eye(Ak, n);
    for (int k = 0; k < n; k++) {
        mor_matmul(Ak, sys->B, &Ctrb[k*n*m], n, n, m);
        if (k < n-1) {
            double *t = (double *)malloc((size_t)n*n*sizeof(double));
            if (t) { mor_matmul(Ak, sys->A, t, n, n, n); memcpy(Ak, t, (size_t)n*n*sizeof(double)); free(t); }
        }
    }
    free(Ak); return 0;
}

int mor_obsv_matrix(const LTISystem *sys, double *Obsv) {
    if (!sys || sys->n <= 0) return -1;
    int n = sys->n, p = sys->p;
    double *Ak = (double *)malloc((size_t)n*n*sizeof(double));
    if (!Ak) return -1;
    mor_eye(Ak, n);
    for (int k = 0; k < n; k++) {
        mor_matmul(sys->C, Ak, &Obsv[k*p*n], p, n, n);
        if (k < n-1) {
            double *t = (double *)malloc((size_t)n*n*sizeof(double));
            if (t) { mor_matmul(Ak, sys->A, t, n, n, n); memcpy(Ak, t, (size_t)n*n*sizeof(double)); free(t); }
        }
    }
    free(Ak); return 0;
}

int mor_transfer_eval(const LTISystem *sys, double s_re, double s_im, double *G_re, double *G_im) {
    if (!sys || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m, p = sys->p;
    if (fabs(s_im) > 1e-14) {
        int n2 = 2*n;
        double *M2 = (double *)calloc((size_t)n2*n2, sizeof(double));
        double *b2 = (double *)calloc((size_t)n2*m, sizeof(double));
        int *piv2 = (int *)malloc((size_t)n2*sizeof(int));
        if (!M2 || !b2 || !piv2) { free(M2); free(b2); free(piv2); return -1; }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                M2[i*n2+j] = (i==j?s_re:0.0) - sys->A[i*n+j];
                M2[i*n2+j+n] = (i==j?-s_im:0.0);
                M2[(i+n)*n2+j] = (i==j?s_im:0.0);
                M2[(i+n)*n2+j+n] = (i==j?s_re:0.0) - sys->A[i*n+j];
            }
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) b2[i*m+j] = sys->B[i*m+j];
        int sgn2;
        if (mor_lu_factor(M2, n2, piv2, &sgn2) != 0) { free(M2); free(b2); free(piv2); return -1; }
        double *xc = (double *)malloc((size_t)n2*sizeof(double));
        double *bc = (double *)malloc((size_t)n2*sizeof(double));
        if (!xc || !bc) { free(M2); free(b2); free(piv2); free(xc); free(bc); return -1; }
        for (int c = 0; c < m; c++) {
            for (int i = 0; i < n2; i++) bc[i] = (i<n)?b2[i*m+c]:0.0;
            mor_lu_solve(M2, piv2, bc, n2, xc);
            for (int r = 0; r < p; r++) {
                double gre = sys->D[r*m+c], gim = 0.0;
                for (int k = 0; k < n; k++) {
                    gre += sys->C[r*n+k]*xc[k];
                    gim += sys->C[r*n+k]*xc[k+n];
                }
                G_re[r*m+c] = gre; G_im[r*m+c] = gim;
            }
        }
        free(xc); free(bc); free(M2); free(b2); free(piv2);
    } else {
        double *M = (double *)malloc((size_t)n*n*sizeof(double));
        int *piv = (int *)malloc((size_t)n*sizeof(int));
        if (!M || !piv) { free(M); free(piv); return -1; }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                M[i*n+j] = (i==j?s_re:0.0) - sys->A[i*n+j];
        int sgn;
        if (mor_lu_factor(M, n, piv, &sgn) != 0) { free(M); free(piv); return -1; }
        double *bc = (double *)malloc((size_t)n*sizeof(double));
        double *xc = (double *)malloc((size_t)n*sizeof(double));
        if (!bc || !xc) { free(M); free(piv); free(bc); free(xc); return -1; }
        for (int c = 0; c < m; c++) {
            for (int i = 0; i < n; i++) bc[i] = sys->B[i*m+c];
            mor_lu_solve(M, piv, bc, n, xc);
            for (int r = 0; r < p; r++) {
                double gv = sys->D[r*m+c];
                for (int k = 0; k < n; k++) gv += sys->C[r*n+k]*xc[k];
                G_re[r*m+c] = gv; G_im[r*m+c] = 0.0;
            }
        }
        free(bc); free(xc); free(M); free(piv);
    }
    return 0;
}

int mor_freq_response(const LTISystem *sys, const double *omega, int nf, double *resp) {
    if (!sys || sys->n <= 0) return -1;
    int p = sys->p, m = sys->m;
    for (int k = 0; k < nf; k++) {
        double *Gr = (double *)malloc((size_t)p*m*sizeof(double));
        double *Gi = (double *)malloc((size_t)p*m*sizeof(double));
        if (!Gr || !Gi) { free(Gr); free(Gi); return -1; }
        if (mor_transfer_eval(sys, 0.0, omega[k], Gr, Gi) != 0) { free(Gr); free(Gi); return -1; }
        for (int i = 0; i < p*m; i++) {
            resp[k*p*m*2+2*i] = Gr[i]; resp[k*p*m*2+2*i+1] = Gi[i];
        }
        free(Gr); free(Gi);
    }
    return 0;
}

int mor_markov_parameters(const LTISystem *sys, int K, double *H) {
    if (!sys || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m, p = sys->p;
    double *Ak = (double *)malloc((size_t)n*n*sizeof(double));
    double *AkB = (double *)malloc((size_t)n*m*sizeof(double));
    if (!Ak || !AkB) { free(Ak); free(AkB); return -1; }
    mor_eye(Ak, n);
    for (int k = 0; k < K; k++) {
        mor_matmul(Ak, sys->B, AkB, n, n, m);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < m; j++) {
                double s = 0.0;
                for (int l = 0; l < n; l++) s += sys->C[i*n+l]*AkB[l*m+j];
                H[k*p*m+i*m+j] = s;
            }
        if (k < K-1) {
            double *t = (double *)malloc((size_t)n*n*sizeof(double));
            if (t) { mor_matmul(Ak, sys->A, t, n, n, n); memcpy(Ak, t, (size_t)n*n*sizeof(double)); free(t); }
        }
    }
    free(Ak); free(AkB); return 0;
}

int mor_impulse_response(const LTISystem *sys, double t, double *y) {
    if (!sys || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m, p = sys->p;
    double *eAt = (double *)calloc((size_t)n*n, sizeof(double));
    double *Ak = (double *)malloc((size_t)n*n*sizeof(double));
    double *tmp = (double *)malloc((size_t)n*n*sizeof(double));
    if (!eAt || !Ak || !tmp) { free(eAt); free(Ak); free(tmp); return -1; }
    mor_eye(eAt, n); mor_eye(Ak, n);
    double fac = 1.0, tk = 1.0;
    for (int k = 1; k <= 30; k++) {
        mor_matmul(Ak, sys->A, tmp, n, n, n); memcpy(Ak, tmp, (size_t)n*n*sizeof(double));
        fac *= k; tk *= t;
        double coeff = tk/fac;
        for (int i = 0; i < n*n; i++) eAt[i] += coeff*Ak[i];
        double nt = 0.0;
        for (int i = 0; i < n*n; i++) nt += (coeff*Ak[i])*(coeff*Ak[i]);
        if (sqrt(nt) < 1e-14) break;
    }
    double *eAtB = (double *)malloc((size_t)n*m*sizeof(double));
    if (!eAtB) { free(eAt); free(Ak); free(tmp); return -1; }
    mor_matmul(eAt, sys->B, eAtB, n, n, m);
    for (int i = 0; i < p; i++) {
        y[i] = 0.0;
        for (int l = 0; l < n; l++) y[i] += sys->C[i*n+l]*eAtB[l];
    }
    free(eAt); free(Ak); free(tmp); free(eAtB); return 0;
}

int mor_step_response(const LTISystem *sys, double t, double *y) {
    if (!sys || sys->n <= 0) return -1;
    int p = sys->p;
    int Ns = 100;
    double dt = t/Ns;
    memset(y, 0, (size_t)p*sizeof(double));
    double *yi = (double *)malloc((size_t)p*sizeof(double));
    if (!yi) return -1;
    for (int s = 0; s < Ns; s++) {
        double ti = (s+0.5)*dt;
        if (mor_impulse_response(sys, ti, yi) != 0) { free(yi); return -1; }
        for (int i = 0; i < p; i++) y[i] += yi[i]*dt;
    }
    free(yi); return 0;
}

double mor_h2_norm(const LTISystem *sys) {
    if (!sys || sys->n <= 0) return 0.0;
    int n = sys->n;
    ControllabilityGramian cg; cg.n = n;
    cg.P = (double *)calloc((size_t)n*n, sizeof(double));
    if (!cg.P) return 0.0;
    if (mor_gramian_controllability(sys, &cg) != 0) { free(cg.P); return 0.0; }
    double *PCt = (double *)malloc((size_t)n*sys->p*sizeof(double));
    if (!PCt) { free(cg.P); return 0.0; }
    mor_matmul(cg.P, sys->C, PCt, n, n, sys->p);
    double sum = 0.0;
    for (int i = 0; i < sys->p; i++)
        for (int k = 0; k < n; k++) sum += sys->C[i*n+k]*PCt[k*sys->p+i];
    free(cg.P); free(PCt);
    return sqrt(sum);
}

double mor_hinf_norm(const LTISystem *sys, double tol) {
    (void)tol;
    if (!sys || sys->n <= 0) return 0.0;
    int n = sys->n;
    double *Ac = (double *)malloc((size_t)n*n*sizeof(double));
    double *eig = (double *)malloc((size_t)n*sizeof(double));
    if (!Ac || !eig) { free(Ac); free(eig); return 0.0; }
    memcpy(Ac, sys->A, (size_t)n*n*sizeof(double));
    mor_symeig(Ac, n, eig, NULL);
    double me = 0.0;
    for (int i = 0; i < n; i++) { double v = fabs(eig[i]); if (v > me) me = v; }
    free(Ac); free(eig);
    double wmin = me*1e-4, wmax = me*1e4;
    if (wmin < 1e-6) wmin = 1e-6;
    if (wmax < wmin*100) wmax = wmin*100;
    int Ni = 200;
    double peak = 0.0;
    double *Gr = (double *)malloc((size_t)sys->p*sys->m*sizeof(double));
    double *Gi = (double *)malloc((size_t)sys->p*sys->m*sizeof(double));
    if (!Gr || !Gi) { free(Gr); free(Gi); return 0.0; }
    for (int i = 0; i < Ni; i++) {
        double frac = (double)i/(double)(Ni-1);
        double w = wmin*pow(wmax/wmin, frac);
        if (mor_transfer_eval(sys, 0.0, w, Gr, Gi) == 0) {
            double fb = 0.0;
            for (int j = 0; j < sys->p*sys->m; j++) fb += Gr[j]*Gr[j]+Gi[j]*Gi[j];
            double sm = sqrt(fb);
            if (sm > peak) peak = sm;
        }
    }
    free(Gr); free(Gi);
    return peak;
}

int mor_lyap_continuous(const double *A, const double *Q, int n, double *X) {
    int n2 = n*n;
    double *K = (double *)calloc((size_t)n2*n2, sizeof(double));
    double *b = (double *)malloc((size_t)n2*sizeof(double));
    if (!K || !b) { free(K); free(b); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++)
                for (int l = 0; l < n; l++) {
                    int row = i*n+j, col = k*n+l;
                    double val = 0.0;
                    if (j==l) val += A[i*n+k];
                    if (i==k) val += A[l*n+j];
                    K[row*n2+col] = val;
                }
            b[i*n+j] = -Q[i*n+j];
        }
    int *piv = (int *)malloc((size_t)n2*sizeof(int));
    if (!piv) { free(K); free(b); return -1; }
    int sgn;
    if (mor_lu_factor(K, n2, piv, &sgn) != 0) { free(K); free(b); free(piv); return -1; }
    double *vX = (double *)malloc((size_t)n2*sizeof(double));
    if (!vX) { free(K); free(b); free(piv); return -1; }
    mor_lu_solve(K, piv, b, n2, vX);
    memcpy(X, vX, (size_t)n2*sizeof(double));
    free(K); free(b); free(piv); free(vX);
    return 0;
}

int mor_lyap_discrete(const double *A, const double *Q, int n, double *X) {
    int n2 = n*n;
    double *K = (double *)calloc((size_t)n2*n2, sizeof(double));
    double *b = (double *)malloc((size_t)n2*sizeof(double));
    if (!K || !b) { free(K); free(b); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++)
                for (int l = 0; l < n; l++) {
                    int row = i*n+j, col = k*n+l;
                    double val = A[i*n+k]*A[j*n+l];
                    if (row==col) val -= 1.0;
                    K[row*n2+col] = val;
                }
            b[i*n+j] = -Q[i*n+j];
        }
    int *piv = (int *)malloc((size_t)n2*sizeof(int));
    if (!piv) { free(K); free(b); return -1; }
    int sgn;
    if (mor_lu_factor(K, n2, piv, &sgn) != 0) { free(K); free(b); free(piv); return -1; }
    double *vX = (double *)malloc((size_t)n2*sizeof(double));
    if (!vX) { free(K); free(b); free(piv); return -1; }
    mor_lu_solve(K, piv, b, n2, vX);
    memcpy(X, vX, (size_t)n2*sizeof(double));
    free(K); free(b); free(piv); free(vX);
    return 0;
}

int mor_gramian_controllability(const LTISystem *sys, ControllabilityGramian *gram) {
    if (!sys || !gram || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m;
    double *BBt = (double *)calloc((size_t)n*n, sizeof(double));
    if (!BBt) return -1;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++) s += sys->B[i*m+k]*sys->B[j*m+k];
            BBt[i*n+j] = s;
        }
    if (mor_lyap_continuous(sys->A, BBt, n, gram->P) != 0) { free(BBt); return -1; }
    double *L = (double *)malloc((size_t)n*n*sizeof(double));
    gram->is_posdef = (mor_cholesky(gram->P, n, L) == 0);
    if (gram->is_posdef) {
        double dmax = 0.0, dmin = 1e100;
        for (int i = 0; i < n; i++) { double d = fabs(L[i*n+i]); if(d>dmax)dmax=d; if(d<dmin)dmin=d; }
        gram->cond = (dmin > 0)?(dmax*dmax)/(dmin*dmin):1e16;
    } else gram->cond = 1e16;
    free(L); free(BBt);
    return 0;
}

int mor_gramian_observability(const LTISystem *sys, ObservabilityGramian *gram) {
    if (!sys || !gram || sys->n <= 0) return -1;
    int n = sys->n, p = sys->p;
    double *CtC = (double *)calloc((size_t)n*n, sizeof(double));
    if (!CtC) return -1;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < p; k++) s += sys->C[k*n+i]*sys->C[k*n+j];
            CtC[i*n+j] = s;
        }
    double *AT = (double *)malloc((size_t)n*n*sizeof(double));
    if (!AT) { free(CtC); return -1; }
    mor_transpose(sys->A, AT, n, n);
    int ret = mor_lyap_continuous(AT, CtC, n, gram->Q);
    free(AT);
    if (ret != 0) { free(CtC); return -1; }
    double *L = (double *)malloc((size_t)n*n*sizeof(double));
    gram->is_posdef = (mor_cholesky(gram->Q, n, L) == 0);
    if (gram->is_posdef) {
        double dmax = 0.0, dmin = 1e100;
        for (int i = 0; i < n; i++) { double d = fabs(L[i*n+i]); if(d>dmax)dmax=d; if(d<dmin)dmin=d; }
        gram->cond = (dmin > 0)?(dmax*dmax)/(dmin*dmin):1e16;
    } else gram->cond = 1e16;
    free(L); free(CtC);
    return 0;
}

int mor_hankel_singular_values(const double *P, const double *Q, int n, HankelSingularValues *hsv) {
    if (!P || !Q || !hsv || n <= 0) return -1;
    double *L = (double *)malloc((size_t)n*n*sizeof(double));
    double *PQ = (double *)malloc((size_t)n*n*sizeof(double));
    double *eigvals = (double *)malloc((size_t)n*sizeof(double));
    if (!L || !PQ || !eigvals) { free(L); free(PQ); free(eigvals); return -1; }
    /* Try Cholesky route first; fall back to PQ eigendecomp if P not SPD */
    if (mor_cholesky(P, n, L) == 0) {
        double *LT = (double *)malloc((size_t)n*n*sizeof(double));
        double *LTQ = (double *)malloc((size_t)n*n*sizeof(double));
        double *M = (double *)calloc((size_t)n*n, sizeof(double));
        if (!LT || !LTQ || !M) { free(L); free(PQ); free(eigvals); free(LT); free(LTQ); free(M); return -1; }
        mor_transpose(L, LT, n, n);
        mor_matmul(LT, Q, LTQ, n, n, n);
        mor_matmul(LTQ, L, M, n, n, n);
        mor_symeig(M, n, eigvals, NULL);
        double energy = 0.0;
        for (int i = 0; i < n; i++) {
            double v = (eigvals[i] > 0.0) ? eigvals[i] : 0.0;
            hsv->sigma[i] = sqrt(v); energy += v;
        }
        hsv->energy_sum = energy;
        free(LT); free(LTQ); free(M);
    } else {
        mor_matmul(P, Q, PQ, n, n, n);
        mor_symeig(PQ, n, eigvals, NULL);
        double energy = 0.0;
        for (int i = 0; i < n; i++) { double v = fabs(eigvals[i]); hsv->sigma[i] = sqrt(v); energy += v; }
        hsv->energy_sum = energy;
    }
    /* Sort descending */
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++)
            if (hsv->sigma[j] > hsv->sigma[i]) {
                double t = hsv->sigma[i]; hsv->sigma[i] = hsv->sigma[j]; hsv->sigma[j] = t;
            }
    double cum = 0.0;
    for (int i = 0; i < n; i++) { cum += hsv->sigma[i]*hsv->sigma[i]; hsv->cum_energy[i] = cum; }
    free(L); free(PQ); free(eigvals);
    return 0;
}

double mor_hinf_error_bound(const HankelSingularValues *hsv, int r) {
    if (!hsv || r < 0 || r >= hsv->n) return 0.0;
    double st = 0.0;
    for (int i = r; i < hsv->n; i++) st += hsv->sigma[i];
    return 2.0 * st;
}

double mor_h2_error_bound(const HankelSingularValues *hsv, int r) {
    if (!hsv || r < 0 || r >= hsv->n) return 0.0;
    double ss = 0.0;
    for (int i = r; i < hsv->n; i++) ss += hsv->sigma[i]*hsv->sigma[i];
    return sqrt(2.0 * ss);
}

int mor_cross_gramian(const LTISystem *sys, double *X) {
    if (!sys || sys->n <= 0 || sys->m != sys->p) return -1;
    int n = sys->n;
    double *BC = (double *)calloc((size_t)n*n, sizeof(double));
    if (!BC) return -1;
    mor_matmul(sys->B, sys->C, BC, n, sys->m, n);
    int ret = mor_lyap_continuous(sys->A, BC, n, X);
    free(BC);
    return ret;
}
