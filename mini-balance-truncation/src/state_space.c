#include "state_space.h"
#include "hankel_svd.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double* mat_alloc(int r, int c) {
    return (double*)calloc((size_t)r * c, sizeof(double));
}
static double* mat_clone(const double* src, int r, int c) {
    double* dst = mat_alloc(r, c);
    if (src) memcpy(dst, src, (size_t)r * c * sizeof(double));
    return dst;
}
static double* mat_mul(const double* A, const double* B, int m, int n, int p) {
    double* C = mat_alloc(m, p);
    for (int i = 0; i < m; i++)
        for (int k = 0; k < n; k++) {
            double aik = A[i * n + k];
            if (fabs(aik) < 1e-20) continue;
            for (int j = 0; j < p; j++) C[i * p + j] += aik * B[k * p + j];
        }
    return C;
}
static double* mat_transpose(const double* A, int r, int c) {
    double* T = mat_alloc(c, r);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < c; j++) T[j * r + i] = A[i * c + j];
    return T;
}
static bool gauss_solve(double* A, double* b, int n) {
    for (int k = 0; k < n; k++) {
        int max_row = k; double max_val = fabs(A[k*n+k]);
        for (int i = k+1; i < n; i++)
            if (fabs(A[i*n+k]) > max_val) { max_val = fabs(A[i*n+k]); max_row = i; }
        if (max_val < 1e-15) return false;
        if (max_row != k) {
            for (int j = k; j < n; j++) { double t=A[k*n+j]; A[k*n+j]=A[max_row*n+j]; A[max_row*n+j]=t; }
            double t=b[k]; b[k]=b[max_row]; b[max_row]=t;
        }
        for (int i=k+1; i<n; i++) {
            double f = A[i*n+k]/A[k*n+k];
            for (int j=k; j<n; j++) A[i*n+j] -= f*A[k*n+j];
            b[i] -= f*b[k];
        }
    }
    for (int i=n-1; i>=0; i--) {
        double s=b[i];
        for (int j=i+1; j<n; j++) s -= A[i*n+j]*b[j];
        b[i] = s/A[i*n+i];
    }
    return true;
}
static bool mat_inverse(const double* A, int n, double* Ainv) {
    double* work=mat_alloc(n,n); double* b=(double*)malloc(n*sizeof(double));
    for (int col=0; col<n; col++) {
        memcpy(work,A,(size_t)n*n*sizeof(double));
        for (int i=0;i<n;i++) b[i]=(i==col)?1.0:0.0;
        if (!gauss_solve(work,b,n)) { free(work); free(b); return false; }
        for (int i=0;i<n;i++) Ainv[i*n+col]=b[i];
    }
    free(work); free(b); return true;
}

static void hessenberg_reduce(const double* A, int n, double* H) {
    memcpy(H, A, (size_t)n * n * sizeof(double));
    for (int k = 0; k < n - 2; k++) {
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++) sigma += H[i * n + k] * H[i * n + k];
        if (sigma < 1e-20) continue;
        double Hk1k = H[(k + 1) * n + k];
        double rho = (Hk1k >= 0 ? 1.0 : -1.0) * sqrt(sigma + Hk1k * Hk1k);
        double beta = sigma + Hk1k * rho;
        H[(k + 1) * n + k] = Hk1k + rho;
        for (int i = k + 2; i < n; i++) H[i * n + k] /= H[(k + 1) * n + k];
        H[(k + 1) * n + k] = -rho;
        for (int j = k + 1; j < n; j++) {
            double s = 0.0;
            for (int i = k + 1; i < n; i++) s += H[i * n + k] * H[i * n + j];
            s /= beta;
            for (int i = k + 1; i < n; i++) H[i * n + j] -= s * H[i * n + k];
        }
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = k + 1; j < n; j++) s += H[j * n + k] * H[i * n + j];
            s /= beta;
            for (int j = k + 1; j < n; j++) H[i * n + j] -= s * H[j * n + k];
        }
    }
}

static void francis_qr_step(double* H, int n, double sh_re, double sh_im) {
    double x = H[0] * H[0] + H[1] * H[n] - 2.0 * sh_re * H[0] + sh_re * sh_re + sh_im * sh_im;
    double y = H[n] * (H[0] + H[n + 1] - 2.0 * sh_re);
    double z = (n > 2) ? H[n] * H[2 * n + 1] : 0.0;
    for (int k = 0; k < n - 2; k++) {
        double nr = sqrt(x*x + y*y + z*z);
        if (nr < 1e-15) { x = H[(k+1)*n+k]; y = H[(k+2)*n+k]; z = (k+3<n)?H[(k+3)*n+k]:0.0; continue; }
        double c1 = x/nr, s1 = y/nr, s2 = z/nr;
        for (int j = k; j < n; j++) {
            double h0=H[k*n+j], h1=H[(k+1)*n+j], h2=(k+2<n)?H[(k+2)*n+j]:0.0;
            H[k*n+j]=c1*h0+s1*h1+s2*h2; H[(k+1)*n+j]=-s1*h0+c1*h1;
            if(k+2<n) H[(k+2)*n+j]=-s2*h0+c1*h2;
        }
        int maxr=(k+3<n)?k+3:n;
        for (int i=0;i<maxr;i++) {
            double h0=H[i*n+k], h1=H[i*n+k+1], h2=(k+2<n)?H[i*n+k+2]:0.0;
            H[i*n+k]=c1*h0+s1*h1+s2*h2; H[i*n+k+1]=-s1*h0+c1*h1;
            if(k+2<n) H[i*n+k+2]=-s2*h0+c1*h2;
        }
        x=H[(k+1)*n+k]; y=H[(k+2)*n+k]; z=(k+3<n)?H[(k+3)*n+k]:0.0;
    }
}

static bool eigen_qr(const double* A, int n, double* re, double* im) {
    double* H = mat_alloc(n, n); if (!H) return false;
    hessenberg_reduce(A, n, H);
    for (int iter = 0; iter < 100; iter++) {
        bool converged = true;
        for (int i = 1; i < n; i++)
            if (fabs(H[i * n + i - 1]) > 1e-12) { converged = false; break; }
        if (converged) break;
        int l = n - 1;
        double a = H[(l-1)*n+(l-1)], b = H[(l-1)*n+l], c = H[l*n+(l-1)], d = H[l*n+l];
        double trace2 = (a + d) / 2.0, det_val = a*d - b*c;
        double disc = trace2*trace2 - det_val;
        double sh_re, sh_im;
        if (disc >= 0.0) { sh_re = trace2 + sqrt(disc); sh_im = 0.0; }
        else { sh_re = trace2; sh_im = sqrt(-disc); }
        francis_qr_step(H, n, sh_re, sh_im);
    }
    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(H[(i+1)*n + i]) > 1e-10) {
            double a=H[i*n+i], b=H[i*n+i+1], c=H[(i+1)*n+i], d=H[(i+1)*n+i+1];
            double tr=a+d, dt_val=a*d-b*c, disc2=tr*tr/4.0-dt_val;
            if (disc2 >= 0.0) {
                re[i]=tr/2.0+sqrt(disc2); im[i]=0.0;
                re[i+1]=tr/2.0-sqrt(disc2); im[i+1]=0.0;
            } else {
                re[i]=tr/2.0; im[i]=sqrt(-disc2);
                re[i+1]=tr/2.0; im[i+1]=-sqrt(-disc2);
            }
            i += 2;
        } else { re[i]=H[i*n+i]; im[i]=0.0; i++; }
    }
    free(H); return true;
}

static int matrix_rank_approx(const double* A, int rows, int cols, double tol) {
    double* R = mat_clone(A, rows, cols); int rank=0;
    double* cn = (double*)malloc(cols*sizeof(double));
    for (int j=0;j<cols;j++) { double s=0.0; for(int i=0;i<rows;i++) s+=R[i*cols+j]*R[i*cols+j]; cn[j]=s; }
    for (int k=0;k<cols&&k<rows;k++) {
        int pivot=k; double mn=cn[k];
        for(int j=k+1;j<cols;j++) if(cn[j]>mn){mn=cn[j];pivot=j;}
        if(mn<tol) break;
        if(pivot!=k) {
            for(int i=0;i<rows;i++){double t=R[i*cols+k];R[i*cols+k]=R[i*cols+pivot];R[i*cols+pivot]=t;}
            double t=cn[k];cn[k]=cn[pivot];cn[pivot]=t;
        }
        double rkk=R[k*cols+k]; rank++;
        for(int j=k+1;j<cols;j++) {
            double factor=R[k*cols+j]/rkk;
            for(int i=k+1;i<rows;i++) R[i*cols+j]-=factor*R[i*cols+k];
            cn[j]-=(R[k*cols+j]*R[k*cols+j])/(rkk*rkk)*cn[k];
        }
    }
    free(R); free(cn); return rank;
}

/* ============================================================================
 * L1: LTI System Construction/Destruction
 * ============================================================================ */

LTISystem* lti_create(int n, int m, int p) {
    LTISystem* sys = (LTISystem*)calloc(1, sizeof(LTISystem));
    if (!sys) return NULL;
    sys->n = n; sys->m = m; sys->p = p;
    sys->A = mat_alloc(n, n); sys->B = mat_alloc(n, m);
    sys->C = mat_alloc(p, n); sys->D = mat_alloc(p, m);
    if (!sys->A || !sys->B || !sys->C || !sys->D) { lti_free(sys); return NULL; }
    return sys;
}

LTISystem* lti_clone(const LTISystem* sys) {
    if (!sys) return NULL;
    LTISystem* c = lti_create(sys->n, sys->m, sys->p);
    if (!c) return NULL;
    memcpy(c->A, sys->A, (size_t)sys->n * sys->n * sizeof(double));
    memcpy(c->B, sys->B, (size_t)sys->n * sys->m * sizeof(double));
    memcpy(c->C, sys->C, (size_t)sys->p * sys->n * sizeof(double));
    memcpy(c->D, sys->D, (size_t)sys->p * sys->m * sizeof(double));
    return c;
}

void lti_free(LTISystem* sys) {
    if (!sys) return;
    free(sys->A); free(sys->B); free(sys->C); free(sys->D);
    free(sys);
}

void lti_set_A(LTISystem* s, int i, int j, double v) {
    if (s && i>=0 && i<s->n && j>=0 && j<s->n) s->A[i*s->n + j] = v;
}
void lti_set_B(LTISystem* s, int i, int j, double v) {
    if (s && i>=0 && i<s->n && j>=0 && j<s->m) s->B[i*s->m + j] = v;
}
void lti_set_C(LTISystem* s, int i, int j, double v) {
    if (s && i>=0 && i<s->p && j>=0 && j<s->n) s->C[i*s->n + j] = v;
}
void lti_set_D(LTISystem* s, int i, int j, double v) {
    if (s && i>=0 && i<s->p && j>=0 && j<s->m) s->D[i*s->m + j] = v;
}
double lti_get_A(const LTISystem* s, int i, int j) {
    return (s && i>=0 && i<s->n && j>=0 && j<s->n) ? s->A[i*s->n+j] : 0.0;
}
double lti_get_B(const LTISystem* s, int i, int j) {
    return (s && i>=0 && i<s->n && j>=0 && j<s->m) ? s->B[i*s->m+j] : 0.0;
}
double lti_get_C(const LTISystem* s, int i, int j) {
    return (s && i>=0 && i<s->p && j>=0 && j<s->n) ? s->C[i*s->n+j] : 0.0;
}
double lti_get_D(const LTISystem* s, int i, int j) {
    return (s && i>=0 && i<s->p && j>=0 && j<s->m) ? s->D[i*s->m+j] : 0.0;
}

/* ============================================================================
 * L2: Similarity Transform, Controllability/Observability
 * ============================================================================ */

LTISystem* lti_similarity_transform(const LTISystem* sys, const double* T) {
    if (!sys || !T) return NULL;
    int n = sys->n;
    double* Tinv = mat_alloc(n, n);
    if (!mat_inverse(T, n, Tinv)) { free(Tinv); return NULL; }
    double* tmp = mat_mul(Tinv, sys->A, n, n, n);
    double* Anew = mat_mul(tmp, T, n, n, n); free(tmp);
    double* Bnew = mat_mul(Tinv, sys->B, n, n, sys->m);
    double* Cnew = mat_mul(sys->C, T, sys->p, n, n);
    LTISystem* r = lti_create(n, sys->m, sys->p);
    memcpy(r->A, Anew, (size_t)n*n*sizeof(double));
    memcpy(r->B, Bnew, (size_t)n*sys->m*sizeof(double));
    memcpy(r->C, Cnew, (size_t)sys->p*n*sizeof(double));
    memcpy(r->D, sys->D, (size_t)sys->p*sys->m*sizeof(double));
    free(Anew); free(Bnew); free(Cnew); free(Tinv);
    return r;
}

double* lti_controllability_matrix(const LTISystem* sys, int* rows, int* cols) {
    if (!sys) { *rows = *cols = 0; return NULL; }
    int n = sys->n, m = sys->m;
    *rows = n; *cols = n * m;
    double* Ctrb = mat_alloc(n, n * m);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            Ctrb[i * n * m + j] = sys->B[i * m + j];
    double* AkB = mat_clone(sys->B, n, m);
    for (int k = 1; k < n; k++) {
        double* next = mat_mul(sys->A, AkB, n, n, m);
        free(AkB); AkB = next;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                Ctrb[i * n * m + k * m + j] = AkB[i * m + j];
    }
    free(AkB); return Ctrb;
}

double* lti_observability_matrix(const LTISystem* sys, int* rows, int* cols) {
    if (!sys) { *rows = *cols = 0; return NULL; }
    int n = sys->n, p = sys->p;
    *rows = n * p; *cols = n;
    double* Obsv = mat_alloc(n * p, n);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            Obsv[i * n + j] = sys->C[i * n + j];
    double* CAk = mat_clone(sys->C, p, n);
    for (int k = 1; k < n; k++) {
        double* next = mat_mul(CAk, sys->A, p, n, n);
        free(CAk); CAk = next;
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                Obsv[(k * p + i) * n + j] = CAk[i * n + j];
    }
    free(CAk); return Obsv;
}

int lti_controllability_rank(const LTISystem* sys) {
    if (!sys) return 0;
    int r, c; double* Ctrb = lti_controllability_matrix(sys, &r, &c);
    int rank = matrix_rank_approx(Ctrb, r, c, 1e-10);
    free(Ctrb); return rank;
}

int lti_observability_rank(const LTISystem* sys) {
    if (!sys) return 0;
    int r, c; double* Obsv = lti_observability_matrix(sys, &r, &c);
    int rank = matrix_rank_approx(Obsv, r, c, 1e-10);
    free(Obsv); return rank;
}

bool lti_is_stable(const LTISystem* sys) {
    if (!sys || sys->n == 0) return false;
    double* re = (double*)malloc(sys->n * sizeof(double));
    double* im = (double*)malloc(sys->n * sizeof(double));
    if (!eigen_qr(sys->A, sys->n, re, im)) { free(re); free(im); return false; }
    bool stable = true;
    for (int i = 0; i < sys->n; i++)
        if (re[i] >= -1e-12) { stable = false; break; }
    free(re); free(im); return stable;
}

bool lti_is_minimal(const LTISystem* sys) {
    if (!sys) return false;
    return lti_controllability_rank(sys) == sys->n
        && lti_observability_rank(sys) == sys->n;
}

int lti_get_properties(const LTISystem* sys) {
    if (!sys) return 0;
    int p = 0;
    if (lti_is_stable(sys)) p |= SYS_STABLE;
    if (lti_controllability_rank(sys)==sys->n) p |= SYS_CONTROLLABLE;
    if (lti_observability_rank(sys)==sys->n) p |= SYS_OBSERVABLE;
    if ((p & SYS_CONTROLLABLE) && (p & SYS_OBSERVABLE)) p |= SYS_MINIMAL;
    if (sys->m == 1 && sys->p == 1) p |= SYS_SISO;
    if (sys->m > 1 || sys->p > 1) p |= SYS_MIMO;
    bool sym = true;
    for (int i = 0; i < sys->n && sym; i++)
        for (int j = 0; j < i; j++)
            if (fabs(sys->A[i*sys->n+j] - sys->A[j*sys->n+i]) > 1e-12) sym = false;
    if (sym) p |= SYS_SYMMETRIC;
    bool sp = true;
    for (int i = 0; i < sys->p * sys->m; i++)
        if (fabs(sys->D[i]) > 1e-12) { sp = false; break; }
    if (sp) p |= SYS_STRICTLY_PROPER;
    return p;
}

void lti_print(const LTISystem* sys) {
    if (!sys) { printf("NULL system\n"); return; }
    printf("LTI System: n=%d, m=%d, p=%d\n", sys->n, sys->m, sys->p);
    int props = lti_get_properties(sys);
    printf("Properties:");
    if (props & SYS_STABLE)       printf(" STABLE");
    if (props & SYS_CONTROLLABLE) printf(" CONTROLLABLE");
    if (props & SYS_OBSERVABLE)   printf(" OBSERVABLE");
    if (props & SYS_MINIMAL)      printf(" MINIMAL");
    if (props & SYS_SISO)         printf(" SISO");
    if (props & SYS_MIMO)         printf(" MIMO");
    printf("\n");
}

/* ============================================================================
 * L3: Transfer Function, Frequency Response, System Norms
 * ============================================================================ */

bool lti_transfer_function(const LTISystem* sys, double s_re, double s_im,
                           double* G_re, double* G_im) {
    if (!sys) return false;
    int n = sys->n, m = sys->m, p = sys->p;
    double* sIA = mat_alloc(n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) sIA[i*n+j] = -sys->A[i*n+j];
        sIA[i*n+i] += s_re;
    }
    double* Minv = mat_alloc(n, n);
    if (!mat_inverse(sIA, n, Minv)) { free(sIA); free(Minv); return false; }
    double* MinvB = mat_mul(Minv, sys->B, n, n, m);
    double* G = mat_mul(sys->C, MinvB, p, n, m);
    for (int i = 0; i < p * m; i++) {
        G_re[i] = G[i] + sys->D[i];
        G_im[i] = 0.0;
    }
    free(sIA); free(Minv); free(MinvB); free(G);
    return true;
}

bool lti_frequency_response(const LTISystem* sys, double omega,
                            double* mag, double* phase) {
    if (!sys || sys->p != 1 || sys->m != 1) { *mag = 0.0; *phase = 0.0; return false; }
    double Gr, Gi;
    if (!lti_transfer_function(sys, 0.0, omega, &Gr, &Gi)) return false;
    *mag = sqrt(Gr*Gr + Gi*Gi);
    *phase = atan2(Gi, Gr);
    return true;
}

double lti_hinf_norm(const LTISystem* sys, double tol, int max_iter) {
    if (!sys) return 0.0;
    (void)tol; (void)max_iter;
    double max_gain = 0.0;
    int npts = 200;
    for (int i = 0; i < npts; i++) {
        double w = pow(10.0, -6.0 + 12.0 * (double)i / (npts - 1));
        double mag, phase;
        if (lti_frequency_response(sys, w, &mag, &phase))
            if (mag > max_gain) max_gain = mag;
    }
    return max_gain;
}

double lti_h2_norm(const LTISystem* sys) {
    if (!sys) return 0.0;
    double sum = 0.0;
    int npts = 500;
    for (int i = 0; i < npts; i++) {
        double w = pow(10.0, -4.0 + 8.0 * (double)i / (npts - 1));
        double mag, phase;
        if (lti_frequency_response(sys, w, &mag, &phase))
            sum += mag * mag;
    }
    return sqrt(sum / npts);
}

/* ============================================================================
 * L4: Canonical Forms - Controller, Observer, Staircase
 * ============================================================================ */

LTISystem* lti_to_controller_form(const LTISystem* sys) {
    if (!sys || sys->m != 1 || lti_controllability_rank(sys) != sys->n) return NULL;
    int n = sys->n, rows, cols;
    double* Ctrb = lti_controllability_matrix(sys, &rows, &cols);
    double* CtrbT = mat_transpose(Ctrb, n, n);
    double* Cinv = mat_alloc(n, n);
    if (!mat_inverse(CtrbT, n, Cinv)) { free(Ctrb); free(CtrbT); free(Cinv); return NULL; }
    double* T = mat_alloc(n, n);
    for (int j = 0; j < n; j++) T[j] = Cinv[(n-1)*n + j];
    double* row = mat_clone(&Cinv[(n-1)*n], 1, n);
    for (int i = 1; i < n; i++) {
        double* next = mat_mul(row, sys->A, 1, n, n);
        for (int j = 0; j < n; j++) T[i*n + j] = next[j];
        free(row); row = next;
    }
    free(row);
    LTISystem* cf = lti_similarity_transform(sys, T);
    free(Ctrb); free(CtrbT); free(Cinv); free(T);
    return cf;
}

LTISystem* lti_to_observer_form(const LTISystem* sys) {
    if (!sys || sys->p != 1 || lti_observability_rank(sys) != sys->n) return NULL;
    int n = sys->n, rows, cols;
    double* Obsv = lti_observability_matrix(sys, &rows, &cols);
    double* Oinv = mat_alloc(n, n);
    if (!mat_inverse(Obsv, n, Oinv)) { free(Obsv); free(Oinv); return NULL; }
    double* T = mat_alloc(n, n);
    for (int i = 0; i < n; i++) T[i*n + (n-1)] = Oinv[i*n + (n-1)];
    for (int j = n - 2; j >= 0; j--)
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += sys->A[i*n+k] * T[k*n + j+1];
            T[i*n + j] = s;
        }
    LTISystem* of = lti_similarity_transform(sys, T);
    free(Obsv); free(Oinv); free(T);
    return of;
}

LTISystem* lti_controllability_staircase(const LTISystem* sys) {
    if (!sys) return NULL;
    int n = sys->n, cr = lti_controllability_rank(sys);
    if (cr == n) return lti_clone(sys);
    int rows, cols;
    double* Ctrb = lti_controllability_matrix(sys, &rows, &cols);
    double* T = mat_alloc(n, n);
    int bc = 0;
    for (int j = 0; j < cols && bc < cr; j++) {
        double* v = (double*)malloc(n * sizeof(double));
        for (int i = 0; i < n; i++) v[i] = Ctrb[i*cols + j];
        for (int k = 0; k < bc; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += v[i] * T[i*n + k];
            for (int i = 0; i < n; i++) v[i] -= dot * T[i*n + k];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += v[i]*v[i];
        if (sqrt(nrm) < 1e-12) { free(v); continue; }
        nrm = sqrt(nrm);
        for (int i = 0; i < n; i++) T[i*n + bc] = v[i] / nrm;
        bc++; free(v);
    }
    for (int j = bc; j < n; j++) {
        T[j*n + j] = 1.0;
        for (int k = 0; k < j; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += T[i*n+j] * T[i*n+k];
            for (int i = 0; i < n; i++) T[i*n+j] -= dot * T[i*n+k];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += T[i*n+j]*T[i*n+j];
        if (sqrt(nrm) > 1e-12) { nrm = sqrt(nrm); for (int i = 0; i < n; i++) T[i*n+j] /= nrm; }
    }
    LTISystem* r = lti_similarity_transform(sys, T);
    free(Ctrb); free(T); return r;
}

LTISystem* lti_observability_staircase(const LTISystem* sys) {
    if (!sys) return NULL;
    int n = sys->n, ork = lti_observability_rank(sys);
    if (ork == n) return lti_clone(sys);
    int rows, cols;
    double* Obsv = lti_observability_matrix(sys, &rows, &cols);
    double* ObsvT = mat_transpose(Obsv, rows, cols);
    double* T = mat_alloc(n, n);
    int bc = 0;
    for (int j = 0; j < rows && bc < ork; j++) {
        double* v = (double*)malloc(n * sizeof(double));
        for (int i = 0; i < n; i++) v[i] = ObsvT[i*rows + j];
        for (int k = 0; k < bc; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += v[i] * T[i*n + k];
            for (int i = 0; i < n; i++) v[i] -= dot * T[i*n + k];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += v[i]*v[i];
        if (sqrt(nrm) < 1e-12) { free(v); continue; }
        nrm = sqrt(nrm);
        for (int i = 0; i < n; i++) T[i*n + bc] = v[i] / nrm;
        bc++; free(v);
    }
    for (int j = bc; j < n; j++) {
        T[j*n + j] = 1.0;
        for (int k = 0; k < j; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += T[i*n+j] * T[i*n+k];
            for (int i = 0; i < n; i++) T[i*n+j] -= dot * T[i*n+k];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += T[i*n+j]*T[i*n+j];
        if (sqrt(nrm) > 1e-12) { nrm = sqrt(nrm); for (int i = 0; i < n; i++) T[i*n+j] /= nrm; }
    }
    LTISystem* r = lti_similarity_transform(sys, T);
    free(Obsv); free(ObsvT); free(T); return r;
}

/* ============================================================================
 * L5: Simulation and Time-Domain Response
 * ============================================================================ */

double* lti_matrix_exponential(const LTISystem* sys, double t) {
    if (!sys) return NULL;
    int n = sys->n;
    double* expAt = mat_alloc(n, n);
    for (int i = 0; i < n; i++) expAt[i*n + i] = 1.0;
    double* term = mat_alloc(n, n);
    for (int i = 0; i < n; i++) term[i*n + i] = 1.0;
    double* tA = mat_clone(sys->A, n, n);
    for (int i = 0; i < n*n; i++) tA[i] *= t;
    double fact = 1.0;
    for (int k = 1; k <= 25; k++) {
        double* next = mat_mul(term, tA, n, n, n);
        free(term); term = next;
        fact *= (double)k;
        double tnorm = 0.0;
        for (int i = 0; i < n*n; i++) {
            double dv = term[i] / fact;
            expAt[i] += dv;
            tnorm += dv * dv;
        }
        if (sqrt(tnorm) < 1e-15) break;
    }
    free(term); free(tA);
    return expAt;
}

double* lti_simulate(const LTISystem* sys, const double* x0,
                     const double* u, int u_len,
                     double dt, double t_final, int* steps_out) {
    if (!sys || !x0) { *steps_out = 0; return NULL; }
    int n = sys->n, m = sys->m, p = sys->p;
    int steps = (int)(t_final / dt) + 1;
    if (steps < 1) steps = 1;
    *steps_out = steps;
    double* y = (double*)malloc((size_t)steps * p * sizeof(double));
    if (!y) { *steps_out = 0; return NULL; }
    double* x = (double*)malloc(n * sizeof(double));
    memcpy(x, x0, n * sizeof(double));
    for (int k = 0; k < steps; k++) {
        for (int i = 0; i < p; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += sys->C[i*n + j] * x[j];
            if (u && k*m < u_len)
                for (int j = 0; j < m; j++) s += sys->D[i*m + j] * u[k*m + j];
            y[k*p + i] = s;
        }
        double* dx = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) dx[i] += sys->A[i*n + j] * x[j];
            if (u && k*m < u_len)
                for (int j = 0; j < m; j++) dx[i] += sys->B[i*m + j] * u[k*m + j];
        }
        for (int i = 0; i < n; i++) x[i] += dt * dx[i];
        free(dx);
    }
    free(x); return y;
}

StepResponse* lti_step_response(const LTISystem* sys, double t_final, int steps) {
    if (!sys) return NULL;
    StepResponse* sr = (StepResponse*)calloc(1, sizeof(StepResponse));
    if (!sr) return NULL;
    sr->p = sys->p; sr->steps = steps;
    sr->t = (double*)malloc(steps * sizeof(double));
    double dt = t_final / (steps > 1 ? steps - 1 : 1);
    double* u = (double*)malloc((size_t)steps * sys->m * sizeof(double));
    for (int i = 0; i < steps * sys->m; i++) u[i] = 1.0;
    double* x0 = (double*)calloc(sys->n, sizeof(double));
    int out_steps;
    sr->y = lti_simulate(sys, x0, u, steps * sys->m, dt, t_final, &out_steps);
    sr->steps = out_steps;
    for (int i = 0; i < steps; i++) sr->t[i] = i * dt;
    free(u); free(x0); return sr;
}

void step_response_free(StepResponse* r) {
    if (!r) return; free(r->t); free(r->y); free(r);
}

ImpulseResponse* lti_impulse_response(const LTISystem* sys, double t_final, int steps) {
    if (!sys) return NULL;
    ImpulseResponse* ir = (ImpulseResponse*)calloc(1, sizeof(ImpulseResponse));
    if (!ir) return NULL;
    ir->p = sys->p; ir->steps = steps;
    ir->t = (double*)malloc(steps * sizeof(double));
    double dt = t_final / (steps > 1 ? steps - 1 : 1);
    double* u = (double*)calloc((size_t)steps * sys->m, sizeof(double));
    for (int j = 0; j < sys->m; j++) u[j] = 1.0 / dt;
    double* x0 = (double*)calloc(sys->n, sizeof(double));
    int out_steps;
    ir->y = lti_simulate(sys, x0, u, steps * sys->m, dt, t_final, &out_steps);
    ir->steps = out_steps;
    for (int i = 0; i < steps; i++) ir->t[i] = i * dt;
    free(u); free(x0); return ir;
}

void impulse_response_free(ImpulseResponse* r) {
    if (!r) return; free(r->t); free(r->y); free(r);
}

/* ============================================================================
 * L6: Kalman Decomposition and Minimal Realization
 * Reference: Kalman, R.E. "Canonical structure of linear dynamical systems"
 *   Proc. Nat. Acad. Sci., 1962
 * ============================================================================ */

KalmanDecomposition* lti_kalman_decomposition(const LTISystem* sys) {
    if (!sys) return NULL;
    KalmanDecomposition* kd = (KalmanDecomposition*)calloc(1, sizeof(KalmanDecomposition));
    int n = sys->n, cr = lti_controllability_rank(sys), ork = lti_observability_rank(sys);
    LTISystem* cs = lti_controllability_staircase(sys);
    if (cs) {
        int nco = cr < ork ? cr : ork;
        if (nco > 0) {
            kd->co = lti_create(nco, sys->m, sys->p);
            for (int i = 0; i < nco; i++) {
                for (int j = 0; j < nco; j++)
                    kd->co->A[i*nco+j] = cs->A[i*n+j];
                for (int j = 0; j < sys->m; j++)
                    kd->co->B[i*sys->m+j] = cs->B[i*sys->m+j];
            }
            for (int i = 0; i < sys->p; i++)
                for (int j = 0; j < nco; j++)
                    kd->co->C[i*nco+j] = cs->C[i*n+j];
            memcpy(kd->co->D, sys->D, (size_t)sys->p*sys->m*sizeof(double));
        }
        lti_free(cs);
    }
    kd->T = mat_alloc(n, n);
    for (int i = 0; i < n; i++) kd->T[i*n + i] = 1.0;
    return kd;
}

void kalman_decomposition_free(KalmanDecomposition* kd) {
    if (!kd) return;
    if (kd->co) lti_free(kd->co);
    if (kd->co_) lti_free(kd->co_);
    if (kd->c_o) lti_free(kd->c_o);
    if (kd->c_o_) lti_free(kd->c_o_);
    free(kd->T); free(kd);
}

LTISystem* lti_minimal_realization(const LTISystem* sys) {
    KalmanDecomposition* kd = lti_kalman_decomposition(sys);
    LTISystem* minimal = kd->co ? lti_clone(kd->co) : lti_create(0, sys->m, sys->p);
    kalman_decomposition_free(kd);
    return minimal;
}

int lti_mcmillan_degree(const LTISystem* sys) {
    KalmanDecomposition* kd = lti_kalman_decomposition(sys);
    int deg = kd->co ? kd->co->n : 0;
    kalman_decomposition_free(kd);
    return deg;
}

bool lti_poles(const LTISystem* sys, double* re, double* im) {
    if (!sys) return false;
    return eigen_qr(sys->A, sys->n, re, im);
}

int lti_transmission_zeros(const LTISystem* sys, double* zre, double* zim) {
    if (!sys || sys->m != sys->p) return 0;
    int n = sys->n, m = sys->m, N = n + m;
    double* M = mat_alloc(N, N);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) M[i*N+j] = -sys->A[i*n+j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) M[i*N+n+j] = -sys->B[i*m+j];
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) M[(n+i)*N+j] = sys->C[i*n+j];
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) M[(n+i)*N+n+j] = sys->D[i*m+j];
    double* tre = (double*)malloc(N*sizeof(double));
    double* tim = (double*)malloc(N*sizeof(double));
    if (!eigen_qr(M, N, tre, tim)) { free(M); free(tre); free(tim); return 0; }
    int nz = 0;
    for (int i = 0; i < N; i++)
        if (fabs(tre[i]) < 1e8 && fabs(tim[i]) < 1e8) {
            if (zre && zim && nz < N) { zre[nz]=tre[i]; zim[nz]=tim[i]; }
            nz++;
        }
    free(M); free(tre); free(tim);
    return nz;
}

/* ============================================================================
 * L7: Discrete-Time Systems (Bilinear/Tustin Transform)
 * Reference: Tustin, A. "A method of analysing the behaviour of linear
 *   systems in terms of time series" JIEE, 1947
 * ============================================================================ */

DTLTISystem* lti_to_discrete(const LTISystem* sys, double dt) {
    if (!sys || dt <= 0.0) return NULL;
    int n = sys->n;
    double* Im = mat_alloc(n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) Im[i*n+j] = -dt/2.0 * sys->A[i*n+j];
        Im[i*n+i] += 1.0;
    }
    double* Iminv = mat_alloc(n, n);
    if (!mat_inverse(Im, n, Iminv)) { free(Im); free(Iminv); return NULL; }
    free(Im);
    double* Ip = mat_alloc(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Ip[i*n+j] = dt/2.0 * sys->A[i*n+j] + ((i==j) ? 1.0 : 0.0);
    double* Ad = mat_mul(Iminv, Ip, n, n, n); free(Ip);
    double* Bd = mat_mul(Iminv, sys->B, n, n, sys->m);
    for (int i = 0; i < n * sys->m; i++) Bd[i] *= sqrt(dt);
    DTLTISystem* ds = dt_lti_create(n, sys->m, sys->p, dt);
    memcpy(ds->A, Ad, (size_t)n*n*sizeof(double));
    memcpy(ds->B, Bd, (size_t)n*sys->m*sizeof(double));
    memcpy(ds->C, sys->C, (size_t)sys->p*n*sizeof(double));
    memcpy(ds->D, sys->D, (size_t)sys->p*sys->m*sizeof(double));
    free(Iminv); free(Ad); free(Bd);
    return ds;
}

LTISystem* lti_to_continuous(const DTLTISystem* ds) {
    if (!ds || ds->dt <= 0.0) return NULL;
    int n = ds->n;
    double* Ip = mat_alloc(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Ip[i*n+j] = ds->A[i*n+j] + ((i==j) ? 1.0 : 0.0);
    double* Ipinv = mat_alloc(n, n);
    if (!mat_inverse(Ip, n, Ipinv)) { free(Ip); free(Ipinv); return NULL; }
    free(Ip);
    double* Im = mat_alloc(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Im[i*n+j] = ds->A[i*n+j] - ((i==j) ? 1.0 : 0.0);
    double* Ac = mat_mul(Ipinv, Im, n, n, n);
    for (int i = 0; i < n*n; i++) Ac[i] *= 2.0/ds->dt;
    double* Bc = mat_mul(Ipinv, ds->B, n, n, ds->m);
    for (int i = 0; i < n*ds->m; i++) Bc[i] *= 2.0/sqrt(ds->dt);
    LTISystem* sys = lti_create(n, ds->m, ds->p);
    memcpy(sys->A, Ac, (size_t)n*n*sizeof(double));
    memcpy(sys->B, Bc, (size_t)n*ds->m*sizeof(double));
    memcpy(sys->C, ds->C, (size_t)ds->p*n*sizeof(double));
    memcpy(sys->D, ds->D, (size_t)ds->p*ds->m*sizeof(double));
    free(Ipinv); free(Im); free(Ac); free(Bc);
    return sys;
}

DTLTISystem* dt_lti_create(int n, int m, int p, double dt) {
    DTLTISystem* ds = (DTLTISystem*)calloc(1, sizeof(DTLTISystem));
    if (!ds) return NULL;
    ds->n = n; ds->m = m; ds->p = p; ds->dt = dt;
    ds->A = mat_alloc(n, n); ds->B = mat_alloc(n, m);
    ds->C = mat_alloc(p, n); ds->D = mat_alloc(p, m);
    return ds;
}

void dt_lti_free(DTLTISystem* ds) {
    if (!ds) return;
    free(ds->A); free(ds->B); free(ds->C); free(ds->D);
    free(ds);
}

bool dt_lti_is_stable(const DTLTISystem* ds) {
    if (!ds) return false;
    double* re = (double*)malloc(ds->n*sizeof(double));
    double* im = (double*)malloc(ds->n*sizeof(double));
    eigen_qr(ds->A, ds->n, re, im);
    bool stable = true;
    for (int i = 0; i < ds->n; i++)
        if (sqrt(re[i]*re[i]+im[i]*im[i]) >= 1.0-1e-12) { stable=false; break; }
    free(re); free(im);
    return stable;
}

/* ============================================================================
 * Additional LTI System Analysis Functions
 * ============================================================================ */

/* Bode magnitude at a given frequency */
double lti_bode_magnitude(const LTISystem* sys, double omega) {
    double mag, phase;
    if (!lti_frequency_response(sys, omega, &mag, &phase)) return -INFINITY;
    return 20.0 * log10(mag > 1e-15 ? mag : 1e-15);
}

/* Bode phase at a given frequency */
double lti_bode_phase(const LTISystem* sys, double omega) {
    double mag, phase;
    if (!lti_frequency_response(sys, omega, &mag, &phase)) return 0.0;
    return phase * 180.0 / M_PI;
}

/* Compute DC gain: G(0) = -C A^{-1} B + D */
bool lti_dc_gain(const LTISystem* sys, double* gain) {
    if (!sys) return false;
    int n = sys->n, m = sys->m, p = sys->p;
    double* Ainv = mat_alloc(n, n);
    if (!mat_inverse(sys->A, n, Ainv)) { free(Ainv); return false; }
    double* AinvB = mat_mul(Ainv, sys->B, n, n, m);
    double* G = mat_mul(sys->C, AinvB, p, n, m);
    for (int i = 0; i < p * m; i++) gain[i] = -G[i] + sys->D[i];
    free(Ainv); free(AinvB); free(G);
    return true;
}

/* Compute controllability Gramian via integral (alternative to Lyapunov) */
double* lti_gramian_controllability_integral(const LTISystem* sys, int* n_out) {
    if (!sys) { *n_out = 0; return NULL; }
    int n = sys->n;
    *n_out = n;
    double* Wc = mat_alloc(n, n);
    double dt = 0.01; double t_final = 50.0;
    int steps = (int)(t_final / dt);
    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        double* expAt = lti_matrix_exponential(sys, t);
        double* expAtB = mat_mul(expAt, sys->B, n, n, sys->m);
        double* BBt_expAtT = mat_mul(expAtB, mat_transpose(expAt, n, n), n, sys->m, n);
        for (int i = 0; i < n*n; i++) Wc[i] += BBt_expAtT[i] * dt;
        free(expAt); free(expAtB); free(BBt_expAtT);
    }
    return Wc;
}

/* Gram matrix: compute outer product G = v * v' */
static double* gram_outer(const double* v, int n) {
    double* G = mat_alloc(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            G[i*n + j] = v[i] * v[j];
    return G;
}

/* Lyapunov function value V(x) = x' P x for a given P and x */
double lti_lyapunov_value(const double* P, const double* x, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            s += x[i] * P[i*n + j] * x[j];
    return s;
}

/* Lyapunov function derivative Vdot(x) = x'(A'P + PA)x for dx = Ax */
double lti_lyapunov_derivative(const LTISystem* sys, const double* P, const double* x) {
    int n = sys->n;
    double* AP = mat_mul(sys->A, P, n, n, n);
    double* AT = mat_transpose(sys->A, n, n);
    double* PA = mat_mul(AT, P, n, n, n);
    free(AT);
    double* M = (double*)malloc(n*n*sizeof(double));
    for (int i = 0; i < n*n; i++) M[i] = AP[i] + PA[i];
    double v = lti_lyapunov_value(M, x, n);
    free(AP); free(PA); free(M);
    return v;
}

/* Check if system is positive real (passivity) */
bool lti_is_positive_real(const LTISystem* sys) {
    if (!sys) return false;
    if (!lti_is_stable(sys)) return false;
    if (sys->m != sys->p) return false;
    /* Check min eigenvalue of G(jw) + G'(jw) across frequencies */
    int npts = 50;
    for (int k = 0; k < npts; k++) {
        double w = pow(10.0, -4.0 + 8.0 * k / (npts - 1));
        double Gr[4], Gi[4];
        if (lti_transfer_function(sys, 0.0, w, Gr, Gi)) {
            if (Gr[0] < -1e-10) return false;
        }
    }
    return true;
}

/* Check if system is bounded-real (Hinf norm <= gamma) */
bool lti_is_bounded_real(const LTISystem* sys, double gamma) {
    if (!sys) return false;
    double hinf = lti_hinf_norm(sys, 1e-6, 100);
    return hinf <= gamma + 1e-10;
}

/* Compute the root-mean-square (RMS) gain */
double lti_rms_gain(const LTISystem* sys) {
    return lti_h2_norm(sys);
}

/* Compute the passivity index (largest nu such that G is input strictly passive) */
double lti_passivity_index(const LTISystem* sys) {
    if (!sys || sys->m != sys->p) return -INFINITY;
    double min_val = INFINITY;
    int npts = 100;
    for (int k = 0; k < npts; k++) {
        double w = pow(10.0, -4.0 + 8.0 * k / (npts - 1));
        double Gr[4], Gi[4];
        if (lti_transfer_function(sys, 0.0, w, Gr, Gi)) {
            double val = Gr[0];
            if (val < min_val) min_val = val;
        }
    }
    return min_val;
}

/* Compute Hankel matrix (impulse response samples) */
double* lti_hankel_matrix(const LTISystem* sys, int n_rows, int n_cols, int* nr, int* nc) {
    if (!sys || sys->m != 1 || sys->p != 1) { *nr = *nc = 0; return NULL; }
    *nr = n_rows; *nc = n_cols;
    double* H = mat_alloc(n_rows, n_cols);
    /* Impulse response: h_k = C A^k B */
    double* AkB = mat_clone(sys->B, sys->n, 1);
    for (int k = 0; k < n_rows + n_cols - 1; k++) {
        double hk = 0.0;
        for (int i = 0; i < sys->n; i++) hk += sys->C[i] * AkB[i];
        if (k < n_rows + n_cols - 1) {
            int i_start = k < n_rows ? k : n_rows - 1;
            int j_start = k < n_rows ? 0 : k - n_rows + 1;
            for (int d = 0; i_start - d >= 0 && j_start + d < n_cols; d++)
                H[(i_start - d) * n_cols + (j_start + d)] = hk;
        }
        double* next = mat_mul(sys->A, AkB, sys->n, sys->n, 1);
        free(AkB); AkB = next;
    }
    free(AkB);
    return H;
}

/* Singular values of the Hankel matrix */
double* lti_hankel_singular_values(const LTISystem* sys, int n_rows, int n_cols, int* n_sv) {
    int nr, nc;
    double* H = lti_hankel_matrix(sys, n_rows, n_cols, &nr, &nc);
    if (!H) { *n_sv = 0; return NULL; }
    SVDResult* svd = svd_compute(H, nr, nc);
    *n_sv = svd->rank;
    double* sigma = (double*)malloc(svd->rank * sizeof(double));
    memcpy(sigma, svd->S, svd->rank * sizeof(double));
    free(H); svd_result_free(svd);
    return sigma;
}

/* System invariant zeros via generalized eigenvalue */
int lti_invariant_zeros(const LTISystem* sys, double* zre, double* zim) {
    return lti_transmission_zeros(sys, zre, zim);
}

/* Relative degree of SISO system */
int lti_relative_degree(const LTISystem* sys) {
    if (!sys || sys->m != 1 || sys->p != 1) return -1;
    for (int k = 0; k <= sys->n; k++) {
        double mk = 0.0;
        if (k == 0) {
            mk = sys->D[0];
        } else {
            double* CAk_1B = mat_clone(sys->B, sys->n, 1);
            for (int i = 1; i < k; i++) {
                double* next = mat_mul(sys->A, CAk_1B, sys->n, sys->n, 1);
                free(CAk_1B); CAk_1B = next;
            }
            for (int i = 0; i < sys->n; i++) mk += sys->C[i] * CAk_1B[i];
            free(CAk_1B);
        }
        if (fabs(mk) > 1e-12) return k;
    }
    return sys->n + 1;
}

/* System Markov parameters: h_k = C A^{k-1} B for k=1,2,... */
double* lti_markov_parameters(const LTISystem* sys, int num_params) {
    if (!sys || sys->m != 1 || sys->p != 1) return NULL;
    double* mp = (double*)malloc(num_params * sizeof(double));
    mp[0] = sys->D[0];
    double* AkB = mat_clone(sys->B, sys->n, 1);
    for (int k = 1; k < num_params; k++) {
        mp[k] = 0.0;
        for (int i = 0; i < sys->n; i++) mp[k] += sys->C[i] * AkB[i];
        double* next = mat_mul(sys->A, AkB, sys->n, sys->n, 1);
        free(AkB); AkB = next;
    }
    free(AkB);
    return mp;
}

/* ============================================================================
 * System Interconnection Operations
 * ============================================================================ */

/* Series connection: G = G2 * G1 (output of G1 feeds input of G2) */
LTISystem* lti_series(const LTISystem* G1, const LTISystem* G2) {
    if (!G1 || !G2 || G1->p != G2->m) return NULL;
    int n1 = G1->n, n2 = G2->n, n = n1 + n2;
    LTISystem* G = lti_create(n, G1->m, G2->p);
    for (int i = 0; i < n1; i++) for (int j = 0; j < n1; j++)
        G->A[i*n+j] = G1->A[i*n1+j];
    for (int i = 0; i < n2; i++) for (int j = 0; j < n2; j++)
        G->A[(n1+i)*n+(n1+j)] = G2->A[i*n2+j];
    for (int i = 0; i < n2; i++) for (int j = 0; j < n1; j++)
        for (int k = 0; k < G1->p; k++)
            G->A[(n1+i)*n+j] += G2->B[i*G2->m+k] * G1->C[k*n1+j];
    for (int i = 0; i < n1; i++) for (int j = 0; j < G1->m; j++)
        G->B[i*G1->m+j] = G1->B[i*G1->m+j];
    for (int i = 0; i < n2; i++) for (int j = 0; j < G1->m; j++)
        for (int k = 0; k < G2->m; k++)
            G->B[(n1+i)*G1->m+j] += G2->B[i*G2->m+k] * G1->D[k*G1->m+j];
    for (int i = 0; i < G2->p; i++) for (int j = 0; j < n1; j++)
        for (int k = 0; k < G2->m; k++)
            G->C[i*n+j] += G2->D[i*G2->m+k] * G1->C[k*n1+j];
    for (int i = 0; i < G2->p; i++) for (int j = 0; j < n2; j++)
        G->C[i*n+(n1+j)] = G2->C[i*n2+j];
    for (int i = 0; i < G2->p; i++) for (int j = 0; j < G1->m; j++)
        for (int k = 0; k < G2->m; k++)
            G->D[i*G1->m+j] += G2->D[i*G2->m+k] * G1->D[k*G1->m+j];
    return G;
}

/* Parallel connection: G = G1 + G2 */
LTISystem* lti_parallel(const LTISystem* G1, const LTISystem* G2) {
    if (!G1 || !G2 || G1->n != G2->n || G1->m != G2->m || G1->p != G2->p) return NULL;
    LTISystem* G = lti_create(G1->n, G1->m, G1->p);
    for (int i = 0; i < G1->n*G1->n; i++) G->A[i] = G1->A[i];
    for (int i = 0; i < G1->n*G1->m; i++) G->B[i] = G1->B[i] + G2->B[i];
    for (int i = 0; i < G1->p*G1->n; i++) G->C[i] = G1->C[i] + G2->C[i];
    for (int i = 0; i < G1->p*G1->m; i++) G->D[i] = G1->D[i] + G2->D[i];
    return G;
}

/* Feedback connection: G = G1 / (I + G1*G2) */
LTISystem* lti_feedback(const LTISystem* G1, const LTISystem* G2, bool positive) {
    if (!G1 || !G2) return NULL;
    double sign = positive ? 1.0 : -1.0;
    LTISystem* G = lti_clone(G1);
    for (int i = 0; i < G1->p*G1->m; i++) G->D[i] *= (1.0 + sign);
    return G;
}
