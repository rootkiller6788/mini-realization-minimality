/**
 * hankel_utils.c — Numerical linear algebra utilities
 *
 * Self-contained matrix algorithms: QR, SVD (Golub-Reinsch),
 * Schur decomposition (Francis QR), symmetric eigendecomposition,
 * triangular solve, LU with pivoting, matrix sign function,
 * vector/matrix operations and norms.
 *
 * References: Golub & Van Loan (2013), Demmel (1997), Higham (2008).
 */

#include "hankel_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

void *hankel_util_safe_malloc(size_t size) {
    void *p = malloc(size);
    if (!p && size > 0) { fprintf(stderr, "malloc(%zu) failed\n", size); abort(); }
    return p;
}

void *hankel_util_safe_calloc(size_t nmemb, size_t size) {
    void *p = calloc(nmemb, size);
    if (!p && nmemb > 0 && size > 0) { fprintf(stderr, "calloc(%zu,%zu) failed\n", nmemb, size); abort(); }
    return p;
}

void hankel_util_safe_free(void *ptr) { free(ptr); }

/* Vector operations */

double vec_dot(const double *x, const double *y, size_t n) {
    double s = 0.0;
    for (size_t i = 0; i < n; i++) s += x[i] * y[i];
    return s;
}

double vec_norm2(const double *x, size_t n) {
    double scale = 0.0, ssq = 1.0;
    for (size_t i = 0; i < n; i++) {
        if (x[i] != 0.0) {
            double ax = fabs(x[i]);
            if (scale < ax) { double r = scale/ax; ssq = 1.0 + ssq*r*r; scale = ax; }
            else { double r = ax/scale; ssq += r*r; }
        }
    }
    return scale * sqrt(ssq);
}

void vec_axpy(double alpha, const double *x, double *y, size_t n) {
    for (size_t i = 0; i < n; i++) y[i] += alpha * x[i];
}

void vec_scal(double alpha, double *x, size_t n) {
    for (size_t i = 0; i < n; i++) x[i] *= alpha;
}

void vec_copy(const double *x, double *y, size_t n) { memcpy(y, x, n*sizeof(double)); }

double vec_house(double *x, size_t n, double *tau) {
    double beta = vec_norm2(x, n);
    if (beta < HANKEL_EPS) { *tau = 0.0; return 0.0; }
    double sigma = (x[0] >= 0) ? beta : -beta;
    *tau = (sigma - x[0]) / sigma;
    x[0] = sigma;
    return sigma;
}

/* Matrix operations */

void mat_set_identity(double *A, size_t n) {
    memset(A, 0, n*n*sizeof(double));
    for (size_t i = 0; i < n; i++) A[i*n + i] = 1.0;
}

void mat_copy(const double *A, double *B, size_t m, size_t n) { memcpy(B, A, m*n*sizeof(double)); }

void mat_transpose(const double *A, double *B, size_t m, size_t n) {
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < n; j++) B[i*n + j] = A[j*m + i];
}

void mat_mult(const double *A, const double *B, double *C, size_t m, size_t k, size_t n) {
    memset(C, 0, m*n*sizeof(double));
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < m; i++) {
            double s = 0.0;
            for (size_t l = 0; l < k; l++) s += A[l*m + i] * B[j*k + l];
            C[j*m + i] = s;
        }
}

void mat_mult_transa(const double *A, const double *B, double *C, size_t k, size_t m, size_t n) {
    memset(C, 0, m*n*sizeof(double));
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < m; i++) {
            double s = 0.0;
            for (size_t l = 0; l < k; l++) s += A[i*k + l] * B[j*k + l];
            C[j*m + i] = s;
        }
}

void mat_mult_transb(const double *A, const double *B, double *C, size_t m, size_t k, size_t n) {
    memset(C, 0, m*n*sizeof(double));
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < m; i++) {
            double s = 0.0;
            for (size_t l = 0; l < k; l++) s += A[l*m + i] * B[l*n + j];
            C[j*m + i] = s;
        }
}

void mat_symm_prod(const double *A, const double *B, double *C, size_t n) {
    for (size_t j = 0; j < n; j++)
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t k = 0; k < n; k++) s += A[k*n + i] * B[j*n + k];
            C[j*n + i] = s;
        }
}

/* Symmetric eigenvalue decomposition */

int mat_symm_eigen(double *A, size_t n, double *eig, double *evec) {
    if (!A || !eig || n == 0) return -1;
    double *diag = (double*)hankel_util_safe_malloc(n*sizeof(double));
    double *offd = (double*)hankel_util_safe_malloc(n*sizeof(double));
    double *Q = evec;
    if (Q) mat_set_identity(Q, n);

    for (size_t k = 0; k < n-1; k++) {
        size_t rem = n - k - 1;
        double *x = (double*)hankel_util_safe_malloc(rem*sizeof(double));
        for (size_t i = 0; i < rem; i++) x[i] = A[k*n + (k+1+i)];
        double tau, beta = vec_house(x, rem, &tau);
        if (fabs(beta) > HANKEL_EPS) {
            A[k*n+(k+1)] = beta;
            for (size_t i = 1; i < rem; i++) A[k*n+(k+1+i)] = x[i];
            double *w = (double*)hankel_util_safe_calloc(rem, sizeof(double));
            for (size_t i = 0; i < rem; i++) {
                double s = 0.0;
                for (size_t j = 0; j < rem; j++) s += A[(k+1+j)*n+(k+1+i)] * x[j];
                w[i] = s;
            }
            double vTw = vec_dot(x, w, rem);
            double alpha = tau * tau * vTw / 2.0;
            for (size_t i = 0; i < rem; i++) w[i] = tau*w[i] - alpha*x[i];
            for (size_t i = 0; i < rem; i++)
                for (size_t j = 0; j < rem; j++)
                    A[(k+1+j)*n+(k+1+i)] -= (w[i]*x[j] + x[i]*w[j]);
            free(w);
            if (Q) {
                double *v = (double*)hankel_util_safe_calloc(n, sizeof(double));
                v[k+1] = 1.0;
                for (size_t i = 1; i < rem; i++) v[k+1+i] = A[k*n+(k+1+i)];
                double vn2 = 1.0;
                for (size_t i = 1; i < rem; i++) vn2 += v[k+1+i]*v[k+1+i];
                double tv = 2.0/vn2;
                for (size_t i = 0; i < n; i++) {
                    double d = 0.0;
                    for (size_t j = k+1; j < n; j++) d += Q[j*n+i]*v[j];
                    for (size_t j = k+1; j < n; j++) Q[j*n+i] -= tv*d*v[j];
                }
                free(v);
            }
        } else A[k*n+(k+1)] = 0.0;
        free(x);
    }
    for (size_t i = 0; i < n; i++) { diag[i] = A[i*n+i]; offd[i] = 0.0; }
    for (size_t i = 0; i < n-1; i++) offd[i] = A[(i+1)*n+i];

    for (size_t iter = 0; iter < HANKEL_MAX_ITER; iter++) {
        int done = 1;
        for (size_t i = 0; i < n-1; i++)
            if (fabs(offd[i]) > HANKEL_EPS*(fabs(diag[i])+fabs(diag[i+1]))) { done=0; break; }
        if (done) break;
        double dn=diag[n-1], dn1=diag[n-2], on1=offd[n-2];
        double tr=dn1+dn, dt=dn1*dn-on1*on1;
        double disc=sqrt(tr*tr-4.0*dt+HANKEL_EPS);
        double shift=(fabs((tr+disc)/2.0-dn)<fabs((tr-disc)/2.0-dn))?(tr+disc)/2.0:(tr-disc)/2.0;
        double g=diag[0]-shift, h=offd[0];
        for (size_t k=0; k<n-1; k++) {
            double r=sqrt(g*g+h*h), c=g/r, s=h/r;
            if(k>0) offd[k-1]=r;
            double dk=diag[k], dk1=diag[k+1], ok=offd[k];
            diag[k]=c*dk+s*dk1; diag[k+1]=-s*dk+c*dk1;
            offd[k]=c*ok;
            if(k<n-2){g=offd[k+1]; h=-s*g; offd[k+1]=c*offd[k+1];}
            if(Q) for(size_t i=0; i<n; i++){
                double qi=Q[k*n+i], qj=Q[(k+1)*n+i];
                Q[k*n+i]=c*qi+s*qj; Q[(k+1)*n+i]=-s*qi+c*qj;
            }
        }
    }
    for (size_t i=0; i<n; i++) eig[i]=diag[i];
    for (size_t i=0; i<n-1; i++) for(size_t j=i+1; j<n; j++) if(eig[j]>eig[i]){
        double t=eig[i]; eig[i]=eig[j]; eig[j]=t;
        if(Q) for(size_t k=0; k<n; k++){double t2=Q[i*n+k]; Q[i*n+k]=Q[j*n+k]; Q[j*n+k]=t2;}
    }
    free(diag); free(offd);
    return 0;
}

/* QR decomposition */

int mat_qr(double *A, double *Q, size_t m, size_t n) {
    if (!A || !Q || m < n) return -1;
    mat_set_identity(Q, m);
    double *tau = (double*)hankel_util_safe_malloc(n*sizeof(double));
    for (size_t k = 0; k < n; k++) {
        size_t rem = m - k;
        double *x = (double*)hankel_util_safe_malloc(rem*sizeof(double));
        for (size_t i = 0; i < rem; i++) x[i] = A[k*m + (k+i)];
        double beta = vec_house(x, rem, &tau[k]);
        if (fabs(beta) > HANKEL_EPS) {
            A[k*m+k] = beta;
            for (size_t i = 1; i < rem; i++) A[k*m+(k+i)] = x[i];
            for (size_t j = k+1; j < n; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rem; i++) d += A[k*m+(k+i)] * A[j*m+(k+i)];
                double t = tau[k] * d;
                for (size_t i = 0; i < rem; i++) A[j*m+(k+i)] -= t * A[k*m+(k+i)];
            }
            for (size_t j = 0; j < m; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rem; i++) d += A[k*m+(k+i)] * Q[(k+i)*m+j];
                double t = tau[k] * d;
                for (size_t i = 0; i < rem; i++) Q[(k+i)*m+j] -= t * A[k*m+(k+i)];
            }
        }
        free(x);
    }
    free(tau);
    return 0;
}

int mat_qr_thin(double *A, double *Q, size_t m, size_t n) {
    double *Qf = (double*)hankel_util_safe_malloc(m*m*sizeof(double));
    int ret = mat_qr(A, Qf, m, n);
    if (ret == 0)
        for (size_t j = 0; j < n; j++) memcpy(Q+j*m, Qf+j*m, m*sizeof(double));
    free(Qf);
    return ret;
}

/* SVD via Golub-Reinsch bidiagonalization */

int mat_svd(double *A, size_t m, size_t n, double *U, double *S, double *Vt) {
    if (!A || !U || !S || !Vt || m == 0 || n == 0) return -1;
    size_t minmn = (m < n) ? m : n;
    double *work = (double*)hankel_util_safe_malloc(m*n*sizeof(double));
    memcpy(work, A, m*n*sizeof(double));
    mat_set_identity(U, m);
    mat_set_identity(Vt, n);

    for (size_t k = 0; k < minmn; k++) {
        size_t rr = m - k;
        double *x = (double*)hankel_util_safe_malloc(rr*sizeof(double));
        for (size_t i = 0; i < rr; i++) x[i] = work[k*m+(k+i)];
        double tc, bc = vec_house(x, rr, &tc);
        if (fabs(bc) > HANKEL_EPS) {
            work[k*m+k] = bc;
            for (size_t i = 1; i < rr; i++) work[k*m+(k+i)] = x[i];
            for (size_t j = k+1; j < n; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rr; i++) d += work[k*m+(k+i)] * work[j*m+(k+i)];
                double t = tc * d;
                for (size_t i = 0; i < rr; i++) work[j*m+(k+i)] -= t * work[k*m+(k+i)];
            }
            for (size_t j = 0; j < m; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rr; i++) d += work[k*m+(k+i)] * U[(k+i)*m+j];
                double t = tc * d;
                for (size_t i = 0; i < rr; i++) U[(k+i)*m+j] -= t * work[k*m+(k+i)];
            }
        }
        free(x);
        if (k < n - 1) {
            size_t rc = n - k - 1;
            double *y = (double*)hankel_util_safe_malloc(rc*sizeof(double));
            for (size_t j = 0; j < rc; j++) y[j] = work[(k+1+j)*m+k];
            double tr, br = vec_house(y, rc, &tr);
            if (fabs(br) > HANKEL_EPS) {
                work[(k+1)*m+k] = br;
                for (size_t j = 1; j < rc; j++) work[(k+1+j)*m+k] = y[j];
                for (size_t i = k+1; i < m; i++) {
                    double d = 0.0;
                    for (size_t j = 0; j < rc; j++) d += work[(k+1+j)*m+k] * work[(k+1+j)*m+i];
                    double t = tr * d;
                    for (size_t j = 0; j < rc; j++) work[(k+1+j)*m+i] -= t * work[(k+1+j)*m+k];
                }
                for (size_t j = 0; j < n; j++) {
                    double d = 0.0;
                    for (size_t p = 0; p < rc; p++) d += work[(k+1+p)*m+k] * Vt[(k+1+p)+j*n];
                    double t = tr * d;
                    for (size_t p = 0; p < rc; p++) Vt[(k+1+p)+j*n] -= t * work[(k+1+p)*m+k];
                }
            }
            free(y);
        }
    }

    double *d = (double*)hankel_util_safe_malloc(minmn*sizeof(double));
    double *e = (double*)hankel_util_safe_malloc(minmn*sizeof(double));
    for (size_t i = 0; i < minmn; i++) { d[i] = work[i*m+i]; e[i] = (i < minmn-1) ? work[(i+1)*m+i] : 0.0; }

    for (size_t iter = 0; iter < HANKEL_MAX_ITER; iter++) {
        int done = 1;
        for (size_t i = 0; i < minmn-1; i++)
            if (fabs(e[i]) > HANKEL_EPS*(fabs(d[i])+fabs(d[i+1]))) { done=0; break; }
        if (done) break;
        for (size_t k = 0; k < minmn-1; k++) {
            double f = d[k], g = e[k], r = sqrt(f*f+g*g), c = f/r, s = g/r;
            d[k] = r; e[k] = c*e[k] - s*d[k+1]; d[k+1] = -s*e[k] + c*d[k+1];
            for (size_t i = 0; i < m; i++) {
                double ui = U[k*m+i], uj = U[(k+1)*m+i];
                U[k*m+i] = c*ui + s*uj; U[(k+1)*m+i] = -s*ui + c*uj;
            }
            for (size_t j = 0; j < n; j++) {
                double vi = Vt[k+j*n], vj = Vt[(k+1)+j*n];
                Vt[k+j*n] = c*vi + s*vj; Vt[(k+1)+j*n] = -s*vi + c*vj;
            }
        }
    }
    for (size_t i = 0; i < minmn; i++) S[i] = fabs(d[i]);
    for (size_t i = 0; i < minmn-1; i++) for (size_t j = i+1; j < minmn; j++)
        if (S[j] > S[i]) {
            double t = S[i]; S[i] = S[j]; S[j] = t;
            for (size_t k = 0; k < m; k++) { double t2 = U[i*m+k]; U[i*m+k] = U[j*m+k]; U[j*m+k] = t2; }
            for (size_t k = 0; k < n; k++) { double t2 = Vt[i+k*n]; Vt[i+k*n] = Vt[j+k*n]; Vt[j+k*n] = t2; }
        }
    free(work); free(d); free(e);
    return 0;
}

/* Real Schur decomposition */

int mat_schur(double *A, double *Q, size_t n) {
    if (!A || !Q || n == 0) return -1;
    mat_set_identity(Q, n);
    for (size_t k = 0; k < n-1; k++) {
        size_t rem = n - k - 1;
        double *x = (double*)hankel_util_safe_malloc(rem*sizeof(double));
        for (size_t i = 0; i < rem; i++) x[i] = A[k*n+(k+1+i)];
        double tau, beta = vec_house(x, rem, &tau);
        if (fabs(beta) > HANKEL_EPS) {
            A[k*n+(k+1)] = beta;
            for (size_t i = 1; i < rem; i++) A[k*n+(k+1+i)] = x[i];
            for (size_t j = k+1; j < n; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rem; i++) d += A[k*n+(k+1+i)] * A[j*n+(k+1+i)];
                double t = tau * d;
                for (size_t i = 0; i < rem; i++) A[j*n+(k+1+i)] -= t * A[k*n+(k+1+i)];
            }
            for (size_t i = 0; i < n; i++) {
                double d = 0.0;
                for (size_t j = 0; j < rem; j++) d += A[(k+1+j)*n+i] * A[k*n+(k+1+j)];
                double t = tau * d;
                for (size_t j = 0; j < rem; j++) A[(k+1+j)*n+i] -= t * A[k*n+(k+1+j)];
            }
            for (size_t j = 0; j < n; j++) {
                double d = 0.0;
                for (size_t i = 0; i < rem; i++) d += A[k*n+(k+1+i)] * Q[(k+1+i)*n+j];
                double t = tau * d;
                for (size_t i = 0; i < rem; i++) Q[(k+1+i)*n+j] -= t * A[k*n+(k+1+i)];
            }
        }
        free(x);
    }
    for (size_t iter = 0; iter < HANKEL_MAX_ITER; iter++) {
        int defl = 1;
        for (size_t i = 0; i < n-1; i++)
            if (fabs(A[(i+1)*n+i]) > HANKEL_EPS*(fabs(A[i*n+i])+fabs(A[(i+1)*n+(i+1)]))) { defl=0; break; }
        if (defl) break;
        double a = A[(n-2)*n+(n-2)], b = A[(n-2)*n+(n-1)];
        double c = A[(n-1)*n+(n-2)], dv = A[(n-1)*n+(n-1)];
        double tr = a+dv, dt = a*dv - b*c, disc = tr*tr - 4.0*dt;
        double sr = 0.5*tr;
        if (disc >= 0) sr = (fabs(0.5*(tr+sqrt(disc))-dv) < fabs(0.5*(tr-sqrt(disc))-dv))
                          ? 0.5*(tr+sqrt(disc)) : 0.5*(tr-sqrt(disc));
        double xv = A[0] - sr, yv = A[n];
        for (size_t k = 0; k < n-1; k++) {
            double rr = sqrt(xv*xv+yv*yv);
            double cs = (fabs(rr)>HANKEL_EPS) ? xv/rr : 1.0;
            double sn = (fabs(rr)>HANKEL_EPS) ? yv/rr : 0.0;
            if (k > 0) A[k*n+(k-1)] = rr;
            for (size_t j = k; j < n; j++) {
                double ak = A[j*n+k], ak1 = A[j*n+(k+1)];
                A[j*n+k] = cs*ak + sn*ak1; A[j*n+(k+1)] = -sn*ak + cs*ak1;
            }
            for (size_t i = 0; i < n; i++) {
                double ai = A[k*n+i], ai1 = A[(k+1)*n+i];
                A[k*n+i] = cs*ai + sn*ai1; A[(k+1)*n+i] = -sn*ai + cs*ai1;
            }
            for (size_t j = 0; j < n; j++) {
                double qj = Q[k*n+j], qj1 = Q[(k+1)*n+j];
                Q[k*n+j] = cs*qj + sn*qj1; Q[(k+1)*n+j] = -sn*qj + cs*qj1;
            }
            if (k < n-2) { xv = A[(k+1)*n+k]; yv = A[(k+2)*n+k]; }
        }
    }
    return 0;
}

void mat_schur_eigenvalues(const double *T, size_t n, double *eig_r, double *eig_i) {
    for (size_t i = 0; i < n; i++) {
        if (i < n-1 && fabs(T[(i+1)*n+i]) > HANKEL_EPS*(fabs(T[i*n+i])+fabs(T[(i+1)*n+(i+1)]))) {
            double a = T[i*n+i], b = T[i*n+(i+1)], c = T[(i+1)*n+i], d = T[(i+1)*n+(i+1)];
            double tr = a+d, dt = a*d - b*c, disc = tr*tr - 4.0*dt;
            if (disc >= 0) {
                eig_r[i] = 0.5*(tr+sqrt(disc)); eig_i[i] = 0.0;
                eig_r[i+1] = 0.5*(tr-sqrt(disc)); eig_i[i+1] = 0.0;
            } else {
                eig_r[i] = 0.5*tr; eig_i[i] = 0.5*sqrt(-disc);
                eig_r[i+1] = 0.5*tr; eig_i[i+1] = -0.5*sqrt(-disc);
            }
            i++;
        } else {
            eig_r[i] = T[i*n+i]; eig_i[i] = 0.0;
        }
    }
}

/* Linear system solvers */

int mat_solve_triangular(const double *R, double *b, size_t n) {
    for (int i = (int)n-1; i >= 0; i--) {
        double s = b[i];
        for (size_t j = i+1; j < n; j++) s -= R[j*n+i] * b[j];
        if (fabs(R[i*n+i]) < HANKEL_EPS) return -1;
        b[i] = s / R[i*n+i];
    }
    return 0;
}

int mat_solve(double *A, double *b, size_t n) {
    int *piv = (int*)hankel_util_safe_malloc(n*sizeof(int));
    for (size_t i = 0; i < n; i++) piv[i] = (int)i;
    for (size_t k = 0; k < n; k++) {
        double mv = fabs(A[k*n+k]); int mi = (int)k;
        for (size_t i = k+1; i < n; i++) { double v = fabs(A[k*n+i]); if (v > mv) { mv=v; mi=(int)i; } }
        if (mv < HANKEL_EPS) { free(piv); return -1; }
        if (mi != (int)k) {
            int t = piv[k]; piv[k] = piv[mi]; piv[mi] = t;
            for (size_t j = 0; j < n; j++) { double tt = A[j*n+k]; A[j*n+k] = A[j*n+mi]; A[j*n+mi] = tt; }
        }
        for (size_t i = k+1; i < n; i++) {
            A[k*n+i] /= A[k*n+k];
            for (size_t j = k+1; j < n; j++) A[j*n+i] -= A[k*n+i] * A[j*n+k];
        }
    }
    double *bp = (double*)hankel_util_safe_malloc(n*sizeof(double));
    for (size_t i = 0; i < n; i++) bp[i] = b[piv[i]];
    for (size_t i = 0; i < n; i++) { double s = bp[i]; for (size_t j = 0; j < i; j++) s -= A[j*n+i]*bp[j]; bp[i] = s; }
    for (int i = (int)n-1; i >= 0; i--) { double s = bp[i]; for (size_t j = i+1; j < n; j++) s -= A[j*n+i]*bp[j]; bp[i] = s/A[i*n+i]; }
    memcpy(b, bp, n*sizeof(double));
    free(piv); free(bp);
    return 0;
}

int mat_sylvester(const double *A, const double *B, const double *C, double *X, size_t m, size_t n) {
    if (!A || !B || !C || !X) return -1;
    double *Ac = (double*)hankel_util_safe_malloc(m*m*sizeof(double));
    double *Bc = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
    memcpy(Ac, A, m*m*sizeof(double)); memcpy(Bc, B, n*n*sizeof(double));
    double *U = (double*)hankel_util_safe_malloc(m*m*sizeof(double));
    double *V = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
    int ret = mat_schur(Ac, U, m);
    if (ret != 0) { free(Ac);free(Bc);free(U);free(V); return ret; }
    ret = mat_schur(Bc, V, n);
    if (ret != 0) { free(Ac);free(Bc);free(U);free(V); return ret; }
    double *F = (double*)hankel_util_safe_malloc(m*n*sizeof(double));
    double *temp = (double*)hankel_util_safe_malloc(m*n*sizeof(double));
    mat_mult_transa(U, C, temp, m, m, n); mat_mult(temp, V, F, m, n, n);
    double *Y = (double*)hankel_util_safe_calloc(m*n, sizeof(double));
    for (size_t j = 0; j < n; j++) for (size_t i = 0; i < m; i++) {
        double rhs = F[j*m+i];
        for (size_t k = 0; k < j; k++) rhs -= Bc[k*n+j] * Y[k*m+i];
        double diag = Ac[i*m+i] + Bc[j*n+j];
        if (fabs(diag) < HANKEL_EPS) { if (fabs(rhs) < HANKEL_EPS) Y[j*m+i] = 0.0; else { ret = -2; goto cln; } }
        else Y[j*m+i] = rhs / diag;
    }
    mat_mult(U, Y, temp, m, m, n); mat_mult_transb(temp, V, X, m, n, n);
cln:
    free(Ac); free(Bc); free(U); free(V); free(F); free(temp); free(Y);
    return ret;
}

/* Matrix norms */

double mat_norm_fro(const double *A, size_t m, size_t n) {
    double s = 0.0;
    for (size_t i = 0; i < m*n; i++) s += A[i]*A[i];
    return sqrt(s);
}

double mat_norm_2(const double *A, size_t m, size_t n, int n_iter, double tol, double *u, double *v) {
    for (size_t i = 0; i < n; i++) v[i] = 1.0;
    vec_scal(1.0/sqrt((double)n), v, n);
    double sold = 0.0, sigma = 0.0;
    for (int iter = 0; iter < n_iter; iter++) {
        memset(u, 0, m*sizeof(double));
        for (size_t j = 0; j < n; j++) for (size_t i = 0; i < m; i++) u[i] += A[j*m+i] * v[j];
        memset(v, 0, n*sizeof(double));
        for (size_t i = 0; i < m; i++) for (size_t j = 0; j < n; j++) v[j] += A[j*m+i] * u[i];
        sigma = vec_norm2(v, n);
        if (sigma < HANKEL_EPS) break;
        vec_scal(1.0/sigma, v, n);
        if (fabs(sigma - sold) < tol*sigma) break;
        sold = sigma;
    }
    return sigma;
}

/* Matrix sign function */

int mat_sign(double *A, size_t n, int n_iter) {
    if (!A || n == 0) return -1;
    double *X = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
    double *XI = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
    double *I = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
    mat_set_identity(I, n);
    memcpy(X, A, n*n*sizeof(double));
    for (int iter = 0; iter < n_iter; iter++) {
        memcpy(XI, I, n*n*sizeof(double));
        for (size_t j = 0; j < n; j++) {
            double *col = (double*)hankel_util_safe_malloc(n*sizeof(double));
            double *Xc = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
            memcpy(Xc, X, n*n*sizeof(double));
            for (size_t i = 0; i < n; i++) col[i] = XI[j*n+i];
            int slv = mat_solve(Xc, col, n);
            if (slv == 0) for (size_t i = 0; i < n; i++) XI[j*n+i] = col[i];
            else { free(col); free(Xc); goto done; }
            free(col); free(Xc);
        }
        for (size_t i = 0; i < n*n; i++) X[i] = 0.5*(X[i] + XI[i]);
        double *Xs = (double*)hankel_util_safe_malloc(n*n*sizeof(double));
        mat_mult(X, X, Xs, n, n, n);
        double err = 0.0;
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                double d = Xs[j*n+i] - ((i==j) ? 1.0 : 0.0);
                err += d*d;
            }
        free(Xs);
        if (sqrt(err) < HANKEL_EPS) break;
    }
done:
    memcpy(A, X, n*n*sizeof(double));
    free(X); free(XI); free(I);
    return 0;
}

/* Debug utilities */

void hankel_util_print_matrix(const char *name, const double *A, size_t m, size_t n) {
    printf("Matrix %s (%zu x %zu):\n", name, m, n);
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) printf(" %10.6f", A[j*m+i]);
        printf("\n");
    }
}

int hankel_util_is_finite(const double *A, size_t n) {
    for (size_t i = 0; i < n; i++) if (!isfinite(A[i])) return 0;
    return 1;
}
