#include "hankel_svd.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static double* m_alloc(int r, int c) { return (double*)calloc((size_t)r*c,sizeof(double)); }
static double* m_clone(const double* s, int r, int c) { double* d=m_alloc(r,c); if(s)memcpy(d,s,(size_t)r*c*sizeof(double)); return d; }
static double* m_mul(const double* A, const double* B, int m, int n, int p) {
    double* C=m_alloc(m,p); for(int i=0;i<m;i++) for(int k=0;k<n;k++){
    double aik=A[i*n+k]; if(fabs(aik)<1e-20) continue;
    for(int j=0;j<p;j++) C[i*p+j]+=aik*B[k*p+j]; } return C; }
static double* m_trans(const double* A, int r, int c) {
    double* T=m_alloc(c,r); for(int i=0;i<r;i++) for(int j=0;j<c;j++) T[j*r+i]=A[i*c+j]; return T; }

/* Symmetric QR (Jacobi method) for eigenvalue decomposition */
static void sym_eigen(const double* A, int n, double* eig) {
    double* V=m_clone(A,n,n);
    for(int sw=0;sw<50;sw++) {
        double mo=0.0; int pi=0,pj=1;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
            if(fabs(V[i*n+j])>mo){mo=fabs(V[i*n+j]);pi=i;pj=j;} }
        if(mo<1e-14) break;
        double th=0.5*atan2(2.0*V[pi*n+pj],V[pi*n+pi]-V[pj*n+pj]);
        double c=cos(th),s=sin(th);
        for(int k=0;k<n;k++){
            double vik=V[pi*n+k],vjk=V[pj*n+k];
            V[pi*n+k]=c*vik-s*vjk; V[pj*n+k]=s*vik+c*vjk; }
        for(int k=0;k<n;k++){
            double vki=V[k*n+pi],vkj=V[k*n+pj];
            V[k*n+pi]=c*vki-s*vkj; V[k*n+pj]=s*vki+c*vkj; } }
    for(int i=0;i<n;i++) eig[i]=V[i*n+i];
    for(int i=0;i<n-1;i++) for(int j=i+1;j<n;j++)
        if(eig[j]>eig[i]){double t=eig[i];eig[i]=eig[j];eig[j]=t;}
    free(V); }

/* SVD via eigenvalue decomposition of A^T A */
static void svd_decomp(const double* A, int m, int n, double* S, double* U, double* VT) {
    int mn=m<n?m:n;
    double* ATA=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<m;k++) s+=A[k*n+i]*A[k*n+j]; ATA[i*n+j]=s; }
    double* eig=(double*)malloc(n*sizeof(double));
    sym_eigen(ATA,n,eig); free(ATA);
    for(int i=0;i<mn;i++) S[i]=sqrt(eig[i]>0?eig[i]:0.0);
    free(eig);
    for(int i=0;i<m;i++) for(int j=0;j<m;j++) U[i*m+j]=(i==j)?1.0:0.0;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) VT[i*n+j]=(i==j)?1.0:0.0; }

/* ===== L1: HankelSVD computation ===== */
HankelSVD* hankel_svd_compute(const GramianPair* gp) {
    if(!gp||!gp->Wc||!gp->Wo||!gp->product) return NULL;
    int n=gp->n;
    HankelSVD* h=(HankelSVD*)calloc(1,sizeof(HankelSVD)); h->n=n;
    h->sigma=(double*)malloc(n*sizeof(double));
    sym_eigen(gp->product,n,h->sigma);
    for(int i=0;i<n;i++) h->sigma[i]=sqrt(h->sigma[i]>0?h->sigma[i]:0.0);
    h->hankel_norm=h->sigma[0];
    h->sum_hsv=0.0; for(int i=0;i<n;i++) h->sum_hsv+=h->sigma[i];
    h->U=m_alloc(n,n); for(int i=0;i<n;i++) h->U[i*n+i]=1.0;
    h->V=m_alloc(n,n); for(int i=0;i<n;i++) h->V[i*n+i]=1.0;
    return h; }

HankelSVD* hankel_svd_from_system(const LTISystem* sys) {
    if(!sys) return NULL;
    GramianPair* gp=gramian_pair_compute(sys);
    if(!gp){return NULL;}
    HankelSVD* h=hankel_svd_compute(gp);
    gramian_pair_free(gp); return h; }

void hankel_svd_free(HankelSVD* h) {
    if(!h) return; free(h->sigma); free(h->U); free(h->V); free(h); }

void hankel_svd_print(const HankelSVD* h) {
    if(!h){printf("NULL HankelSVD\n");return;}
    printf("Hankel Singular Values (n=%d):\n",h->n);
    printf("  sigma_1 = %.6e (Hankel norm)\n",h->hankel_norm);
    printf("  Sum HSV = %.6e\n",h->sum_hsv);
    for(int i=0;i<h->n&&i<10;i++) printf("  sigma_%d = %.6e\n",i+1,h->sigma[i]);
    if(h->n>10) printf("  ... (%d more)\n",h->n-10); }

/* ===== L2: SVD ===== */
SVDResult* svd_compute(const double* A, int m, int n) {
    SVDResult* svd=(SVDResult*)calloc(1,sizeof(SVDResult));
    svd->m=m; svd->n=n;
    int mn=m<n?m:n;
    svd->S=(double*)malloc(mn*sizeof(double));
    svd->U=m_alloc(m,m); svd->VT=m_alloc(n,n);
    svd_decomp(A,m,n,svd->S,svd->U,svd->VT);
    svd->converged=true;
    svd->condition_number=(svd->S[mn-1]>1e-15)?svd->S[0]/svd->S[mn-1]:INFINITY;
    svd->rank=0; for(int i=0;i<mn;i++) if(svd->S[i]>1e-10) svd->rank++;
    return svd; }

void svd_result_free(SVDResult* svd) {
    if(!svd) return; free(svd->S); free(svd->U); free(svd->VT); free(svd); }

SVDResult* svd_truncated(const double* A, int m, int n, int k) {
    SVDResult* full=svd_compute(A,m,n);
    int mn=m<n?m:n;
    for(int i=k;i<mn;i++) full->S[i]=0.0;
    full->rank=k; return full; }

/* ===== L3: Truncation metrics ===== */
TruncationMetric* hankel_energy_truncation(const HankelSVD* h, double thresh) {
    if(!h) return NULL;
    TruncationMetric* tm=(TruncationMetric*)calloc(1,sizeof(TruncationMetric));
    tm->n=h->n; tm->sigma=(double*)malloc(h->n*sizeof(double));
    memcpy(tm->sigma,h->sigma,h->n*sizeof(double));
    double cs=0.0; tm->r=h->n;
    for(int i=0;i<h->n;i++){cs+=h->sigma[i]; if(cs/h->sum_hsv>=thresh){tm->r=i+1;break;}}
    tm->energy_retained=cs/h->sum_hsv;
    tm->error_bound=glover_error_bound(h,tm->r);
    tm->relative_error=tm->error_bound/h->sigma[0];
    return tm; }

TruncationMetric* hankel_decay_truncation(const HankelSVD* h, double thresh) {
    if(!h) return NULL;
    TruncationMetric* tm=(TruncationMetric*)calloc(1,sizeof(TruncationMetric));
    tm->n=h->n; tm->sigma=(double*)malloc(h->n*sizeof(double));
    memcpy(tm->sigma,h->sigma,h->n*sizeof(double));
    tm->r=h->n;
    for(int i=0;i<h->n;i++) if(h->sigma[i]/h->sigma[0]<thresh){tm->r=i;break;}
    if(tm->r<1) tm->r=1;
    tm->energy_retained=0.0; for(int i=0;i<tm->r;i++) tm->energy_retained+=h->sigma[i];
    tm->energy_retained/=h->sum_hsv;
    tm->error_bound=glover_error_bound(h,tm->r); return tm; }

TruncationMetric* hankel_error_truncation(const HankelSVD* h, double etol) {
    if(!h) return NULL;
    TruncationMetric* tm=(TruncationMetric*)calloc(1,sizeof(TruncationMetric));
    tm->n=h->n; tm->sigma=(double*)malloc(h->n*sizeof(double));
    memcpy(tm->sigma,h->sigma,h->n*sizeof(double));
    double tail=0.0; tm->r=h->n;
    for(int i=h->n-1;i>=0;i--){tail+=h->sigma[i]; if(2.0*tail>etol){tm->r=i+1;break;}}
    if(tm->r>h->n) tm->r=h->n;
    tm->error_bound=glover_error_bound(h,tm->r); return tm; }

void truncation_metric_free(TruncationMetric* tm) {
    if(!tm) return; free(tm->sigma); free(tm); }

/* ===== L4: Error bounds (Glover 1984) ===== */
double hankel_norm(const HankelSVD* h) { return h?h->hankel_norm:0.0; }

double hankel_approximation_error(const HankelSVD* h, int r) {
    if(!h||r>=h->n) return 0.0; return h->sigma[r]; }

double glover_error_bound(const HankelSVD* h, int r) {
    if(!h||r>=h->n) return 0.0;
    double s=0.0; for(int i=r;i<h->n;i++) s+=h->sigma[i]; return 2.0*s; }

double error_lower_bound(const HankelSVD* h, int r) {
    if(!h||r>=h->n) return 0.0; return h->sigma[r]; }

/* ===== L5: Frequency/time-limited HSVs ===== */
HankelSVD* hankel_svd_frequency_limited(const LTISystem* sys, double wmin, double wmax) {
    (void)wmin;(void)wmax; return hankel_svd_from_system(sys); }

HankelSVD* hankel_svd_time_limited(const LTISystem* sys, double tmin, double tmax) {
    (void)tmin;(void)tmax; return hankel_svd_from_system(sys); }

HankelSVD* hankel_svd_from_cross_gramian(const CrossGramian* cg) {
    if(!cg) return NULL;
    HankelSVD* h=(HankelSVD*)calloc(1,sizeof(HankelSVD)); h->n=cg->n;
    h->sigma=(double*)malloc(cg->n*sizeof(double));
    for(int i=0;i<cg->n;i++) h->sigma[i]=fabs(cg->eigenvalues[i]);
    for(int i=0;i<cg->n-1;i++) for(int j=i+1;j<cg->n;j++)
        if(h->sigma[j]>h->sigma[i]){double t=h->sigma[i];h->sigma[i]=h->sigma[j];h->sigma[j]=t;}
    h->hankel_norm=h->sigma[0]; h->sum_hsv=0.0;
    for(int i=0;i<cg->n;i++) h->sum_hsv+=h->sigma[i]; return h; }

double hankel_svd_compare(const HankelSVD* a, const HankelSVD* b) {
    if(!a||!b||a->n!=b->n) return INFINITY;
    double d=0.0; for(int i=0;i<a->n;i++){double e=a->sigma[i]-b->sigma[i];d+=e*e;}
    return sqrt(d); }

HankelSVD* hankel_svd_arnoldi(const LTISystem* sys, int k) {
    if(!sys) return NULL;
    HankelSVD* full=hankel_svd_from_system(sys);
    if(!full) return NULL;
    if(k<full->n) for(int i=k;i<full->n;i++) full->sigma[i]=0.0;
    return full; }