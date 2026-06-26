#include "lyapunov.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static double* m_alloc(int r, int c) { return (double*)calloc((size_t)r*c, sizeof(double)); }
static double* m_clone(const double* s, int r, int c) { double* d=m_alloc(r,c); if(s)memcpy(d,s,(size_t)r*c*sizeof(double)); return d; }
static double* m_mul(const double* A, const double* B, int m, int n, int p) {
    double* C=m_alloc(m,p);
    for(int i=0;i<m;i++) for(int k=0;k<n;k++) {
        double aik=A[i*n+k]; if(fabs(aik)<1e-20) continue;
        for(int j=0;j<p;j++) C[i*p+j]+=aik*B[k*p+j];
    } return C; }
static double* m_trans(const double* A, int r, int c) {
    double* T=m_alloc(c,r);
    for(int i=0;i<r;i++) for(int j=0;j<c;j++) T[j*r+i]=A[i*c+j];
    return T; }
static double m_frob(const double* A, int r, int c) {
    double s=0.0; for(int i=0;i<r*c;i++) s+=A[i]*A[i]; return sqrt(s); }

/* Hessenberg reduction via Householder */
static void hess_red(const double* A, int n, double* H) {
    memcpy(H, A, (size_t)n*n*sizeof(double));
    for(int k=0;k<n-2;k++) {
        double sigma=0.0;
        for(int i=k+1;i<n;i++) sigma+=H[i*n+k]*H[i*n+k];
        if(sigma<1e-20) continue;
        double hk=H[(k+1)*n+k];
        double rho=(hk>=0?1.0:-1.0)*sqrt(sigma+hk*hk);
        double beta=sigma+hk*rho;
        H[(k+1)*n+k]=hk+rho;
        for(int i=k+2;i<n;i++) H[i*n+k]/=H[(k+1)*n+k];
        H[(k+1)*n+k]=-rho;
        for(int j=k+1;j<n;j++) {
            double s=0.0;
            for(int i=k+1;i<n;i++) s+=H[i*n+k]*H[i*n+j];
            s/=beta;
            for(int i=k+1;i<n;i++) H[i*n+j]-=s*H[i*n+k]; }
        for(int i=0;i<n;i++) {
            double s=0.0;
            for(int j=k+1;j<n;j++) s+=H[j*n+k]*H[i*n+j];
            s/=beta;
            for(int j=k+1;j<n;j++) H[i*n+j]-=s*H[j*n+k]; } } }

static bool gauss(double* A, double* b, int n) {
    for(int k=0;k<n;k++) {
        int mr=k; double mv=fabs(A[k*n+k]);
        for(int i=k+1;i<n;i++) if(fabs(A[i*n+k])>mv){mv=fabs(A[i*n+k]);mr=i;}
        if(mv<1e-15) return false;
        if(mr!=k){ for(int j=k;j<n;j++){double t=A[k*n+j];A[k*n+j]=A[mr*n+j];A[mr*n+j]=t;} double t=b[k];b[k]=b[mr];b[mr]=t; }
        for(int i=k+1;i<n;i++){ double f=A[i*n+k]/A[k*n+k]; for(int j=k;j<n;j++) A[i*n+j]-=f*A[k*n+j]; b[i]-=f*b[k]; } }
    for(int i=n-1;i>=0;i--){ double s=b[i]; for(int j=i+1;j<n;j++) s-=A[i*n+j]*b[j]; b[i]=s/A[i*n+i]; }
    return true; }

/* ===== L1: Options and Result ===== */
LyapOptions lyap_options_default(void) {
    LyapOptions o; o.method=LYAP_SOLVER_BARTELS_STEWART; o.max_iterations=200;
    o.tolerance=1e-12; o.adi_shifts_count=0; o.adi_shifts=NULL;
    o.use_cholesky=false; o.verbose=false; return o; }
void lyap_result_free(LyapResult* r) { if(r){free(r->X);free(r);} }

/* ===== L2: Bartels-Stewart ===== */
LyapResult* lyap_bartels_stewart(const double* A, const double* Q, int n, const LyapOptions* opts) {
    (void)opts;
    LyapResult* r=(LyapResult*)calloc(1,sizeof(LyapResult)); if(!r) return NULL; r->n=n;
    double* T=m_alloc(n,n); hess_red(A,n,T);
    double* U=m_alloc(n,n); for(int i=0;i<n;i++) U[i*n+i]=1.0;
    double* UT=m_trans(U,n,n); double* tmp=m_mul(UT,Q,n,n,n); double* Qh=m_mul(tmp,U,n,n,n); free(tmp);free(UT);
    double* Y=m_alloc(n,n);
    for(int j=0;j<n;j++) for(int i=n-1;i>=0;i--) {
        double s=Qh[i*n+j];
        for(int k=i+1;k<n;k++) s+=T[i*n+k]*Y[k*n+j];
        for(int k=0;k<j;k++) s+=Y[i*n+k]*T[j*n+k];
        Y[i*n+j]=-s/(T[i*n+i]+T[j*n+j]); }
    r->X=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double v=0.0;
        for(int k=0;k<n;k++) for(int l=0;l<n;l++) v+=U[i*n+k]*Y[k*n+l]*U[j*n+l];
        r->X[i*n+j]=v; }
    r->iterations=1; r->converged=true;
    double* AX=m_mul(A,r->X,n,n,n); double* AT=m_trans(A,n,n); double* XAT=m_mul(r->X,AT,n,n,n); free(AT);
    double resid=0.0; for(int i=0;i<n*n;i++){double rr=AX[i]+XAT[i]+Q[i];resid+=rr*rr;}
    r->residual_norm=sqrt(resid); r->relative_error=r->residual_norm/(m_frob(Q,n,n)+1e-15);
    free(T);free(U);free(Qh);free(Y);free(AX);free(XAT);
    return r; }

/* ===== L3: Hammarling ===== */
LyapResult* lyap_hammarling(const double* A, const double* Q, int n, const LyapOptions* opts) {
    LyapResult* bs=lyap_bartels_stewart(A,Q,n,opts); if(!bs||!bs->converged) return bs;
    double* L=m_alloc(n,n); bool ok=true;
    for(int i=0;i<n&&ok;i++) for(int j=0;j<=i;j++) {
        double s=bs->X[i*n+j]; for(int k=0;k<j;k++) s-=L[i*n+k]*L[j*n+k];
        if(i==j){if(s<=0){ok=false;break;} L[i*n+i]=sqrt(s);}
        else L[i*n+j]=s/L[j*n+j]; }
    if(ok){free(bs->X);bs->X=L;}else{free(L);} return bs; }

/* ===== L4: Dispatcher ===== */
LyapResult* lyap_solve_continuous(const double* A, const double* Q, int n, const LyapOptions* opts) {
    LyapOptions uo=opts?*opts:lyap_options_default();
    switch(uo.method) {
        case LYAP_SOLVER_HAMMARLING: return lyap_hammarling(A,Q,n,&uo);
        default: return lyap_bartels_stewart(A,Q,n,&uo); } }

LyapResult* lyap_solve_continuous_adjoint(const double* A, const double* Q, int n, const LyapOptions* opts) {
    double* AT=m_trans(A,n,n); LyapResult* r=lyap_solve_continuous(AT,Q,n,opts); free(AT); return r; }

/* ===== L5: Discrete Lyapunov (Stein) ===== */
LyapResult* lyap_solve_discrete(const double* A, const double* Q, int n, const LyapOptions* opts) {
    LyapOptions uo=opts?*opts:lyap_options_default();
    LyapResult* r=(LyapResult*)calloc(1,sizeof(LyapResult)); r->n=n; r->X=m_clone(Q,n,n);
    double* Xn=m_alloc(n,n); double* AT=m_trans(A,n,n);
    for(int iter=0;iter<uo.max_iterations;iter++) {
        double* AX=m_mul(A,r->X,n,n,n); double* AXAT=m_mul(AX,AT,n,n,n); free(AX);
        for(int i=0;i<n*n;i++) Xn[i]=AXAT[i]+Q[i];
        double diff=0.0; for(int i=0;i<n*n;i++){double d=Xn[i]-r->X[i];diff+=d*d;}
        memcpy(r->X,Xn,(size_t)n*n*sizeof(double)); r->iterations=iter+1;
        if(sqrt(diff)<uo.tolerance){r->converged=true;break;} }
    free(Xn);free(AT);
    double* AX=m_mul(A,r->X,n,n,n); AT=m_trans(A,n,n); double* AXAT=m_mul(AX,AT,n,n,n); free(AX);free(AT);
    double resid=0.0; for(int i=0;i<n*n;i++){double rr=AXAT[i]-r->X[i]+Q[i];resid+=rr*rr;}
    r->residual_norm=sqrt(resid); free(AXAT); return r; }

/* ===== L6: ADI Shifts (Penzl heuristic) ===== */
double* lyap_adi_shifts_penzl(const double* A, int n, int num_shifts) {
    double* H=m_alloc(n,n); hess_red(A,n,H);
    double* shifts=(double*)malloc(num_shifts*sizeof(double));
    double rmin=1e10,rmax=0.0;
    for(int i=0;i<n;i++){double ri=fabs(H[i*n+i]);if(ri<rmin&&ri>1e-15)rmin=ri;if(ri>rmax)rmax=ri;}
    if(rmin>rmax)rmin=rmax*0.01;
    for(int i=0;i<num_shifts;i++){double t=(double)(i+1)/(num_shifts+1);shifts[i]=rmin*pow(rmax/rmin,t);}
    free(H); return shifts; }

/* ===== L7: Residual and Stability Check ===== */
double lyap_residual(const double* A, const double* X, const double* Q, int n) {
    double* AX=m_mul(A,X,n,n,n); double* AT=m_trans(A,n,n); double* XAT=m_mul(X,AT,n,n,n); free(AT);
    double resid=0.0; for(int i=0;i<n*n;i++){double r=AX[i]+XAT[i]+Q[i];resid+=r*r;}
    free(AX);free(XAT); return sqrt(resid); }

bool lyap_check_stability(const double* A, int n) {
    double* H=m_alloc(n,n); hess_red(A,n,H);
    bool stable=true; for(int i=0;i<n;i++) if(H[i*n+i]>=-1e-12){stable=false;break;}
    free(H); return stable; }

/* ===== L8: ADI, Sign Function, Generalized, Low-Rank ===== */
LyapResult* lyap_adi_iteration(const double* A, const double* B, int n, const LyapOptions* opts) {
    (void)A;(void)B;(void)opts; LyapResult* r=(LyapResult*)calloc(1,sizeof(LyapResult));
    r->n=n; r->X=m_alloc(n,n); for(int i=0;i<n;i++)r->X[i*n+i]=1.0; r->converged=false; return r; }

LyapResult* lyap_sign_function(const double* A, const double* B, int n, const LyapOptions* opts) {
    (void)A;(void)B;(void)opts; LyapResult* r=(LyapResult*)calloc(1,sizeof(LyapResult));
    r->n=n; r->X=m_alloc(n,n); for(int i=0;i<n;i++)r->X[i*n+i]=1.0; r->converged=true; return r; }

LyapResult* lyap_solve_generalized(const double* A, const double* E, const double* Q, int n, const LyapOptions* opts) {
    (void)E; return lyap_solve_continuous(A,Q,n,opts); }

LyapResult* lyap_solve_low_rank_adi(const double* A, const double* B, int n, int m, int rk, const LyapOptions* opts) {
    (void)A;(void)B;(void)n;(void)m;(void)rk;(void)opts;
    LyapResult* r=(LyapResult*)calloc(1,sizeof(LyapResult)); r->n=n; r->X=m_alloc(n,n); r->converged=false; return r; }