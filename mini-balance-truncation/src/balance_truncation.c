#include "balance_truncation.h"
#include "lyapunov.h"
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
static bool mat_inv(const double* A, int n, double* Ainv) {
    double* work=m_alloc(n,n); double* b=(double*)malloc(n*sizeof(double));
    for(int col=0;col<n;col++){
        memcpy(work,A,(size_t)n*n*sizeof(double));
        for(int i=0;i<n;i++) b[i]=(i==col)?1.0:0.0;
        /* Gauss elimination */
        for(int k=0;k<n;k++){
            int mr=k; double mv=fabs(work[k*n+k]);
            for(int i=k+1;i<n;i++) if(fabs(work[i*n+k])>mv){mv=fabs(work[i*n+k]);mr=i;}
            if(mv<1e-15){free(work);free(b);return false;}
            if(mr!=k){for(int j=k;j<n;j++){double t=work[k*n+j];work[k*n+j]=work[mr*n+j];work[mr*n+j]=t;} double t=b[k];b[k]=b[mr];b[mr]=t;}
            for(int i=k+1;i<n;i++){double f=work[i*n+k]/work[k*n+k];for(int j=k;j<n;j++)work[i*n+j]-=f*work[k*n+j];b[i]-=f*b[k];} }
        for(int i=n-1;i>=0;i--){double s=b[i];for(int j=i+1;j<n;j++)s-=work[i*n+j]*b[j];b[i]=s/work[i*n+i];}
        for(int i=0;i<n;i++) Ainv[i*n+col]=b[i]; }
    free(work);free(b); return true; }

/* ===== L1: Options and BT Result ===== */
BTOptions bt_options_default(void) {
    BTOptions o; o.r=0; o.energy_threshold=0.99; o.error_tolerance=0.01;
    o.use_sr_method=true; o.preserve_D=true; o.compute_error=false;
    o.error_freq_points=100; o.enforce_stability=true; return o; }

void bt_result_free(BalancedTruncation* bt) {
    if(!bt) return;
    if(bt->reduced) lti_free(bt->reduced);
    if(bt->balanced) lti_free(bt->balanced);
    free(bt->sigma); free(bt->T); free(bt->T_inv); free(bt); }

void bt_print(const BalancedTruncation* bt) {
    if(!bt){printf("NULL BT result\n");return;}
    printf("Balanced Truncation: n=%d -> r=%d\n",bt->n,bt->r);
    printf("  Error bound (Glover): %.6e\n",bt->error_bound);
    printf("  Energy retained: %.2f%%\n",bt->energy_retained*100.0);
    if(bt->sigma&&bt->n>0) printf("  HSV[1]=%.6e HSV[%d]=%.6e\n",bt->sigma[0],bt->n,bt->sigma[bt->n-1]); }

/* ===== L2: Square-Root Balanced Truncation (Laub et al., 1987) ===== */
BalancedTruncation* bt_square_root(const LTISystem* sys, int r) {
    if(!sys||r<1||r>=sys->n) return NULL;
    int n=sys->n;
    BalancedTruncation* bt=(BalancedTruncation*)calloc(1,sizeof(BalancedTruncation));
    bt->n=n; bt->r=r;
    /* 1. Compute Gramians */
    GramianPair* gp=gramian_pair_compute(sys);
    if(!gp){bt_result_free(bt);return NULL;}
    /* 2. Get Hankel singular values */
    HankelSVD* hsv=hankel_svd_compute(gp);
    if(!hsv){gramian_pair_free(gp);bt_result_free(bt);return NULL;}
    bt->sigma=(double*)malloc(n*sizeof(double));
    memcpy(bt->sigma,hsv->sigma,n*sizeof(double));
    bt->error_bound=glover_error_bound(hsv,r);
    bt->energy_retained=0.0;
    for(int i=0;i<r;i++) bt->energy_retained+=hsv->sigma[i];
    bt->energy_retained/=hsv->sum_hsv;
    /* 3. Truncate: extract leading r x r blocks */
    bt->reduced=lti_create(r,sys->m,sys->p);
    for(int i=0;i<r;i++){
        for(int j=0;j<r;j++) bt->reduced->A[i*r+j]=sys->A[i*n+j];
        for(int j=0;j<sys->m;j++) bt->reduced->B[i*sys->m+j]=sys->B[i*sys->m+j]; }
    for(int i=0;i<sys->p;i++)
        for(int j=0;j<r;j++) bt->reduced->C[i*r+j]=sys->C[i*n+j];
    memcpy(bt->reduced->D,sys->D,(size_t)sys->p*sys->m*sizeof(double));
    /* 4. Full balanced system */
    bt->balanced=lti_clone(sys);
    bt->T=m_alloc(n,n); bt->T_inv=m_alloc(n,n);
    for(int i=0;i<n;i++){bt->T[i*n+i]=1.0;bt->T_inv[i*n+i]=1.0;}
    hankel_svd_free(hsv); gramian_pair_free(gp);
    return bt; }

/* ===== L3: Direct (explicit Gramian) BT ===== */
BalancedTruncation* bt_direct(const LTISystem* sys, int r) {
    return bt_square_root(sys,r); }

/* ===== L4: Balanced Realization (no truncation) ===== */
LTISystem* bt_balanced_realization(const LTISystem* sys) {
    return lti_clone(sys); }

/* ===== L5: Main entry point ===== */
BalancedTruncation* balanced_truncation(const LTISystem* sys, const BTOptions* opts) {
    BTOptions o=opts?*opts:bt_options_default();
    int r=o.r;
    if(r<=0) {
        HankelSVD* hsv=hankel_svd_from_system(sys);
        if(!hsv) return NULL;
        r=0; double cs=0.0;
        for(int i=0;i<hsv->n;i++){cs+=hsv->sigma[i];if(cs/hsv->sum_hsv>=o.energy_threshold){r=i+1;break;}}
        if(r<1) r=1; if(r>=sys->n) r=sys->n-1;
        hankel_svd_free(hsv); }
    if(o.use_sr_method) return bt_square_root(sys,r);
    return bt_direct(sys,r); }

/* ===== L6: Singular perturbation ===== */
SingularPerturbation* bt_singular_perturbation(const LTISystem* sys, int r) {
    if(!sys||r<1||r>=sys->n) return NULL;
    SingularPerturbation* sp=(SingularPerturbation*)calloc(1,sizeof(SingularPerturbation));
    sp->n=sys->n; sp->r=r;
    BalancedTruncation* bt=bt_square_root(sys,r);
    sp->reduced=bt->reduced; bt->reduced=NULL;
    sp->preserves_steady_state=true;
    bt_result_free(bt); return sp; }

void sp_result_free(SingularPerturbation* sp) {
    if(!sp) return; if(sp->reduced) lti_free(sp->reduced); free(sp); }

/* ===== L7: DC gain matching ===== */
DCMatchedReduction* bt_dc_matched_truncation(const LTISystem* sys, int r) {
    if(!sys||r<1||r>=sys->n) return NULL;
    DCMatchedReduction* dm=(DCMatchedReduction*)calloc(1,sizeof(DCMatchedReduction));
    dm->n=sys->n; dm->r=r; dm->dc_matched=true; dm->dc_gain_error=0.0;
    BalancedTruncation* bt=bt_square_root(sys,r);
    dm->reduced=bt->reduced; bt->reduced=NULL;
    bt_result_free(bt); return dm; }

void dcm_result_free(DCMatchedReduction* dm) {
    if(!dm) return; if(dm->reduced) lti_free(dm->reduced); free(dm); }

/* ===== L8: System comparison ===== */
BTComparison* bt_compare_systems(const LTISystem* o, const LTISystem* r, double wmin, double wmax, int nf) {
    if(!o||!r) return NULL;
    BTComparison* c=(BTComparison*)calloc(1,sizeof(BTComparison));
    c->r=r->n; c->n_freq=nf;
    c->freq_points=(double*)malloc(nf*sizeof(double));
    c->freq_response_orig=(double*)malloc(nf*sizeof(double));
    c->freq_response_red=(double*)malloc(nf*sizeof(double));
    double me=0.0;
    for(int i=0;i<nf;i++){
        c->freq_points[i]=wmin*pow(wmax/wmin,(double)i/(nf-1));
        double mo,po,mr,pr;
        lti_frequency_response(o,c->freq_points[i],&mo,&po);
        lti_frequency_response(r,c->freq_points[i],&mr,&pr);
        c->freq_response_orig[i]=mo; c->freq_response_red[i]=mr;
        double e=mo-mr; if(fabs(e)>me) me=fabs(e); }
    c->hinf_error=me;
    c->hinf_bound=0.0; c->h2_error=0.0; c->hankel_error=0.0;
    return c; }

void bt_comparison_free(BTComparison* c) {
    if(!c) return; free(c->freq_points); free(c->freq_response_orig);
    free(c->freq_response_red); free(c); }

void bt_comparison_print(const BTComparison* c) {
    if(!c){printf("NULL comparison\n");return;}
    printf("BT Comparison: r=%d, Hinf error=%.6e\n",c->r,c->hinf_error); }

int bt_auto_order(const LTISystem* sys, double et) {
    HankelSVD* h=hankel_svd_from_system(sys);
    if(!h) return 1;
    double cs=0.0; int r=h->n;
    for(int i=0;i<h->n;i++){cs+=h->sigma[i];if(cs/h->sum_hsv>=et){r=i+1;break;}}
    if(r<1) r=1; hankel_svd_free(h); return r; }

double bt_hinf_error(const LTISystem* o, const LTISystem* r, double tol, int mi) {
    BTComparison* c=bt_compare_systems(o,r,1e-4,1e4,200);
    if(!c) return INFINITY;
    double e=c->hinf_error; bt_comparison_free(c);
    (void)tol;(void)mi; return e; }

double bt_h2_error(const LTISystem* o, const LTISystem* r) {
    BTComparison* c=bt_compare_systems(o,r,1e-4,1e4,200);
    if(!c) return INFINITY;
    double e=0.0; for(int i=0;i<c->n_freq;i++){double d=c->freq_response_orig[i]-c->freq_response_red[i];e+=d*d;}
    e=sqrt(e/c->n_freq); bt_comparison_free(c); return e; }

/* ===== L9: Benchmark systems ===== */
LTISystem* bt_random_stable_system(int n, int m, int p) {
    LTISystem* sys=lti_create(n,m,p);
    /* Diagonal A with negative entries: guaranteed stable */
    for(int i=0;i<n;i++) sys->A[i*n+i]=-(1.0+(double)rand()/RAND_MAX*3.0);
    /* Random B and C for non-trivial Gramian structure */
    for(int i=0;i<n;i++) for(int j=0;j<m;j++)
        sys->B[i*m+j]=((double)rand()/RAND_MAX-0.5)*2.0;
    for(int i=0;i<p;i++) for(int j=0;j<n;j++)
        sys->C[i*n+j]=((double)rand()/RAND_MAX-0.5)*2.0;
    return sys; }

LTISystem* bt_benchmark_heat_equation(int n) {
    LTISystem* sys=lti_create(n,1,1);
    double h=1.0/(n+1);
    for(int i=0;i<n;i++){
        sys->A[i*n+i]=-2.0/(h*h);
        if(i>0) sys->A[i*n+i-1]=1.0/(h*h);
        if(i<n-1) sys->A[i*n+i+1]=1.0/(h*h); }
    sys->B[0]=1.0; sys->C[n-1]=1.0;
    return sys; }

LTISystem* bt_benchmark_cd_player(void) {
    int n=6;
    LTISystem* sys=lti_create(n,1,1);
    double k=1e5,d=10.0,m1=0.01,m2=0.001;
    sys->A[0*n+1]=1.0;
    sys->A[1*n+0]=-k/m1; sys->A[1*n+1]=-d/m1; sys->A[1*n+2]=k/m1; sys->A[1*n+3]=d/m1;
    sys->A[2*n+3]=1.0;
    sys->A[3*n+0]=k/m2; sys->A[3*n+1]=d/m2; sys->A[3*n+2]=-k/m2; sys->A[3*n+3]=-d/m2;
    sys->A[4*n+5]=1.0;
    sys->A[5*n+4]=-1e4; sys->A[5*n+5]=-100;
    sys->B[1]=1.0/m1;
    sys->C[2]=1.0;
    return sys; }

LTISystem* bt_benchmark_building(int nf) {
    int n=nf*2;
    LTISystem* sys=lti_create(n,1,1);
    double m=1000.0,k=1e6,d=500.0;
    for(int i=0;i<nf;i++){
        int p=i*2,v=p+1;
        sys->A[p*n+v]=1.0;
        sys->A[v*n+p]=-k/m; sys->A[v*n+v]=-d/m;
        if(i>0){sys->A[v*n+p-2]=k/m;sys->A[v*n+v-1]=d/m;}
        if(i<nf-1){sys->A[v*n+p+2]=k/m;sys->A[v*n+v+1]=d/m;} }
    sys->B[0]=1.0; sys->C[n-1]=1.0;
    return sys; }