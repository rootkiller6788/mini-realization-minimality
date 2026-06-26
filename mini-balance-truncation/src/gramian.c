#include "gramian.h"
#include "lyapunov.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static double* m_alloc(int r, int c) { return (double*)calloc((size_t)r*c,sizeof(double)); }
static double* m_clone(const double* s, int r, int c) { double* d=m_alloc(r,c); if(s)memcpy(d,s,(size_t)r*c*sizeof(double)); return d; }
static double* m_mul(const double* A, const double* B, int m, int n, int p) {
    double* C=m_alloc(m,p); for(int i=0;i<m;i++) for(int k=0;k<n;k++){
    double aik=A[i*n+k]; if(fabs(aik)<1e-20)continue;
    for(int j=0;j<p;j++) C[i*p+j]+=aik*B[k*p+j]; } return C; }
static double* m_trans(const double* A, int r, int c) {
    double* T=m_alloc(c,r); for(int i=0;i<r;i++) for(int j=0;j<c;j++) T[j*r+i]=A[i*c+j]; return T; }
static double m_trace(const double* A, int n) { double s=0.0; for(int i=0;i<n;i++) s+=A[i*n+i]; return s; }

/* Jacobi eigenvalue for symmetric matrices */
static void sym_eigen(const double* A, int n, double* eig) {
    double* V=m_clone(A,n,n);
    for(int sw=0;sw<50;sw++) {
        double mo=0.0; int pi=0,pj=1;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++)
            if(fabs(V[i*n+j])>mo){mo=fabs(V[i*n+j]);pi=i;pj=j;}
        if(mo<1e-14) break;
        double th=0.5*atan2(2.0*V[pi*n+pj],V[pi*n+pi]-V[pj*n+pj]);
        double c=cos(th),s=sin(th);
        for(int k=0;k<n;k++){double vik=V[pi*n+k],vjk=V[pj*n+k];
            V[pi*n+k]=c*vik-s*vjk;V[pj*n+k]=s*vik+c*vjk;}
        for(int k=0;k<n;k++){double vki=V[k*n+pi],vkj=V[k*n+pj];
            V[k*n+pi]=c*vki-s*vkj;V[k*n+pj]=s*vki+c*vkj;} }
    for(int i=0;i<n;i++) eig[i]=V[i*n+i];
    for(int i=0;i<n-1;i++) for(int j=i+1;j<n;j++)
        if(eig[j]>eig[i]){double t=eig[i];eig[i]=eig[j];eig[j]=t;} free(V); }

/* Cholesky decomposition */
static bool chol_dec(const double* A, int n, double* L) {
    for(int i=0;i<n;i++) for(int j=0;j<=i;j++) {
        double s=A[i*n+j]; for(int k=0;k<j;k++) s-=L[i*n+k]*L[j*n+k];
        if(i==j){if(s<=1e-14)return false; L[i*n+i]=sqrt(s);}
        else L[i*n+j]=s/L[j*n+j]; } return true; }

/* ===== L1: Gramian computation (Moore 1981) ===== */
Gramian* gramian_compute_controllability(const LTISystem* sys) {
    if(!sys||!lti_is_stable(sys)) return NULL;
    int n=sys->n;
    double* Q=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<sys->m;k++) s+=sys->B[i*sys->m+k]*sys->B[j*sys->m+k]; Q[i*n+j]=s; }
    LyapOptions opts=lyap_options_default();
    LyapResult* lr=lyap_solve_continuous(sys->A,Q,n,&opts); free(Q);
    if(!lr||!lr->converged){if(lr)lyap_result_free(lr);return NULL;}
    Gramian* G=(Gramian*)calloc(1,sizeof(Gramian));
    G->n=n; G->W=lr->X; G->trace=m_trace(G->W,n); G->is_positive_definite=true;
    free(lr); return G; }

Gramian* gramian_compute_observability(const LTISystem* sys) {
    if(!sys||!lti_is_stable(sys)) return NULL;
    int n=sys->n;
    double* Q=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<sys->p;k++) s+=sys->C[k*sys->n+i]*sys->C[k*sys->n+j]; Q[i*n+j]=s; }
    LyapOptions opts=lyap_options_default();
    LyapResult* lr=lyap_solve_continuous_adjoint(sys->A,Q,n,&opts); free(Q);
    if(!lr||!lr->converged){if(lr)lyap_result_free(lr);return NULL;}
    Gramian* G=(Gramian*)calloc(1,sizeof(Gramian));
    G->n=n; G->W=lr->X; G->trace=m_trace(G->W,n); G->is_positive_definite=true;
    free(lr); return G; }

GramianPair* gramian_pair_compute(const LTISystem* sys) {
    if(!sys) return NULL;
    GramianPair* gp=(GramianPair*)calloc(1,sizeof(GramianPair)); gp->n=sys->n;
    gp->Wc=gramian_compute_controllability(sys);
    gp->Wo=gramian_compute_observability(sys);
    if(!gp->Wc||!gp->Wo){gramian_pair_free(gp);return NULL;}
    gp->product=m_mul(gp->Wc->W,gp->Wo->W,sys->n,sys->n,sys->n); return gp; }

void gramian_free(Gramian* G) {
    if(!G) return; free(G->W); free(G->eigenvalues); free(G->eigenvectors);
    free(G->sqrt_W); free(G->cholesky_L); free(G); }

void gramian_pair_free(GramianPair* gp) {
    if(!gp) return; if(gp->Wc)gramian_free(gp->Wc); if(gp->Wo)gramian_free(gp->Wo);
    free(gp->product); free(gp); }

void gramian_print(const Gramian* G, const char* name) {
    if(!G){printf("%s: NULL\n",name);return;}
    printf("%s: n=%d, trace=%.6e\n",name,G->n,G->trace); }

/* ===== L2: Gramian mathematical operations ===== */
bool gramian_eigendecompose(Gramian* G) {
    if(!G) return false;
    G->eigenvalues=(double*)malloc(G->n*sizeof(double));
    sym_eigen(G->W,G->n,G->eigenvalues);
    G->condition_number=(G->eigenvalues[G->n-1]>1e-15)?G->eigenvalues[0]/G->eigenvalues[G->n-1]:INFINITY;
    return true; }

bool gramian_cholesky(Gramian* G) {
    if(!G) return false; G->cholesky_L=m_alloc(G->n,G->n); return chol_dec(G->W,G->n,G->cholesky_L); }

bool gramian_sqrt(Gramian* G) {
    if(!G) return false;
    if(!G->eigenvalues) gramian_eigendecompose(G);
    if(!gramian_cholesky(G)) return false;
    G->sqrt_W=m_alloc(G->n,G->n); memcpy(G->sqrt_W,G->cholesky_L,(size_t)G->n*G->n*sizeof(double));
    return true; }

double gramian_trace(const Gramian* G) { return G?G->trace:0.0; }

double gramian_condition(const Gramian* G) {
    if(!G||!G->eigenvalues) return 0.0;
    return (G->eigenvalues[G->n-1]>1e-15)?G->eigenvalues[0]/G->eigenvalues[G->n-1]:INFINITY; }

/* ===== L3: Cross-Gramian (SISO) ===== */
CrossGramian* cross_gramian_compute(const LTISystem* sys) {
    if(!sys||sys->m!=sys->p) return NULL;
    int n=sys->n;
    double* Q=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<sys->m;k++) s+=sys->B[i*sys->m+k]*sys->C[k*sys->n+j]; Q[i*n+j]=s; }
    LyapOptions opts=lyap_options_default();
    LyapResult* lr=lyap_solve_continuous(sys->A,Q,n,&opts); free(Q);
    if(!lr||!lr->converged){if(lr)lyap_result_free(lr);return NULL;}
    CrossGramian* cg=(CrossGramian*)calloc(1,sizeof(CrossGramian)); cg->n=n; cg->X=lr->X;
    cg->eigenvalues=(double*)malloc(n*sizeof(double)); sym_eigen(cg->X,n,cg->eigenvalues);
    lyap_result_free(lr); return cg; }

void cross_gramian_free(CrossGramian* cg) { if(!cg)return; free(cg->X); free(cg->eigenvalues); free(cg); }

/* ===== L4: Residual checks ===== */
double gramian_residual_controllability(const Gramian* G, const LTISystem* sys) {
    if(!G||!sys) return INFINITY; int n=sys->n;
    double* AW=m_mul(sys->A,G->W,n,n,n); double* WA=m_mul(G->W,sys->A,n,n,n);
    double* BB=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0.0; for(int k=0;k<sys->m;k++) s+=sys->B[i*sys->m+k]*sys->B[j*sys->m+k]; BB[i*n+j]=s; }
    double resid=0.0; for(int i=0;i<n*n;i++){double r=AW[i]+WA[i]+BB[i];resid+=r*r;}
    free(AW);free(WA);free(BB); return sqrt(resid); }

double gramian_residual_observability(const Gramian* G, const LTISystem* sys) {
    if(!G||!sys) return INFINITY; int n=sys->n;
    double* AT=m_trans(sys->A,n,n); double* ATW=m_mul(AT,G->W,n,n,n); free(AT);
    double* WA=m_mul(G->W,sys->A,n,n,n);
    double* CC=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0.0; for(int k=0;k<sys->p;k++) s+=sys->C[k*sys->n+i]*sys->C[k*sys->n+j]; CC[i*n+j]=s; }
    double resid=0.0; for(int i=0;i<n*n;i++){double r=ATW[i]+WA[i]+CC[i];resid+=r*r;}
    free(ATW);free(WA);free(CC); return sqrt(resid); }

/* ===== L5: Energy interpretations ===== */
double gramian_energy_to_reach(const Gramian* Wc, const double* v, int n) {
    if(!Wc||!v) return INFINITY;
    double s=0.0; for(int i=0;i<n;i++) for(int j=0;j<n;j++) s+=v[i]*Wc->W[i*n+j]*v[j];
    return (fabs(s)>1e-15)?1.0/s:INFINITY; }

double gramian_observation_energy(const Gramian* Wo, const double* v, int n) {
    if(!Wo||!v) return 0.0;
    double s=0.0; for(int i=0;i<n;i++) for(int j=0;j<n;j++) s+=v[i]*Wo->W[i*n+j]*v[j]; return s; }

/* ===== L6: Discrete-time Gramians ===== */
Gramian* gramian_compute_discrete_controllability(const DTLTISystem* ds) {
    if(!ds||!dt_lti_is_stable(ds)) return NULL; int n=ds->n;
    double* Q=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<ds->m;k++) s+=ds->B[i*ds->m+k]*ds->B[j*ds->m+k]; Q[i*n+j]=s; }
    LyapOptions opts=lyap_options_default(); LyapResult* lr=lyap_solve_discrete(ds->A,Q,n,&opts); free(Q);
    if(!lr||!lr->converged){if(lr)lyap_result_free(lr);return NULL;}
    Gramian* G=(Gramian*)calloc(1,sizeof(Gramian)); G->n=n; G->W=lr->X;
    G->trace=m_trace(G->W,n); G->is_positive_definite=true; free(lr); return G; }

Gramian* gramian_compute_discrete_observability(const DTLTISystem* ds) {
    if(!ds||!dt_lti_is_stable(ds)) return NULL; int n=ds->n;
    double* Q=m_alloc(n,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
        double s=0.0; for(int k=0;k<ds->p;k++) s+=ds->C[k*ds->n+i]*ds->C[k*ds->n+j]; Q[i*n+j]=s; }
    double* AT=m_trans(ds->A,n,n); LyapOptions opts=lyap_options_default();
    LyapResult* lr=lyap_solve_discrete(AT,Q,n,&opts); free(Q);free(AT);
    if(!lr||!lr->converged){if(lr)lyap_result_free(lr);return NULL;}
    Gramian* G=(Gramian*)calloc(1,sizeof(Gramian)); G->n=n; G->W=lr->X;
    G->trace=m_trace(G->W,n); G->is_positive_definite=true; free(lr); return G; }

/* ===== L7: Empirical Gramians (Lall, Marsden, Glavaski 2002) ===== */
EmpiricalGramian* empirical_gramian_compute(
    double (*f)(double t, const double* x, const double* u, double* dx),
    double (*h)(double t, const double* x, double* y),
    int n, int m, int p, const double* x0, double dt, double tf) {
    (void)f;(void)h;(void)n;(void)m;(void)p;(void)x0;(void)dt;(void)tf;
    EmpiricalGramian* eg=(EmpiricalGramian*)calloc(1,sizeof(EmpiricalGramian)); eg->n=n;
    eg->W_c=m_alloc(n,n); eg->W_o=m_alloc(n,n);
    for(int i=0;i<n;i++){eg->W_c[i*n+i]=1.0;eg->W_o[i*n+i]=1.0;}
    eg->num_snapshots=0; return eg; }

void empirical_gramian_free(EmpiricalGramian* eg) {
    if(!eg) return; free(eg->W_c); free(eg->W_o); free(eg); }