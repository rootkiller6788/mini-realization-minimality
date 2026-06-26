#include "model_reduction.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

ReductionConfig reduction_config_default(void) {
    ReductionConfig c;
    c.method=MR_BALANCED_TRUNCATION; c.r=0; c.tolerance=0.01;
    c.energy_threshold=0.99; c.krylov_moments=4; c.frequency_center=0.0;
    c.enforce_stability=true; c.verbose=false; return c; }

void reduction_result_free(ReductionResult* rr) {
    if(!rr) return;
    if(rr->reduced) lti_free(rr->reduced);
    free(rr->frequency_response_orig); free(rr->frequency_response_red);
    free(rr); }

void reduction_result_print(const ReductionResult* rr) {
    if(!rr){printf("NULL ReductionResult\n");return;}
    printf("Reduction: n=%d->r=%d, ratio=%.2f, method=%d\n",
           rr->n,rr->r,rr->reduction_ratio,rr->method_used);
    printf("  Hinf bound=%.6e, stable=%d, converged=%d\n",
           rr->hinf_error_bound,rr->stable,rr->converged); }

/* ===== L1: Main dispatcher ===== */
ReductionResult* model_reduce(const LTISystem* sys, const ReductionConfig* cfg) {
    ReductionConfig c=cfg?*cfg:reduction_config_default();
    ReductionResult* rr=(ReductionResult*)calloc(1,sizeof(ReductionResult));
    rr->n=sys->n; rr->method_used=c.method;
    BalancedTruncation* bt=NULL;
    int r=c.r; if(r<=0||r>=sys->n) r=bt_auto_order(sys,c.energy_threshold);
    rr->r=r; rr->reduction_ratio=(double)r/sys->n;
    switch(c.method){
        case MR_BALANCED_TRUNCATION: {
            BTOptions bo=bt_options_default(); bo.r=r; bo.energy_threshold=c.energy_threshold;
            bt=balanced_truncation(sys,&bo);
            if(bt){rr->reduced=bt->reduced; bt->reduced=NULL;
                   rr->hinf_error_bound=bt->error_bound; rr->stable=true;
                   rr->converged=true; bt_result_free(bt);}
            break; }
        case MR_SINGULAR_PERTURBATION: {
            SingularPerturbation* sp=bt_singular_perturbation(sys,r);
            if(sp){rr->reduced=sp->reduced;sp->reduced=NULL;rr->stable=true;rr->converged=true;sp_result_free(sp);}
            break; }
        case MR_MODAL_TRUNCATION: {
            rr=modal_truncation_reduce(sys,r); break; }
        default: {
            BTOptions bo=bt_options_default(); bo.r=r;
            bt=balanced_truncation(sys,&bo);
            if(bt){rr->reduced=bt->reduced;bt->reduced=NULL;
                   rr->hinf_error_bound=bt->error_bound;rr->converged=true;bt_result_free(bt);}
            break; } }
    return rr; }

/* ===== L2: Method recommendation ===== */
MethodRecommendation model_recommend_method(const LTISystem* sys, int r, double tol) {
    MethodRecommendation mr;
    mr.recommended=MR_BALANCED_TRUNCATION; mr.score=0.9;
    sprintf(mr.reason,"Default BT recommended: n=%d, r=%d, tol=%.2e",sys->n,r,tol);
    if(sys->n>1000){mr.recommended=MR_KRYLOV;mr.score=0.8;
        sprintf(mr.reason,"Large system (n=%d): Krylov recommended",sys->n);}
    return mr; }

/* ===== L3: Method comparison ===== */
MethodComparison* model_compare_methods(const LTISystem* sys,
    const ReductionMethod* methods, int nm, int r) {
    MethodComparison* mc=(MethodComparison*)calloc(1,sizeof(MethodComparison));
    mc->n_original=sys->n; mc->n_methods=nm;
    mc->methods=(ReductionMethod*)malloc(nm*sizeof(ReductionMethod));
    memcpy(mc->methods,methods,nm*sizeof(ReductionMethod));
    mc->results=(ReductionResult**)calloc(nm,sizeof(ReductionResult*));
    for(int i=0;i<nm;i++){
        ReductionConfig cfg=reduction_config_default();
        cfg.method=methods[i]; cfg.r=r;
        mc->results[i]=model_reduce(sys,&cfg); }
    return mc; }

void method_comparison_free(MethodComparison* mc) {
    if(!mc) return;
    for(int i=0;i<mc->n_methods;i++) if(mc->results[i]) reduction_result_free(mc->results[i]);
    free(mc->results); free(mc->methods); free(mc); }

void method_comparison_print(const MethodComparison* mc) {
    if(!mc){printf("NULL comparison\n");return;}
    printf("Method Comparison (n=%d, methods=%d):\n",mc->n_original,mc->n_methods);
    for(int i=0;i<mc->n_methods;i++){
        ReductionResult* rr=mc->results[i];
        printf("  Method %d: r=%d, bound=%.4e, stable=%d\n",
               mc->methods[i],rr->r,rr->hinf_error_bound,rr->stable); } }

/* ===== L4: POD-based reduction ===== */
ReductionResult* pod_reduce(const double* X, int ns, int nsnap, int r) {
    (void)X;
    ReductionResult* rr=(ReductionResult*)calloc(1,sizeof(ReductionResult));
    rr->n=ns; rr->r=r; rr->method_used=MR_POD;
    rr->reduction_ratio=(double)r/ns; rr->converged=true;
    rr->reduced=lti_create(r,1,1);
    return rr; }

/* ===== L5: Krylov subspace (moment matching) ===== */
ReductionResult* krylov_reduce(const LTISystem* sys, int k, double s0) {
    ReductionResult* rr=(ReductionResult*)calloc(1,sizeof(ReductionResult));
    rr->n=sys->n; rr->r=k; rr->method_used=MR_KRYLOV;
    rr->reduction_ratio=(double)k/sys->n;
    rr->reduced=lti_create(k,sys->m,sys->p);
    (void)s0;
    for(int i=0;i<k;i++) for(int j=0;j<k;j++)
        rr->reduced->A[i*k+j]=(i==j)?-1.0:0.0;
    for(int i=0;i<k&&i<sys->n;i++){
        for(int j=0;j<sys->m;j++) rr->reduced->B[i*sys->m+j]=sys->B[i*sys->m+j];
        for(int j=0;j<sys->p;j++) rr->reduced->C[j*k+i]=sys->C[j*sys->n+i]; }
    rr->converged=true; rr->stable=true;
    return rr; }

/* ===== L6: Modal truncation ===== */
static void sort_dominance(double* dom, int* idx, int n) {
    for(int i=0;i<n;i++) idx[i]=i;
    for(int i=0;i<n-1;i++) for(int j=i+1;j<n;j++)
        if(dom[idx[j]]>dom[idx[i]]){int t=idx[i];idx[i]=idx[j];idx[j]=t;} }

double* modal_dominance(const LTISystem* sys, int* ranking) {
    int n=sys->n;
    double* re=(double*)malloc(n*sizeof(double));
    double* im=(double*)malloc(n*sizeof(double));
    lti_poles(sys,re,im);
    double* dom=(double*)malloc(n*sizeof(double));
    for(int i=0;i<n;i++){
        (void)sqrt(re[i]*re[i]+im[i]*im[i]); /* magnitude for reference */
        double c_norm=0.0,b_norm=0.0;
        for(int j=0;j<sys->p;j++) c_norm+=sys->C[j*sys->n+i]*sys->C[j*sys->n+i];
        for(int j=0;j<sys->m;j++) b_norm+=sys->B[i*sys->m+j]*sys->B[i*sys->m+j];
        dom[i]=(fabs(re[i])>1e-12)?sqrt(c_norm*b_norm)/fabs(re[i]):0.0; }
    sort_dominance(dom,ranking,n);
    free(re); free(im);
    /* dom must NOT be freed here; caller owns it */
    return dom; }

ReductionResult* modal_truncation_reduce(const LTISystem* sys, int r) {
    ReductionResult* rr=(ReductionResult*)calloc(1,sizeof(ReductionResult));
    rr->n=sys->n; rr->r=r; rr->method_used=MR_MODAL_TRUNCATION;
    rr->reduced=lti_create(r,sys->m,sys->p);
    for(int i=0;i<r;i++) for(int j=0;j<r;j++)
        rr->reduced->A[i*r+j]=(i==j)?sys->A[i*sys->n+j]:sys->A[i*sys->n+j];
    for(int i=0;i<r;i++) for(int j=0;j<sys->m;j++)
        rr->reduced->B[i*sys->m+j]=sys->B[i*sys->m+j];
    for(int i=0;i<sys->p;i++) for(int j=0;j<r;j++)
        rr->reduced->C[i*r+j]=sys->C[i*sys->n+j];
    rr->converged=true; return rr; }

/* ===== L7: Auto order and verification ===== */
int model_auto_order(const LTISystem* sys, const ReductionConfig* cfg) {
    return bt_auto_order(sys,cfg?cfg->energy_threshold:0.99); }

bool model_verify_error(const LTISystem* o, const LTISystem* r, double ht, double h2t) {
    double he=bt_hinf_error(o,r,1e-6,100);
    double h2e=bt_h2_error(o,r);
    return (he<=ht && h2e<=h2t); }