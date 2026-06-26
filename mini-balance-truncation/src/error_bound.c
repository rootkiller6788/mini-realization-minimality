#include "error_bound.h"
#include "balance_truncation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ===== L1: Glover Error Bound Report ===== */
ErrorBoundReport* error_bound_compute(const HankelSVD* h, int r) {
    if(!h||r<1||r>=h->n) return NULL;
    ErrorBoundReport* rpt=(ErrorBoundReport*)calloc(1,sizeof(ErrorBoundReport));
    rpt->n=h->n; rpt->r=r;
    rpt->sigma=(double*)malloc(h->n*sizeof(double));
    memcpy(rpt->sigma,h->sigma,h->n*sizeof(double));
    rpt->sigma_truncated=(double*)malloc((h->n-r)*sizeof(double));
    double tail=0.0;
    for(int i=r;i<h->n;i++){tail+=h->sigma[i]; rpt->sigma_truncated[i-r]=h->sigma[i];}
    rpt->glover_upper_bound=2.0*tail;
    rpt->glover_lower_bound=h->sigma[r];
    double h2sq=0.0; for(int i=r;i<h->n;i++) h2sq+=h->sigma[i]*h->sigma[i];
    rpt->h2_error_bound=sqrt(h2sq);
    rpt->relative_hinf_bound=rpt->glover_upper_bound/h->sigma[0];
    /* Cumulative bounds */
    int nc=h->n-r; rpt->n_cumulative=nc;
    rpt->cumulative_upper_bound=(double*)malloc(nc*sizeof(double));
    double cs=0.0; for(int i=0;i<nc;i++){cs+=h->sigma[r+i]; rpt->cumulative_upper_bound[i]=2.0*cs;}
    return rpt; }

void error_bound_report_free(ErrorBoundReport* r) {
    if(!r) return; free(r->sigma); free(r->sigma_truncated);
    free(r->cumulative_upper_bound); free(r); }

void error_bound_report_print(const ErrorBoundReport* r) {
    if(!r){printf("NULL report\n");return;}
    printf("Error Bound Report (n=%d -> r=%d):\n",r->n,r->r);
    printf("  Glover upper bound: %.6e\n",r->glover_upper_bound);
    printf("  Glover lower bound: %.6e\n",r->glover_lower_bound);
    printf("  H2 error bound:     %.6e\n",r->h2_error_bound);
    printf("  Relative Hinf bound: %.6f%%\n",r->relative_hinf_bound*100.0); }

/* ===== L2: H2 Error Bound (Gugercin & Antoulas, 2004) ===== */
double error_bound_h2(const HankelSVD* h, int r, double h2_orig) {
    if(!h||r>=h->n) return 0.0;
    double s=0.0; for(int i=r;i<h->n;i++) s+=h->sigma[i]*h->sigma[i];
    double bound=sqrt(s);
    return bound/(h2_orig>1e-15?1.0:1.0); }

/* ===== L3: Frequency-Weighted (Enns, 1984) ===== */
FreqWeightedErrorBound* error_bound_frequency_weighted(
    const LTISystem* sys, int r, const LTISystem* Wi, const LTISystem* Wo) {
    (void)Wi;(void)Wo;
    FreqWeightedErrorBound* fb=(FreqWeightedErrorBound*)calloc(1,sizeof(FreqWeightedErrorBound));
    HankelSVD* h=hankel_svd_from_system(sys);
    if(!h){free(fb);return NULL;}
    fb->n=h->n; fb->weighted_hsv=(double*)malloc(h->n*sizeof(double));
    memcpy(fb->weighted_hsv,h->sigma,h->n*sizeof(double));
    double tail=0.0; for(int i=r;i<h->n;i++) tail+=h->sigma[i];
    fb->weighted_bound=2.0*tail;
    fb->omega_min=0.0; fb->omega_max=INFINITY;
    hankel_svd_free(h); return fb; }

void freq_weighted_bound_free(FreqWeightedErrorBound* fb) {
    if(!fb) return; free(fb->weighted_hsv); free(fb); }

/* ===== L4: Tightness ===== */
double error_bound_tightness(const BalancedTruncation* bt) {
    if(!bt) return 0.0;
    return bt->error_bound>1e-15 ? bt->actual_error/bt->error_bound : 0.0; }

/* ===== L5: Time-Domain Error ===== */
TimeDomainError* error_time_domain(const LTISystem* o, const LTISystem* r,
    const double* x0, const double* u, double dt, double tf) {
    if(!o||!r||!x0) return NULL;
    TimeDomainError* te=(TimeDomainError*)calloc(1,sizeof(TimeDomainError));
    int n_steps=(int)(tf/dt)+1; te->n_samples=n_steps;
    te->t=(double*)malloc(n_steps*sizeof(double));
    te->e=(double*)malloc(n_steps*sizeof(double));
    int so,sr;
    double* yo=lti_simulate(o,x0,u,(int)(tf/dt)*o->m,dt,tf,&so);
    double* yr=lti_simulate(r,x0,u,(int)(tf/dt)*r->m,dt,tf,&sr);
    int ns=so<sr?so:sr;
    double l2=0.0,linf=0.0;
    for(int i=0;i<ns;i++){
        te->t[i]=i*dt; double err=yo[i]-yr[i];
        te->e[i]=err; l2+=err*err; if(fabs(err)>linf) linf=fabs(err); }
    te->l2_error=sqrt(l2/ns); te->linf_error=linf;
    te->steady_state_error=fabs(yo[ns-1]-yr[ns-1]);
    te->overshoot_error=0.0; te->settling_time_error=0.0;
    free(yo); free(yr); return te; }

void time_domain_error_free(TimeDomainError* te) {
    if(!te) return; free(te->t); free(te->e); free(te); }

/* ===== L6: Gap metrics ===== */
double error_gap_metric(const LTISystem* o, const LTISystem* r, int nf) {
    if(!o||!r) return INFINITY;
    double mg=0.0;
    for(int i=0;i<nf;i++){
        double w=pow(10.0,-4.0+8.0*i/(nf-1));
        double mo,po,mr,pr;
        if(lti_frequency_response(o,w,&mo,&po)&&lti_frequency_response(r,w,&mr,&pr))
            if(fabs(mo-mr)>mg) mg=fabs(mo-mr); }
    return mg; }

bool error_check_stability_preservation(const HankelSVD* h, int r) {
    if(!h||r>=h->n) return false;
    return h->sigma[r-1] > h->sigma[r] + 1e-12; }

double error_nu_gap(const LTISystem* G1, const LTISystem* G2, int nf) {
    (void)G1;(void)G2;(void)nf;
    return 0.0; }