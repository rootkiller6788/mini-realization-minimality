#include <stdio.h>
#include <math.h>
#include "../include/hankel_nehari.h"
#include "../include/hankel_gramians.h"

int main(void) {
    printf("=== Nehari Problem Example ===\n\n");
    size_t n=3,m=1,p=1;
    hankel_op_t *op=hankel_op_alloc(n,m,p);
    double A[9]={0.7,0,0, 0,0.5,0, 0,0,0.3};
    double B[3]={1.0,0.6,0.2};
    double C[3]={1.0,0.8,0.4};
    for(size_t i=0;i<n*n;i++)op->A[i]=A[i];
    for(size_t i=0;i<n;i++){op->B[i]=B[i];op->C[i]=C[i];}
    gramian_controllability_d(op->A,op->B,n,m,op->P);
    gramian_observability_d(op->A,op->C,n,p,op->Q);
    nehari_solution_t *ns=nehari_solve(op);
    printf("Nehari distance: %.6f\n",ns->distance);
    printf("Hankel norm:     %.6f\n",hankel_op_norm(op,100,1e-10));
    printf("\nHankel singular values:\n");
    for(size_t i=0;i<ns->n_sigma;i++)printf("  sigma_%zu = %.6f\n",i+1,ns->sigma[i]);
    printf("\nLower bound(r=1): %.6f\n",nehari_lower_bound(ns->sigma,n,1));
    printf("Upper bound(r=1): %.6f\n",nehari_upper_bound(ns->sigma,n,1));
    nehari_solution_free(ns); hankel_op_free(op);
    printf("\nDone.\n"); return 0;
}
