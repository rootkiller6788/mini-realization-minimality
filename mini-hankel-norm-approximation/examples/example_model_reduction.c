#include <stdio.h>
#include <math.h>
#include "../include/hankel_approx.h"
#include "../include/hankel_gramians.h"
#include "../include/hankel_balance.h"

int main(void) {
    printf("=== Hankel Norm Model Reduction Example ===\n\n");
    size_t n=4,m=1,p=1;
    hankel_op_t *op=hankel_op_alloc(n,m,p);
    double A[16]={0.8,0,0,0, 0,0.6,0,0, 0,0,0.4,0, 0,0,0,0.2};
    double B[4]={1.0,0.5,0.3,0.1};
    double C[4]={1.0,0.8,0.6,0.4};
    for(size_t i=0;i<n*n;i++)op->A[i]=A[i];
    for(size_t i=0;i<n;i++){op->B[i]=B[i];op->C[i]=C[i];}
    gramian_controllability_d(op->A,op->B,n,m,op->P);
    gramian_observability_d(op->A,op->C,n,p,op->Q);
    double sigma[4];
    hankel_op_singular_values(op,sigma);
    printf("Hankel singular values:\n");
    for(size_t i=0;i<n;i++)printf("  sigma_%zu = %.6f\n",i+1,sigma[i]);
    size_t r=2;
    hankel_reduced_sys_t *red=hankel_optimal_approx(op,r);
    printf("\nReduced to order %zu:\n",r);
    printf("  Hankel error: %.6f\n",red->error_bound);
    printf("  L-inf bound:  %.6f\n",red->l_inf_bound);
    printf("  Ratio: %.2f%%\n",100.0*sigma[r]/sigma[0]);
    double alpha,beta;
    hankel_decay_rate(sigma,n,&alpha,&beta);
    printf("\nHSV decay: beta=%.4f, alpha=%.4f\n",beta,alpha);
    hankel_reduced_sys_free(red); hankel_op_free(op);
    printf("\nDone.\n"); return 0;
}
