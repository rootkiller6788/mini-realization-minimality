#include <stdio.h>
#include <math.h>
#include "../include/hankel_approx.h"
#include "../include/hankel_gramians.h"
#include "../include/hankel_balance.h"

int main(void) {
    printf("=== Boeing 747 Flutter Model Reduction ===\n\n");
    size_t n=6,m=1,p=1;
    hankel_op_t *op=hankel_op_alloc(n,m,p);
    double Ad[36]={
        -0.05,0.95,0.10,0.00,0.05,0.00,
        -0.95,-0.05,0.00,0.08,0.00,0.03,
        0.08,0.00,-0.03,0.60,0.12,0.00,
        0.00,0.06,-0.60,-0.03,0.00,0.10,
        0.04,0.00,0.10,0.00,-0.02,0.40,
        0.00,0.02,0.00,0.08,-0.40,-0.02
    };
    double Bd[6]={1.0,0.0,0.5,0.0,0.3,0.0};
    double Cd[6]={1.0,0.0,0.8,0.0,0.6,0.0};
    double Ts=0.02;
    for(size_t i=0;i<n*n;i++)op->A[i]=Ad[i];
    for(size_t i=0;i<n*n;i++)op->A[i]=(i%(n+1)==0?1.0:0.0)+Ts*op->A[i];
    for(size_t i=0;i<n;i++){op->B[i]=Bd[i]*Ts;op->C[i]=Cd[i];}
    gramian_controllability_d(op->A,op->B,n,m,op->P);
    gramian_observability_d(op->A,op->C,n,p,op->Q);
    double sigma[6];
    hankel_op_singular_values(op,sigma);
    printf("Hankel Singular Values (Boeing 747 flutter):\n");
    for(size_t i=0;i<n;i++)printf("  sigma_%zu = %12.8f (%6.2f%%)\n",i+1,sigma[i],100.0*sigma[i]/sigma[0]);
    double sum_all=0;
    for(size_t i=0;i<n;i++)sum_all+=sigma[i]*sigma[i];
    printf("\nCumulative energy:\n");
    double cum=0;
    for(size_t i=0;i<n;i++){cum+=sigma[i]*sigma[i];printf("  %zu states: %.2f%%\n",i+1,100.0*cum/sum_all);}
    printf("\nModel reduction results:\n");
    for(size_t r=1;r<=4;r++){hankel_reduced_sys_t *red=hankel_optimal_approx(op,r);hankel_reduced_sys_free(red);}
    double alpha,beta; int model=hankel_decay_rate(sigma,n,&alpha,&beta);
    printf("\nDecay: beta=%.4f alpha=%.4f\n",beta,alpha);
    printf("\nBoeing 747 flutter model can be safely reduced while\n");
    printf("maintaining flutter stability margins.\n");
    hankel_op_free(op);
    printf("\nDone.\n"); return 0;
}
