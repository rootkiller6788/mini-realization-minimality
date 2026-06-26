/**
 * @file example_mass_spring.c
 * @brief L6: Mass-Spring-Damper Chain Model Reduction
 *
 * Mechanical system with n masses connected by springs and dampers.
 * Demonstrates modal truncation and structure-preserving reduction
 * for second-order systems.
 */
#include "../include/mor_core.h"
#include "../include/mor_modal.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Mass-Spring-Damper Chain Reduction ===\n\n");

    int n_mass = 6; /* 6 masses -> 12 state variables */
    int n = 2 * n_mass;
    double m = 1.0, k = 10.0, d = 0.5;

    LTISystem *sys = mor_system_alloc(n, 1, 1);
    if (!sys) { printf("Alloc failed\n"); return 1; }

    /* State: [q1,...,qn, qdot1,...,qdotn]
       A = [0 I; -M^{-1}K, -M^{-1}D] */
    for (int i = 0; i < n_mass; i++) {
        sys->A[i*n + n_mass + i] = 1.0; /* upper-right identity */
        /* Lower-left: -K/m (tridiagonal) */
        sys->A[(n_mass+i)*n + i] = -2.0 * k / m;
        if (i > 0) sys->A[(n_mass+i)*n + i-1] = k / m;
        if (i < n_mass-1) sys->A[(n_mass+i)*n + i+1] = k / m;
        /* Lower-right: -D/m */
        sys->A[(n_mass+i)*n + n_mass+i] = -d / m * 2.0;
        if (i > 0) sys->A[(n_mass+i)*n + n_mass+i-1] = d / m;
        if (i < n_mass-1) sys->A[(n_mass+i)*n + n_mass+i+1] = d / m;
    }

    sys->B[n_mass] = 1.0;  /* Force on first mass */
    sys->C[0] = 1.0;       /* Displacement of first mass */

    printf("Original order: n = %d\n", n);
    printf("System stable: %s\n", mor_is_stable(sys) ? "yes" : "no");

    /* Modal truncation: keep r slowest modes */
    int r = 4;
    ReductionResult *res = mor_reduction_result_alloc(n, r);
    if (mor_modal_truncation(sys, r, MODAL_DOMINANCE_REAL_PART, res) == 0) {
        printf("\nModal truncation to r = %d:\n", r);
        printf("  Method: %s\n", mor_method_name(res->method));
        printf("  Stability preserved: %s\n",
               res->stability_preserved ? "yes" : "no");

        double G_orig, G_im, G_red_re, G_red_im;
        mor_transfer_eval(sys, 0.0, 0.0, &G_orig, &G_im);
        mor_transfer_eval(res->reduced_system, 0.0, 0.0, &G_red_re, &G_red_im);
        printf("  DC gain original: %.6f\n", G_orig);
        printf("  DC gain reduced:  %.6f\n", G_red_re);
        printf("  DC relative error: %.4e\n",
               fabs(G_orig - G_red_re) / (fabs(G_orig) + 1e-12));
    }

    /* Timescale separation analysis */
    double ratio, cond;
    mor_timescale_separation(sys, r, &ratio, &cond);
    printf("\nTime-scale separation (r=%d):\n", r);
    printf("  Ratio (slow/fast): %.4f\n", ratio);
    printf("  Fast subsystem cond: %.4e\n", cond);

    /* Structure-preserving reduction for second-order form */
    printf("\nStructure-preserving second-order reduction:\n");
    double *Mmat = (double *)calloc((size_t)n_mass*n_mass, sizeof(double));
    double *Dmat = (double *)calloc((size_t)n_mass*n_mass, sizeof(double));
    double *Kmat = (double *)calloc((size_t)n_mass*n_mass, sizeof(double));
    double *Bf = (double *)calloc((size_t)n_mass, sizeof(double));
    double *Cq = (double *)calloc((size_t)n_mass, sizeof(double));
    for (int i = 0; i < n_mass; i++) {
        Mmat[i*n_mass+i] = m;
        Kmat[i*n_mass+i] = 2.0*k; Dmat[i*n_mass+i] = 2.0*d;
        if (i>0) { Kmat[i*n_mass+i-1] = -k; Dmat[i*n_mass+i-1] = -d; }
        if (i<n_mass-1) { Kmat[i*n_mass+i+1] = -k; Dmat[i*n_mass+i+1] = -d; }
    }
    Bf[0] = 1.0; Cq[0] = 1.0;
    int r2 = 3;
    double *Mr=(double*)calloc(r2*r2,sizeof(double)), *Dr=(double*)calloc(r2*r2,sizeof(double));
    double *Kr=(double*)calloc(r2*r2,sizeof(double)), *Bfr=(double*)calloc(r2,sizeof(double));
    double *Cqr=(double*)calloc(r2,sizeof(double));
    mor_second_order_modal(Mmat, Dmat, Kmat, Bf, Cq, n_mass, 1, 1, r2,
                           Mr, Dr, Kr, Bfr, Cqr);
    printf("  Reduced to %d dof (preserving 2nd-order structure)\n", r2);
    printf("  Mr(0,0) = %.4f, Kr(0,0) = %.4f\n", Mr[0], Kr[0]);

    free(Mmat); free(Dmat); free(Kmat); free(Bf); free(Cq);
    free(Mr); free(Dr); free(Kr); free(Bfr); free(Cqr);
    mor_reduction_result_free(res);
    mor_system_free(sys);

    printf("\n=== Example Complete ===\n");
    return 0;
}
