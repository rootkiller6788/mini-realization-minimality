#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "../include/hankel_approx.h"
#include "../include/hankel_gramians.h"
#include "../include/hankel_utils.h"

int main(void) {
    printf("=== test_hankel_approx ===\n");
    size_t n = 4, m = 1, p = 1;
    hankel_op_t *op = hankel_op_alloc(n, m, p);
    double A_data[] = {0.8,0,0,0, 0,0.6,0,0, 0,0,0.4,0, 0,0,0,0.2};
    double B_data[] = {1.0, 0.5, 0.3, 0.1};
    double C_data[] = {1.0, 0.8, 0.6, 0.4};
    memcpy(op->A, A_data, n*n*sizeof(double));
    memcpy(op->B, B_data, n*m*sizeof(double));
    memcpy(op->C, C_data, p*n*sizeof(double));
    gramian_controllability_d(op->A, op->B, n, m, op->P);
    gramian_observability_d(op->A, op->C, n, p, op->Q);
    double sigma[4];
    int ret = hankel_op_singular_values(op, sigma);
    assert(ret == 0);
    printf("  HSV: %.6f %.6f %.6f %.6f\n", sigma[0], sigma[1], sigma[2], sigma[3]);
    assert(sigma[0] > 0);
    double hnorm = hankel_op_norm(op, 100, 1e-10);
    printf("  Hankel norm: %.6f\n", hnorm);
    hankel_reduced_sys_t *red = hankel_optimal_approx(op, 2);
    assert(red != NULL);
    printf("  Reduced order: %zu\n", red->r);
    double omega_grid[] = {0.0, 0.1, 0.5, 1.0};
    double val_err;
    hankel_approx_validate(op, red, omega_grid, 4, &val_err);
    hankel_reduced_sys_free(red);
    hankel_op_free(op);
    printf("PASS: test_hankel_approx\n");
    return 0;
}
