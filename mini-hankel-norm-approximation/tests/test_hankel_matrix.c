#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/hankel_matrix.h"
#include "../include/hankel_utils.h"

static int test_construct(void) {
    double mkv[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    hankel_dense_t *H = hankel_from_markov(mkv, 5, 3, 3);
    assert(H); assert(H->rows==3); assert(H->cols==3);
    assert(fabs(hankel_get(H,0,0)-1.0)<1e-10);
    assert(fabs(hankel_get(H,2,2)-5.0)<1e-10);
    hankel_dense_free(H); return 0;
}

static int test_matvec(void) {
    double mkv[] = {1.0, 2.0, 3.0};
    hankel_dense_t *H = hankel_from_markov(mkv,3,2,2);
    double x[]={1,1}, y[2];
    hankel_matvec(H,x,y);
    assert(fabs(y[0]-3.0)<1e-10);
    assert(fabs(y[1]-5.0)<1e-10);
    hankel_dense_free(H); return 0;
}

static int test_frobenius(void) {
    double mkv[]={1,0,0};
    hankel_dense_t *H=hankel_from_markov(mkv,3,2,2);
    assert(fabs(hankel_frobenius(H)-1.0)<1e-10);
    hankel_dense_free(H); return 0;
}

static int test_trace(void) {
    double mkv[]={1,0,1};
    hankel_dense_t *H=hankel_from_markov(mkv,3,2,2);
    assert(fabs(hankel_trace(H)-2.0)<1e-10);
    hankel_dense_free(H); return 0;
}

static int test_rank(void) {
    double mkv[]={1,2,3,4,5};
    hankel_dense_t *H=hankel_from_markov(mkv,5,3,3);
    size_t r=hankel_rank(H,1e-8);
    assert(r<=3);
    hankel_dense_free(H); return 0;
}

static int test_eigen(void) {
    double mkv[]={1,0,1};
    hankel_dense_t *H=hankel_from_markov(mkv,3,2,2);
    double er[2],ei[2];
    assert(hankel_eigenvalues(H,er,ei)==0);
    hankel_dense_free(H); return 0;
}

static int test_shift(void) {
    double mkv[]={1,2,3,4,5};
    hankel_dense_t *H=hankel_from_markov(mkv,5,3,3);
    double old=hankel_get(H,0,1);
    hankel_shift(H);
    assert(fabs(hankel_get(H,0,0)-old)<1e-10);
    hankel_dense_free(H); return 0;
}

int main(void) {
    printf("=== test_hankel_matrix ===\n");
    test_construct(); printf("PASS: construct\n");
    test_matvec();    printf("PASS: matvec\n");
    test_frobenius(); printf("PASS: frobenius\n");
    test_trace();     printf("PASS: trace\n");
    test_rank();      printf("PASS: rank\n");
    test_eigen();     printf("PASS: eigenvalues\n");
    test_shift();     printf("PASS: shift\n");
    printf("All tests passed!\n");
    return 0;
}
