#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/hankel_matrix.h"
#include "../include/hankel_utils.h"

int main(void) {
    printf("=== test_hankel_svd ===\n");
    double mkv[] = {1.0, 2.0, 3.0, 4.0};
    hankel_dense_t *H = hankel_from_markov(mkv, 4, 3, 2);
    hankel_svd_t *svd = hankel_svd_alloc(3, 2, 2);
    int ret = hankel_svd(H, svd);
    assert(ret == 0);
    assert(svd->S[0] > 0.0);
    printf("  sigma_1 = %g\n", svd->S[0]);
    printf("  sigma_2 = %g\n", svd->S[1]);
    hankel_svd_free(svd);
    hankel_dense_free(H);
    printf("PASS: test_hankel_svd\n");
    return 0;
}
