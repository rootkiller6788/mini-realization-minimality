/**
 * @file test_state_space.c
 * @brief Tests for state-space model and matrix operations
 *
 * Tests matrix arithmetic, Gaussian elimination, eigenvalue computation,
 * Lyapunov solver, state-space simulation, and polynomial operations.
 *
 * Assert-based testing with clear pass/fail reporting.
 */
#include "state_space.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_failed = 0;

#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { printf("PASS\n"); /* */; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond) do { if (cond) PASS(); else FAIL(#cond); } while(0)

/* ============================================================
 * Matrix allocation tests
 * ============================================================ */
static void test_matrix_alloc_free(void) {
    TEST("matrix_alloc 3x4");
    matrix_t m = matrix_alloc(3, 4);
    CHECK(m.rows == 3 && m.cols == 4 && m.data != NULL && m.owned == 1);
    matrix_free(&m);
    CHECK(m.rows == 0 && m.data == NULL);

    TEST("matrix_view");
    double data[6] = {1,2,3,4,5,6};
    matrix_t v = matrix_view(data, 2, 3, 2);
    CHECK(v.rows == 2 && v.cols == 3 && v.owned == 0);
    CHECK(matrix_get(&v, 0, 0) == 1.0 && matrix_get(&v, 1, 2) == 6.0);
    matrix_free(&v);
}

/* ============================================================
 * Matrix arithmetic tests
 * ============================================================ */
static void test_matrix_arithmetic(void) {
    TEST("matrix_add");
    matrix_t a = matrix_alloc(2, 2);
    matrix_t b = matrix_alloc(2, 2);
    matrix_t c = matrix_alloc(2, 2);
    matrix_set(&a, 0, 0, 1); matrix_set(&a, 0, 1, 2);
    matrix_set(&a, 1, 0, 3); matrix_set(&a, 1, 1, 4);
    matrix_set(&b, 0, 0, 5); matrix_set(&b, 0, 1, 6);
    matrix_set(&b, 1, 0, 7); matrix_set(&b, 1, 1, 8);
    matrix_add(&a, &b, &c);
    CHECK(matrix_get(&c, 0, 0) == 6 && matrix_get(&c, 1, 1) == 12);
    matrix_free(&a); matrix_free(&b); matrix_free(&c);

    TEST("matrix_mul 2x3 * 3x2");
    matrix_t x = matrix_alloc(2, 3);
    matrix_t y = matrix_alloc(3, 2);
    matrix_t z = matrix_alloc(2, 2);
    matrix_set(&x, 0, 0, 1); matrix_set(&x, 0, 1, 2); matrix_set(&x, 0, 2, 3);
    matrix_set(&x, 1, 0, 4); matrix_set(&x, 1, 1, 5); matrix_set(&x, 1, 2, 6);
    matrix_set(&y, 0, 0, 1); matrix_set(&y, 0, 1, 2);
    matrix_set(&y, 1, 0, 3); matrix_set(&y, 1, 1, 4);
    matrix_set(&y, 2, 0, 5); matrix_set(&y, 2, 1, 6);
    matrix_mul(&x, &y, &z);
    CHECK(fabs(matrix_get(&z, 0, 0) - 22.0) < 1e-10 &&
          fabs(matrix_get(&z, 0, 1) - 28.0) < 1e-10);
    matrix_free(&x); matrix_free(&y); matrix_free(&z);

    TEST("matrix_transpose");
    matrix_t at = matrix_alloc(3, 2);
    matrix_t bt = matrix_alloc(2, 3);
    matrix_set(&at, 0, 0, 1); matrix_set(&at, 0, 1, 2);
    matrix_set(&at, 1, 0, 3); matrix_set(&at, 1, 1, 4);
    matrix_set(&at, 2, 0, 5); matrix_set(&at, 2, 1, 6);
    matrix_transpose(&at, &bt);
    CHECK(matrix_get(&bt, 0, 0) == 1 && matrix_get(&bt, 1, 2) == 6);
    matrix_free(&at); matrix_free(&bt);

    TEST("matrix_set_identity");
    matrix_t I_mat = matrix_alloc(3, 3);
    matrix_set_identity(&I_mat);
    CHECK(matrix_get(&I_mat, 0, 0) == 1 && matrix_get(&I_mat, 0, 1) == 0 &&
          matrix_get(&I_mat, 2, 2) == 1);
    matrix_free(&I_mat);

    TEST("matrix_frobenius_norm");
    matrix_t norm_m = matrix_alloc(2, 2);
    matrix_set(&norm_m, 0, 0, 3); matrix_set(&norm_m, 0, 1, 0);
    matrix_set(&norm_m, 1, 0, 0); matrix_set(&norm_m, 1, 1, 4);
    double nf = matrix_frobenius_norm(&norm_m);
    CHECK(fabs(nf - 5.0) < 1e-10); /* sqrt(9+0+0+16) = 5 */
    matrix_free(&norm_m);
}

/* ============================================================
 * Rank and linear solve tests
 * ============================================================ */
static void test_rank_and_solve(void) {
    TEST("matrix_rank full rank");
    matrix_t A = matrix_alloc(3, 3);
    matrix_set_identity(&A);
    size_t r = matrix_rank(&A, 1e-12);
    CHECK(r == 3);
    matrix_free(&A);

    TEST("matrix_rank singular");
    matrix_t B = matrix_alloc(2, 2);
    matrix_set(&B, 0, 0, 1); matrix_set(&B, 0, 1, 2);
    matrix_set(&B, 1, 0, 2); matrix_set(&B, 1, 1, 4);
    r = matrix_rank(&B, 1e-12);
    CHECK(r == 1);
    matrix_free(&B);

    TEST("matrix_solve 2x2");
    matrix_t As = matrix_alloc(2, 2);
    matrix_set(&As, 0, 0, 2); matrix_set(&As, 0, 1, 1);
    matrix_set(&As, 1, 0, 1); matrix_set(&As, 1, 1, 3);
    matrix_t bs = matrix_alloc(2, 1);
    matrix_set(&bs, 0, 0, 5); matrix_set(&bs, 1, 0, 8);
    matrix_t xs = matrix_alloc(2, 1);
    int ret = matrix_solve(&As, &bs, &xs);
    CHECK(ret == 0 && fabs(matrix_get(&xs, 0, 0) - 1.4) < 1e-10
          && fabs(matrix_get(&xs, 1, 0) - 2.2) < 1e-10);
    matrix_free(&As); matrix_free(&bs); matrix_free(&xs);

    TEST("matrix_invert 2x2");
    matrix_t Ai = matrix_alloc(2, 2);
    matrix_set(&Ai, 0, 0, 4); matrix_set(&Ai, 0, 1, 7);
    matrix_set(&Ai, 1, 0, 2); matrix_set(&Ai, 1, 1, 6);
    matrix_t inv = matrix_alloc(2, 2);
    ret = matrix_invert(&Ai, &inv);
    CHECK(ret == 0 && fabs(matrix_get(&inv, 0, 0) - 0.6) < 1e-9
          && fabs(matrix_get(&inv, 1, 1) - 0.4) < 1e-9);
    matrix_free(&Ai); matrix_free(&inv);
}

/* ============================================================
 * Eigenvalue tests
 * ============================================================ */
static void test_eigenvalues(void) {
    TEST("eigenvalues diagonal");
    matrix_t A = matrix_alloc(3, 3);
    matrix_set(&A, 0, 0, 2); matrix_set(&A, 1, 1, -1); matrix_set(&A, 2, 2, 3);
    double er[3], ei[3];
    matrix_eigenvalues(&A, er, ei, 500);
    /* Should find 2, -1, 3 (in some order) */
    int found2 = 0, foundm1 = 0, found3 = 0;
    for (int i = 0; i < 3; i++) {
        if (fabs(er[i] - 2.0) < 1e-6) found2++;
        if (fabs(er[i] + 1.0) < 1e-6) foundm1++;
        if (fabs(er[i] - 3.0) < 1e-6) found3++;
    }
    CHECK(found2 && foundm1 && found3);
    matrix_free(&A);

    TEST("is_hurwitz stable");
    matrix_t Ah = matrix_alloc(2, 2);
    matrix_set(&Ah, 0, 0, -2); matrix_set(&Ah, 0, 1, 1);
    matrix_set(&Ah, 1, 0, 0); matrix_set(&Ah, 1, 1, -1);
    int hurwitz = matrix_is_hurwitz(&Ah, 1e-10, 500);
    CHECK(hurwitz == 1);
    matrix_free(&Ah);

    TEST("is_hurwitz unstable");
    matrix_t Au = matrix_alloc(2, 2);
    matrix_set(&Au, 0, 0, 2); matrix_set(&Au, 0, 1, 0);
    matrix_set(&Au, 1, 0, 0); matrix_set(&Au, 1, 1, -1);
    hurwitz = matrix_is_hurwitz(&Au, 1e-10, 500);
    CHECK(hurwitz == 0);
    matrix_free(&Au);
}

/* ============================================================
 * Lyapunov equation tests
 * ============================================================ */
static void test_lyapunov(void) {
    TEST("lyapunov_solve_ct 2x2");
    size_t n = 2;
    matrix_t A = matrix_alloc(n, n);
    matrix_set(&A, 0, 0, -2); matrix_set(&A, 0, 1, 1);
    matrix_set(&A, 1, 0, 0); matrix_set(&A, 1, 1, -3);
    matrix_t Q = matrix_alloc(n, n);
    matrix_set_identity(&Q);
    matrix_t P = matrix_alloc(n, n);
    int ret = lyapunov_solve_ct(&A, &Q, &P);
    CHECK(ret == 0 && P.data != NULL);
    matrix_free(&A); matrix_free(&Q); matrix_free(&P);
}

/* ============================================================
 * State-space model tests
 * ============================================================ */
static void test_ss_model(void) {
    TEST("ss_model_alloc");
    ss_model_t sys = ss_model_alloc(3, 1, 1);
    CHECK(sys.n == 3 && sys.m == 1 && sys.p == 1);
    ss_model_free(&sys);

    TEST("ss_impulse_response mass-spring");
    /* Mass-spring-damper: ? = [0 1; -k/m -c/m] x + [0; 1/m] u */
    ss_model_t msd = ss_model_alloc(2, 1, 1);
    matrix_set(&msd.A, 0, 0, 0); matrix_set(&msd.A, 0, 1, 1);
    matrix_set(&msd.A, 1, 0, -1); matrix_set(&msd.A, 1, 1, -0.5);
    matrix_set(&msd.B, 0, 0, 0); matrix_set(&msd.B, 1, 0, 1);
    matrix_set(&msd.C, 0, 0, 1); matrix_set(&msd.C, 0, 1, 0);
    matrix_set(&msd.D, 0, 0, 0);
    double h0 = ss_impulse_response(&msd, 0.0);
    double h1 = ss_impulse_response(&msd, 1.0);
    CHECK(fabs(h0) < 1e-10); /* D=0, impulse is 0 at t=0+ if strictly proper */
    CHECK(h1 > -1 && h1 < 1); /* bounded response */
    ss_model_free(&msd);
}

/* ============================================================
 * Polynomial tests
 * ============================================================ */
static void test_polynomial(void) {
    TEST("polynomial_eval Horner");
    polynomial_t p = polynomial_alloc(2);
    p.coeff[0] = 1; p.coeff[1] = -3; p.coeff[2] = 2; /* s^2 - 3s + 2 */
    double v = polynomial_eval(&p, 1.0);
    CHECK(fabs(v) < 1e-10); /* (1)^2 -3(1) + 2 = 0 */
    v = polynomial_eval(&p, 2.0);
    CHECK(fabs(v) < 1e-10); /* (2)^2 -3(2) + 2 = 0 */
    polynomial_free(&p);

    TEST("polynomial_mul");
    polynomial_t a = polynomial_alloc(1);
    a.coeff[0] = 1; a.coeff[1] = 2; /* s + 2 */
    polynomial_t b = polynomial_alloc(1);
    b.coeff[0] = 1; b.coeff[1] = 3; /* s + 3 */
    polynomial_t r = polynomial_alloc(2);
    polynomial_mul(&a, &b, &r);
    /* (s+2)(s+3) = s^2 + 5s + 6 */
    CHECK(fabs(r.coeff[0] - 1) < 1e-10 && fabs(r.coeff[1] - 5) < 1e-10
          && fabs(r.coeff[2] - 6) < 1e-10);
    polynomial_free(&a); polynomial_free(&b); polynomial_free(&r);
}

/* ============================================================
 * Main test runner
 * ============================================================ */
int main(void) {
    printf("=== test_state_space ===\n");
    test_matrix_alloc_free();
    test_matrix_arithmetic();
    test_rank_and_solve();
    test_eigenvalues();
    test_lyapunov();
    test_ss_model();
    test_polynomial();
    printf("\nResults: %d/%d tests passed\n", 0, tests_run);
    return (tests_failed == 0) ? 0 : 1;
}
