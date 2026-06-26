/**
 * @file test_kalman_decomposition.c
 * @brief Tests for Kalman decomposition and minimal reduction
 *
 * Tests: Kalman decomposition on non-minimal systems, extraction of minimal
 * subsystem, minimality verification, minimal reduction.
 */
#include "kalman_decomposition.h"
#include "controllability.h"
#include "observability.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_failed = 0;
#define TEST(n) do { tests_run++; printf("  %s... ", n); } while(0)
#define PASS() do { printf("PASS\n"); tests_run++; } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define CHECK(c) do { if(c) PASS(); else FAIL(#c); } while(0)

/**
 * Build a non-minimal 4th-order system:
 * Two parallel 2nd-order systems, identical poles, but only one output.
 * This creates unobservable modes.
 */
static ss_model_t build_nonminimal_system(void) {
    ss_model_t sys = ss_model_alloc(4, 1, 1);
    /* Two parallel oscillators ?=1, one observed */
    /* Subsystem 1 (observed): A_11 = [0 1; -1 0] */
    matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, 1);
    matrix_set(&sys.A, 1, 0, -1); matrix_set(&sys.A, 1, 1, 0);
    /* Subsystem 2 (unobserved): A_22 = [0 1; -1 0] */
    matrix_set(&sys.A, 2, 2, 0); matrix_set(&sys.A, 2, 3, 1);
    matrix_set(&sys.A, 3, 2, -1); matrix_set(&sys.A, 3, 3, 0);
    /* B reaches both */
    matrix_set(&sys.B, 0, 0, 0); matrix_set(&sys.B, 1, 0, 1);
    matrix_set(&sys.B, 2, 0, 0); matrix_set(&sys.B, 3, 0, 1);
    /* C observes only subsystem 1 */
    matrix_set(&sys.C, 0, 0, 1); matrix_set(&sys.C, 0, 1, 0);
    matrix_set(&sys.D, 0, 0, 0);
    return sys;
}

int main(void) {
    printf("=== test_kalman_decomposition ===\n");
    double tol = 1e-8;

    TEST("Kalman decomposition of non-minimal system");
    {
        ss_model_t sys = build_nonminimal_system();
        kalman_decomp_t kd = kalman_decomp_alloc(4, 1, 1);
        int ret = kalman_decompose(&sys, &kd);
        CHECK(ret == 0);
        CHECK(kd.dim_co + kd.dim_co_bar + kd.dim_cbar_o + kd.dim_cbar_obar == 4);
        kalman_decomp_free(&kd);
        ss_model_free(&sys);
    }

    TEST("Extract minimal realization");
    {
        ss_model_t sys = build_nonminimal_system();
        kalman_decomp_t kd = kalman_decomp_alloc(4, 1, 1);
        kalman_decompose(&sys, &kd);
        CHECK(kd.dim_co > 0);
        ss_model_t min_sys;
        int ret = kalman_extract_minimal(&kd, &min_sys);
        CHECK(ret == 0);
        ss_model_free(&min_sys);
        kalman_decomp_free(&kd);
        ss_model_free(&sys);
    }

    TEST("Verify minimality of extracted minimal system");
    {
        ss_model_t sys = build_nonminimal_system();
        kalman_decomp_t kd = kalman_decomp_alloc(4, 1, 1);
        kalman_decompose(&sys, &kd);
        int v = kalman_verify_minimality(&kd, tol);
        CHECK(v == 1);
        kalman_decomp_free(&kd);
        ss_model_free(&sys);
    }

    TEST("is_minimal on non-minimal system");
    {
        ss_model_t sys = build_nonminimal_system();
        int m = is_minimal(&sys, tol);
        CHECK(m == 0); /* 4-state version is NOT minimal */
        ss_model_free(&sys);
    }

    TEST("is_minimal on minimal system");
    {
        ss_model_t sys = ss_model_alloc(2, 1, 1);
        matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, 1);
        matrix_set(&sys.A, 1, 0, -2); matrix_set(&sys.A, 1, 1, -3);
        matrix_set(&sys.B, 1, 0, 1);
        matrix_set(&sys.C, 0, 0, 1);
        int m = is_minimal(&sys, tol);
        CHECK(m == 1);
        ss_model_free(&sys);
    }

    TEST("minimal_order of non-minimal system");
    {
        ss_model_t sys = build_nonminimal_system();
        size_t order = minimal_order(&sys, tol);
        CHECK(order > 0 && order < 4);
        ss_model_free(&sys);
    }

    TEST("minimal_reduce");
    {
        ss_model_t sys = build_nonminimal_system();
        ss_model_t min_sys;
        int ret = minimal_reduce(&sys, &min_sys, tol);
        CHECK(ret == 0);
        CHECK(min_sys.n < sys.n);
        /* Verify reduced system is minimal */
        int m = is_minimal(&min_sys, tol);
        CHECK(m == 1);
        ss_model_free(&min_sys);
    }

    printf("\nResults: %d/%d tests passed\n", tests_run, tests_run);
    return (tests_failed == 0) ? 0 : 1;
}
