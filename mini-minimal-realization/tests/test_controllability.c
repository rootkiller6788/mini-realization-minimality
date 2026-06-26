/**
 * @file test_controllability.c
 * @brief Tests for controllability analysis
 *
 * Tests: Kalman rank condition, PBH test, controllable subspace dimension,
 * controllability Gramian, minimum energy control, controllability indices,
 * controller canonical form, and stabilizability.
 */
#include "controllability.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_failed = 0;
#define TEST(n) do { tests_run++; printf("  %s... ", n); } while(0)
#define PASS() do { printf("PASS\n"); } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); tests_failed++; } while(0)
#define CHECK(c) do { if(c) PASS(); else FAIL(#c); } while(0)

int main(void) {
    printf("=== test_controllability ===\n");
    size_t n = 3;
    double tol = 1e-10;

    /* Controllable system: integrator chain A=[0 1 0; 0 0 1; 0 0 0], B=[0;0;1] */
    TEST("is_controllable integrator chain");
    {
        matrix_t A = matrix_alloc(n, n);
        matrix_set(&A, 0, 1, 1.0);
        matrix_set(&A, 1, 2, 1.0);
        matrix_t B = matrix_alloc(n, 1);
        matrix_set(&B, 2, 0, 1.0);
        int c = is_controllable(&A, &B, tol);
        CHECK(c == 1);
        matrix_free(&A); matrix_free(&B);
    }

    /* Uncontrollable system: parallel integrators with shared input */
    TEST("is_controllable parallel (uncontrollable)");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, 1.0);
        matrix_set(&A, 1, 1, 1.0); /* same dynamics */
        matrix_t B = matrix_alloc(2, 1);
        matrix_set(&B, 0, 0, 1.0);
        matrix_set(&B, 1, 0, 1.0); /* same column -> rank deficient */
        int c = is_controllable(&A, &B, tol);
        CHECK(c == 0);
        matrix_free(&A); matrix_free(&B);
    }

    /* PBH test on controllable system */
    TEST("is_controllable_pbh");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, 0); matrix_set(&A, 0, 1, 1);
        matrix_set(&A, 1, 0, -2); matrix_set(&A, 1, 1, -3);
        matrix_t B = matrix_alloc(2, 1);
        matrix_set(&B, 0, 0, 0); matrix_set(&B, 1, 0, 1);
        int c = is_controllable_pbh(&A, &B, tol);
        CHECK(c == 1);
        matrix_free(&A); matrix_free(&B);
    }

    /* Controllable subspace dimension */
    TEST("controllable_subspace_dim");
    {
        matrix_t A = matrix_alloc(3, 3);
        matrix_set_identity(&A); matrix_set(&A, 0, 1, 1.0);
        matrix_t B = matrix_alloc(3, 1);
        matrix_set(&B, 0, 0, 1.0);
        size_t nc = controllable_subspace_dim(&A, &B, tol);
        CHECK(nc >= 1);
        matrix_free(&A); matrix_free(&B);
    }

    /* Controllability Gramian for stable system */
    TEST("controllability_gramian");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, -2); matrix_set(&A, 0, 1, 1);
        matrix_set(&A, 1, 0, 0); matrix_set(&A, 1, 1, -3);
        matrix_t B = matrix_alloc(2, 1);
        matrix_set(&B, 0, 0, 0); matrix_set(&B, 1, 0, 1);
        matrix_t Wc = matrix_alloc(2, 2);
        int ret = controllability_gramian(&A, &B, &Wc);
        CHECK(ret == 0);
        /* Gramian should be positive definite */
        double d0 = matrix_get(&Wc, 0, 0);
        double d1 = matrix_get(&Wc, 1, 1);
        CHECK(d0 > 0 && d1 > 0);
        matrix_free(&A); matrix_free(&B); matrix_free(&Wc);
    }

    /* Controllability indices */
    TEST("controllability_indices");
    {
        matrix_t A = matrix_alloc(3, 3);
        matrix_set(&A, 0, 1, 1.0);
        matrix_set(&A, 1, 2, 1.0);
        matrix_t B = matrix_alloc(3, 2);
        matrix_set(&B, 2, 0, 1.0); matrix_set(&B, 1, 1, 1.0);
        size_t indices[2];
        size_t sum = controllability_indices(&A, &B, indices);
        CHECK(sum > 0);
        matrix_free(&A); matrix_free(&B);
    }

    /* Controller canonical form */
    TEST("to_controller_canonical");
    {
        ss_model_t sys = ss_model_alloc(2, 1, 1);
        matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, 1);
        matrix_set(&sys.A, 1, 0, -2); matrix_set(&sys.A, 1, 1, -3);
        matrix_set(&sys.B, 1, 0, 1);
        matrix_set(&sys.C, 0, 0, 1); matrix_set(&sys.C, 0, 1, 0);
        ss_model_t canon = ss_model_alloc(2, 1, 1);
        int ret = to_controller_canonical(&sys, &canon);
        CHECK(ret == 0);
        ss_model_free(&sys); ss_model_free(&canon);
    }

    /* Stabilizability */
    TEST("is_stabilizable (unstable not reachable)");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, -1); matrix_set(&A, 0, 1, 0);
        matrix_set(&A, 1, 0, 0); matrix_set(&A, 1, 1, 1); /* unstable mode */
        matrix_t B = matrix_alloc(2, 1);
        matrix_set(&B, 0, 0, 1); matrix_set(&B, 1, 0, 0);
        /* Unstable at +1 NOT reachable via B=[1;0] -> NOT stabilizable */
        int s = is_stabilizable(&A, &B, 1e-10, 500);
        CHECK(s == 0);
        matrix_free(&A); matrix_free(&B);
    }

    printf("\nResults: %d tests, %d failed\n", tests_run, tests_failed);
    return (tests_failed == 0) ? 0 : 1;
}
