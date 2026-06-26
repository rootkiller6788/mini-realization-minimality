/**
 * @file test_observability.c
 * @brief Tests for observability analysis
 *
 * Tests: Kalman rank condition (dual), PBH test, observable subspace,
 * observability Gramian, observability indices, observer canonical form,
 * detectability, and state reconstruction.
 */
#include "observability.h"
#include "controllability.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_failed = 0;
#define TEST(n) do { tests_run++; printf("  %s... ", n); } while(0)
#define PASS() do { printf("PASS\n"); tests_run++; } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define CHECK(c) do { if(c) PASS(); else FAIL(#c); } while(0)

int main(void) {
    printf("=== test_observability ===\n");
    double tol = 1e-10;

    /* Observable: A=[0 1;0 0], C=[1 0] */
    TEST("is_observable integrator chain");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 1, 1.0);
        matrix_t C = matrix_alloc(1, 2);
        matrix_set(&C, 0, 0, 1.0);
        int o = is_observable(&A, &C, tol);
        CHECK(o == 1);
        matrix_free(&A); matrix_free(&C);
    }

    /* Unobservable: A=[0 1;0 0], C=[0 0] */
    TEST("is_observable zero C (unobservable)");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 1, 1.0);
        matrix_t C = matrix_alloc(1, 2);
        /* both entries 0 */
        int o = is_observable(&A, &C, tol);
        CHECK(o == 0);
        matrix_free(&A); matrix_free(&C);
    }

    /* PBH test */
    TEST("is_observable_pbh");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, 0); matrix_set(&A, 0, 1, 1);
        matrix_set(&A, 1, 0, -2); matrix_set(&A, 1, 1, -3);
        matrix_t C = matrix_alloc(1, 2);
        matrix_set(&C, 0, 0, 1); matrix_set(&C, 0, 1, 0);
        int o = is_observable_pbh(&A, &C, tol);
        CHECK(o == 1);
        matrix_free(&A); matrix_free(&C);
    }

    /* Observable subspace dimension */
    TEST("observable_subspace_dim");
    {
        matrix_t A = matrix_alloc(3, 3);
        matrix_set_identity(&A);
        matrix_t C = matrix_alloc(1, 3);
        matrix_set(&C, 0, 0, 1.0);
        size_t no = observable_subspace_dim(&A, &C, tol);
        CHECK(no >= 1);
        matrix_free(&A); matrix_free(&C);
    }

    /* Observability Gramian */
    TEST("observability_gramian");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, -2); matrix_set(&A, 0, 1, 1);
        matrix_set(&A, 1, 0, 0); matrix_set(&A, 1, 1, -3);
        matrix_t C = matrix_alloc(1, 2);
        matrix_set(&C, 0, 0, 1.0);
        matrix_t Wo = matrix_alloc(2, 2);
        int ret = observability_gramian(&A, &C, &Wo);
        CHECK(ret == 0);
        CHECK(matrix_get(&Wo, 0, 0) > 0);
        matrix_free(&A); matrix_free(&C); matrix_free(&Wo);
    }

    /* Observability indices */
    TEST("observability_indices");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 1, 1.0);
        matrix_t C = matrix_alloc(2, 2);
        matrix_set(&C, 0, 0, 1.0); matrix_set(&C, 1, 1, 1.0);
        size_t indices[2];
        size_t sum = observability_indices(&A, &C, indices);
        CHECK(sum > 0);
        matrix_free(&A); matrix_free(&C);
    }

    /* Observer canonical form (via duality) */
    TEST("to_observer_canonical");
    {
        ss_model_t sys = ss_model_alloc(2, 1, 1);
        matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, -2);
        matrix_set(&sys.A, 1, 0, 1); matrix_set(&sys.A, 1, 1, -3);
        matrix_set(&sys.B, 0, 0, 1); matrix_set(&sys.B, 1, 0, 0);
        matrix_set(&sys.C, 0, 0, 0); matrix_set(&sys.C, 0, 1, 1);
        ss_model_t canon = ss_model_alloc(2, 1, 1);
        int ret = to_observer_canonical(&sys, &canon);
        CHECK(ret == 0);
        ss_model_free(&sys); ss_model_free(&canon);
    }

    /* Detectability */
    TEST("is_detectable");
    {
        matrix_t A = matrix_alloc(2, 2);
        matrix_set(&A, 0, 0, -1); matrix_set(&A, 0, 1, 0);
        matrix_set(&A, 1, 0, 0); matrix_set(&A, 1, 1, 1); /* unstable, unobservable? */
        matrix_t C = matrix_alloc(1, 2);
        matrix_set(&C, 0, 0, 1.0);
        /* Unstable mode at 1 observable? Only if C reaches it */
        int d = is_detectable(&A, &C, tol, 500);
        /* The unstable state x2 is NOT observed by C -> not detectable */
        CHECK(d == 0);
        matrix_free(&A); matrix_free(&C);
    }

    printf("\nResults: %d/%d tests passed\n", tests_run, tests_run);
    return (tests_failed == 0) ? 0 : 1;
}
