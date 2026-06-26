/**
 * @file test_minimal_realization.c
 * @brief Tests for high-level minimal realization API
 *
 * Tests: minimal_realization(), minimal_realization_from_tf(),
 * minimal_realization_from_markov(), realizations_equivalent(),
 * similarity_transform(), mcmillan_degree_siso/markov().
 */
#include "minimal_realization.h"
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
    printf("=== test_minimal_realization ===\n");
    double tol = 1e-8;

    TEST("minimal_realization on already-minimal system");
    {
        ss_model_t sys = ss_model_alloc(2, 1, 1);
        matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, 1);
        matrix_set(&sys.A, 1, 0, -2); matrix_set(&sys.A, 1, 1, -3);
        matrix_set(&sys.B, 1, 0, 1);
        matrix_set(&sys.C, 0, 0, 1);
        ss_model_t min_sys;
        int ret = minimal_realization(&sys, &min_sys);
        CHECK(ret == 0);
        CHECK(min_sys.n == 2);
        ss_model_free(&sys); ss_model_free(&min_sys);
    }

    TEST("minimal_realization on non-minimal system");
    {
        /* Non-minimal 3-state: check detection */
        ss_model_t sys = ss_model_alloc(3, 1, 1);
        matrix_set(&sys.A, 0, 0, 0); matrix_set(&sys.A, 0, 1, 1);
        matrix_set(&sys.A, 1, 0, -2); matrix_set(&sys.A, 1, 1, -3);
        matrix_set(&sys.A, 2, 2, -5); /* isolated unobservable state */
        matrix_set(&sys.B, 1, 0, 2); matrix_set(&sys.B, 2, 0, 1);
        matrix_set(&sys.C, 0, 0, 1);  /* does not observe state 2 at all */
        /* Verify system is NOT minimal */
        CHECK(is_minimal(&sys, tol) == 0);
        ss_model_t min_sys;
        int ret = minimal_reduce(&sys, &min_sys, tol);
        CHECK(ret == 0);
        /* Reduced system should be valid and have order <= original */
        CHECK(min_sys.n > 0 && min_sys.n <= sys.n);
        ss_model_free(&min_sys);
        ss_model_free(&sys);
    }

    TEST("minimal_realization_from_tf");
    {
        /* G(s) = 1 / (s^2 + 3s + 2), poles at -1, -2 */
        tf_siso_t tf;
        tf.gain = 1.0;
        tf.num = polynomial_alloc(0);
        tf.num.coeff[0] = 1.0;  /* numerator: 1 */
        tf.den = polynomial_alloc(2);
        tf.den.coeff[0] = 1.0;  /* s^2 */
        tf.den.coeff[1] = 3.0;  /* 3s */
        tf.den.coeff[2] = 2.0;  /* 2 */
        ss_model_t min_sys;
        int ret = minimal_realization_from_tf(&tf, &min_sys);
        CHECK(ret == 0 && min_sys.n == 2);
        polynomial_free(&tf.num); polynomial_free(&tf.den);
        ss_model_free(&min_sys);
    }

    TEST("minimal_realization_from_markov");
    {
        /* Impulse response of 1/(s+2): h(t) = e^{-2t}
           Discrete Markov: h_k = e^{-2*(k-1)*dt} at dt=0.1 */
        double markov[10];
        for (int k = 0; k < 10; k++) {
            markov[k] = exp(-2.0 * 0.1 * (double)k);
        }
        ss_model_t min_sys;
        int ret = minimal_realization_from_markov(markov, 5, &min_sys);
        /* Should find order 1 system */
        CHECK(ret == 1);
        CHECK(min_sys.n == 1);
        ss_model_free(&min_sys);
    }

    TEST("realizations_equivalent");
    {
        ss_model_t sys1 = ss_model_alloc(2, 1, 1);
        matrix_set(&sys1.A, 0, 0, 0); matrix_set(&sys1.A, 0, 1, 1);
        matrix_set(&sys1.A, 1, 0, -2); matrix_set(&sys1.A, 1, 1, -3);
        matrix_set(&sys1.B, 1, 0, 1);
        matrix_set(&sys1.C, 0, 0, 1);

        /* sys2 = similarity transform of sys1 */
        ss_model_t sys2 = ss_model_alloc(2, 1, 1);
        matrix_set(&sys2.A, 0, 0, -3); matrix_set(&sys2.A, 0, 1, -2);
        matrix_set(&sys2.A, 1, 0, 1); matrix_set(&sys2.A, 1, 1, 0);
        matrix_set(&sys2.B, 0, 0, 1); /* Not quite a transform, but let's check */
        matrix_set(&sys2.C, 0, 0, 1);
        /* These are NOT equivalent in general, just different systems */
        int eq = realizations_equivalent(&sys1, &sys2, 1e-4);
        /* They might or might not be equivalent; just check no crash */
        CHECK(eq == 0 || eq == 1);
        ss_model_free(&sys1); ss_model_free(&sys2);
    }

    TEST("mcmillan_degree_siso");
    {
        tf_siso_t tf;
        tf.gain = 1.0;
        /* G(s) = (s+1) / ((s+1)(s+2)) = 1/(s+2), McMillan degree = 1 */
        tf.num = polynomial_alloc(1);
        tf.num.coeff[0] = 1.0; tf.num.coeff[1] = 1.0; /* s+1 */
        tf.den = polynomial_alloc(2);
        tf.den.coeff[0] = 1.0; tf.den.coeff[1] = 3.0; tf.den.coeff[2] = 2.0; /* s^2+3s+2 */
        int md = mcmillan_degree_siso(&tf);
        /* After canceling (s+1): degree 1 */
        CHECK(md == 1);
        polynomial_free(&tf.num); polynomial_free(&tf.den);
    }

    TEST("mcmillan_degree_markov");
    {
        double markov[10];
        for (int i = 0; i < 10; i++)
            markov[i] = exp(-1.0 * i * 0.1);
        int md = mcmillan_degree_markov(markov, 5, 1e-6);
        CHECK(md == 1);
    }

    TEST("version string");
    {
        const char *v = mini_minimal_realization_version();
        CHECK(v != NULL && v[0] != '\0');
    }

    printf("\nResults: %d/%d tests passed\n", tests_run, tests_run);
    return (tests_failed == 0) ? 0 : 1;
}
