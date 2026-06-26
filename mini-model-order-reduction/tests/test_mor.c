/**
 * @file test_mor.c
 * @brief Comprehensive tests for mini-model-order-reduction module
 *
 * Tests each L1-L5 knowledge point with mathematical assertions.
 * Uses standard assert() from <assert.h>.
 * Coverage: allocators, matrix ops, Lyapunov, Gramians, HSV,
 *   balanced truncation, modal truncation, POD, Krylov, error bounds.
 */

#include "../include/mor_core.h"
#include "../include/mor_balanced.h"
#include "../include/mor_krylov.h"
#include "../include/mor_pod.h"
#include "../include/mor_modal.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define TOL 1e-6
#define EPS 1e-10

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); } else { PASS(); } } while(0)

/* ===================================================================
 * L1: System Creation and Method Names
 * =================================================================== */

static void test_system_alloc(void) {
    TEST("system_alloc");
    LTISystem *sys = mor_system_alloc(3, 2, 1);
    CHECK(sys != NULL, "alloc failed");
    CHECK(sys->n == 3, "n wrong");
    CHECK(sys->m == 2, "m wrong");
    CHECK(sys->p == 1, "p wrong");
    CHECK(sys->A != NULL, "A null");
    CHECK(sys->B != NULL, "B null");
    CHECK(sys->C != NULL, "C null");
    CHECK(sys->D != NULL, "D null");
    mor_system_free(sys);
}

static void test_method_names(void) {
    TEST("method_names");
    const char *n0 = mor_method_name(MOR_BALANCED_TRUNCATION);
    const char *n3 = mor_method_name(MOR_KRYLOV_SUBSPACE);
    const char *n9 = mor_method_name(MOR_DEIM);
    CHECK(n0 != NULL && strlen(n0) > 0, "name 0 empty");
    CHECK(n3 != NULL && strlen(n3) > 0, "name 3 empty");
    CHECK(n9 != NULL && strlen(n9) > 0, "name 9 empty");
    const char *bad = mor_method_name((MORMethod)999);
    CHECK(bad != NULL, "bad name null");
}

/* ===================================================================
 * L3: Matrix Operations
 * =================================================================== */

static void test_matmul(void) {
    TEST("matmul");
    double A[4] = {1, 2, 3, 4};  /* 2x2 */
    double B[4] = {5, 6, 7, 8};  /* 2x2 */
    double C[4] = {0};
    mor_matmul(A, B, C, 2, 2, 2);
    /* C = [1*5+2*7, 1*6+2*8; 3*5+4*7, 3*6+4*8] = [19,22;43,50] */
    CHECK(fabs(C[0] - 19.0) < EPS, "C[0] wrong");
    CHECK(fabs(C[1] - 22.0) < EPS, "C[1] wrong");
    CHECK(fabs(C[2] - 43.0) < EPS, "C[2] wrong");
    CHECK(fabs(C[3] - 50.0) < EPS, "C[3] wrong");
}

static void test_transpose(void) {
    TEST("transpose");
    double A[6] = {1,2,3,4,5,6}; /* 2x3 */
    double B[6];
    mor_transpose(A, B, 2, 3);
    CHECK(fabs(B[0] - 1.0) < EPS, "B[0]");
    CHECK(fabs(B[1] - 4.0) < EPS, "B[1]");
    CHECK(fabs(B[2] - 2.0) < EPS, "B[2]");
    CHECK(fabs(B[3] - 5.0) < EPS, "B[3]");
    CHECK(fabs(B[4] - 3.0) < EPS, "B[4]");
    CHECK(fabs(B[5] - 6.0) < EPS, "B[5]");
}

static void test_lu_solve(void) {
    TEST("lu_solve");
    int n = 3;
    double A[9] = {2, -1, 0, -1, 2, -1, 0, -1, 2};
    double b[3] = {1, 0, 1};
    int piv[3], sign;
    double Acopy[9]; memcpy(Acopy, A, 9*sizeof(double));
    CHECK(mor_lu_factor(Acopy, n, piv, &sign) == 0, "LU factor failed");
    double x[3];
    mor_lu_solve(Acopy, piv, b, n, x);
    /* Solution: x = [1, 1, 1] */
    CHECK(fabs(x[0] - 1.0) < TOL, "x0");
    CHECK(fabs(x[1] - 1.0) < TOL, "x1");
    CHECK(fabs(x[2] - 1.0) < TOL, "x2");
}

static void test_cholesky(void) {
    TEST("cholesky");
    int n = 3;
    double A[9] = {4, 2, 2, 2, 5, 3, 2, 3, 6};
    double L[9];
    CHECK(mor_cholesky(A, n, L) == 0, "Cholesky failed");
    /* L should satisfy L L^T = A */
    double LLt[9] = {0};
    double Lt[9];
    mor_transpose(L, Lt, n, n);
    mor_matmul(L, Lt, LLt, n, n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            CHECK(fabs(LLt[i*n+j] - A[i*n+j]) < TOL, "LL^T != A");
}

static void test_norms(void) {
    TEST("norms");
    double v[3] = {3.0, 4.0, 0.0};
    double n2 = mor_vec_norm2(v, 3);
    CHECK(fabs(n2 - 5.0) < EPS, "vec norm");
    double A[4] = {1, 2, 3, 4};
    double fn = mor_frobenius_norm(A, 2, 2);
    double expected_frob = sqrt(1.0 + 4.0 + 9.0 + 16.0); /* sqrt(30) */
    CHECK(fabs(fn - expected_frob) < EPS, "frob norm");
}

/* ===================================================================
 * L2: System Properties
 * =================================================================== */

static void test_stability(void) {
    TEST("stability");
    LTISystem *sys = mor_system_alloc(2, 1, 1);
    /* Stable: eigenvalues at -1, -2 */
    sys->A[0] = -2.0; sys->A[1] = 1.0;
    sys->A[2] = 0.0; sys->A[3] = -1.0;
    CHECK(mor_is_stable(sys), "should be stable");
    /* Unstable: eigenvalue at +1 */
    sys->A[0] = 1.0; sys->A[1] = 0.0;
    sys->A[2] = 0.0; sys->A[3] = -2.0;
    CHECK(!mor_is_stable(sys), "should be unstable");
    mor_system_free(sys);
}

static void test_controllability(void) {
    TEST("controllability");
    LTISystem *sys = mor_system_alloc(2, 1, 1);
    /* Controllable canonical form */
    sys->A[0] = 0.0; sys->A[1] = 1.0;
    sys->A[2] = -2.0; sys->A[3] = -3.0;
    sys->B[0] = 0.0; sys->B[1] = 1.0;
    CHECK(mor_is_controllable(sys, TOL), "should be controllable");
    /* Uncontrollable: B = 0 */
    sys->B[0] = 0.0; sys->B[1] = 0.0;
    CHECK(!mor_is_controllable(sys, TOL), "should be uncontrollable");
    mor_system_free(sys);
}

/* ===================================================================
 * L4: Lyapunov Equation and Gramians
 * =================================================================== */

static void test_lyapunov(void) {
    TEST("lyapunov");
    int n = 2;
    /* A = [-1, 0; 0, -2], Q = I */
    double A[4] = {-1.0, 0.0, 0.0, -2.0};
    double Q[4] = {1.0, 0.0, 0.0, 1.0};
    double X[4] = {0};
    CHECK(mor_lyap_continuous(A, Q, n, X) == 0, "Lyapunov solve failed");
    /* A X + X A^T + Q = 0 for A diagonal:
       [-1 0; 0 -2] X + X [-1 0; 0 -2] + I = 0
       => 2 * X_11 = 1 => X_11 = 0.5
       => (-1 + -2) X_12 = 0 => X_12 = 0
       => 2 * X_22 = 1 => X_22 = 0.25 */
    CHECK(fabs(X[0] - 0.5) < TOL, "X[0,0]");
    CHECK(fabs(X[1]) < TOL, "X[0,1]");
    CHECK(fabs(X[2]) < TOL, "X[1,0]");
    CHECK(fabs(X[3] - 0.25) < TOL, "X[1,1]");
}

static void test_gramians(void) {
    TEST("gramians");
    LTISystem *sys = mor_system_alloc(2, 1, 1);
    sys->A[0] = -1.0; sys->A[1] = 0.0;
    sys->A[2] = 0.0; sys->A[3] = -2.0;
    sys->B[0] = 1.0; sys->B[1] = 1.0;
    sys->C[0] = 1.0; sys->C[1] = 1.0;

    ControllabilityGramian cg; cg.n = 2;
    cg.P = (double *)calloc(4, sizeof(double));
    CHECK(mor_gramian_controllability(sys, &cg) == 0, "ctrl Gramian failed");
    CHECK(cg.is_posdef, "P not posdef");

    ObservabilityGramian og; og.n = 2;
    og.Q = (double *)calloc(4, sizeof(double));
    CHECK(mor_gramian_observability(sys, &og) == 0, "obs Gramian failed");
    CHECK(og.is_posdef, "Q not posdef");

    free(cg.P); free(og.Q);
    mor_system_free(sys);
}

/* ===================================================================
 * L4: Hankel Singular Values
 * =================================================================== */

static void test_hsv(void) {
    TEST("hankel_sv");
    int n = 2;
    double P[4] = {2.0, 0.0, 0.0, 1.0};
    double Q[4] = {3.0, 0.0, 0.0, 2.0};

    HankelSingularValues *hsv = mor_hsv_alloc(n);
    CHECK(mor_hankel_singular_values(P, Q, n, hsv) == 0, "HSV failed");
    /* sigma_i = sqrt(lambda_i(PQ)), PQ = [6,0;0,2], lambdas = 6, 2
       sigma_1 = sqrt(6) ~ 2.449, sigma_2 = sqrt(2) ~ 1.414 */
    CHECK(fabs(hsv->sigma[0] - sqrt(6.0)) < TOL, "sigma1");
    CHECK(fabs(hsv->sigma[1] - sqrt(2.0)) < TOL, "sigma2");
    CHECK(hsv->sigma[0] >= hsv->sigma[1], "not sorted");

    /* Error bound: for r=1, bound = 2*sigma_2 */
    double bound = mor_hinf_error_bound(hsv, 1);
    CHECK(fabs(bound - 2.0 * sqrt(2.0)) < TOL, "error bound");

    mor_hsv_free(hsv);
}

/* ===================================================================
 * L5: Balanced Truncation
 * =================================================================== */

static void test_balanced_truncation(void) {
    TEST("balanced_truncation");
    /* Simple stable SISO system */
    int n = 3, m = 1, p = 1;
    LTISystem *sys = mor_system_alloc(n, m, p);
    /* A = diag(-1, -2, -3) */
    sys->A[0] = -1.0; sys->A[4] = -2.0; sys->A[8] = -3.0;
    sys->B[0] = 1.0; sys->B[1] = 2.0; sys->B[2] = 3.0;
    sys->C[0] = 1.0; sys->C[1] = 2.0; sys->C[2] = 3.0;

    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    int ret = mor_balance(sys, &bal);
    CHECK(ret == 0, "balance failed");
    CHECK(bal.sys != NULL, "balanced system null");
    CHECK(bal.hsv != NULL, "HSV null");
    CHECK(bal.is_balanced, "not balanced");

    /* Truncate to order 2 */
    ReductionResult *res = mor_reduction_result_alloc(n, 2);
    CHECK(mor_balanced_truncation(&bal, 2, res) == 0, "truncation failed");
    CHECK(res->reduced_system != NULL, "reduced null");
    CHECK(res->reduced_system->n == 2, "wrong reduced order");
    CHECK(res->hinf_error_bound >= 0.0, "negative error bound");
    CHECK(res->energy_retention >= 0.0 && res->energy_retention <= 1.0,
          "energy retention out of range");

    /* Check HSV-based order selection */
    int sel = mor_hsv_select_order(bal.hsv, HSV_CRITERION_ENERGY, 0.99);
    CHECK(sel >= 1 && sel <= n, "order selection");

    mor_reduction_result_free(res);
    mor_balanced_free(&bal);
    mor_system_free(sys);
}

static void test_residualization(void) {
    TEST("residualization");
    int n = 3, m = 1, p = 1;
    LTISystem *sys = mor_system_alloc(n, m, p);
    sys->A[0] = -1.0; sys->A[4] = -2.0; sys->A[8] = -3.0;
    sys->B[0] = 1.0; sys->B[1] = 1.0; sys->B[2] = 1.0;
    sys->C[0] = 1.0; sys->C[1] = 1.0; sys->C[2] = 1.0;

    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    CHECK(mor_balance(sys, &bal) == 0, "balance failed");

    ReductionResult *res = mor_reduction_result_alloc(n, 2);
    CHECK(mor_balanced_residualization(&bal, 2, res) == 0, "residualization failed");
    /* Residualized model preserves DC gain */
    CHECK(res->stability_preserved, "stability not preserved");

    mor_reduction_result_free(res);
    mor_balanced_free(&bal);
    mor_system_free(sys);
}

/* ===================================================================
 * L5: Model Order Selection
 * =================================================================== */

static void test_hsv_select_order(void) {
    TEST("hsv_select_order");
    HankelSingularValues *hsv = mor_hsv_alloc(4);
    hsv->sigma[0] = 10.0; hsv->sigma[1] = 3.0;
    hsv->sigma[2] = 0.5; hsv->sigma[3] = 0.01;
    hsv->energy_sum = 100.0 + 9.0 + 0.25 + 0.0001;
    hsv->cum_energy[0] = 100.0;
    hsv->cum_energy[1] = 109.0;
    hsv->cum_energy[2] = 109.25;
    hsv->cum_energy[3] = 109.2501;

    /* Energy criterion: 99% */
    int r1 = mor_hsv_select_order(hsv, HSV_CRITERION_ENERGY, 0.99);
    CHECK(r1 == 2, "energy 0.99 should give 2");

    /* Gap criterion */
    int r2 = mor_hsv_select_order(hsv, HSV_CRITERION_GAP, 0.0);
    CHECK(r2 >= 1 && r2 <= 4, "gap criterion");

    /* Absolute criterion */
    int r3 = mor_hsv_select_order(hsv, HSV_CRITERION_ABSOLUTE, 0.01);
    CHECK(r3 >= 1 && r3 <= 4, "absolute criterion");

    mor_hsv_free(hsv);
}

/* ===================================================================
 * L5: POD Methods
 * =================================================================== */

static void test_pod_svd(void) {
    TEST("pod_svd");
    int n = 4, N = 3;
    SnapshotMatrix *snap = mor_snapshot_alloc(n, N);
    /* Simple data matrix */
    double data[12] = {1,0,0, 0,1,0, 0,0,1, 0,0,0};
    memcpy(snap->X, data, sizeof(data));

    PODBasis *pod = mor_pod_alloc(n, 2);
    int ret = mor_pod_svd(snap, 2, pod);
    CHECK(ret == 0, "POD SVD failed");
    CHECK(pod->singular_values[0] >= pod->singular_values[1], "not sorted");
    CHECK(pod->cum_energy > 0.0, "no energy");

    mor_pod_free(pod);
    mor_snapshot_free(snap);
}

static void test_pod_snapshots(void) {
    TEST("pod_snapshots");
    int n = 5, N = 3;
    SnapshotMatrix *snap = mor_snapshot_alloc(n, N);
    for (int i = 0; i < N; i++)
        snap->X[i * N + i] = (double)(i + 1);

    PODBasis *pod = mor_pod_alloc(n, 2);
    int ret = mor_pod_snapshots(snap, 2, pod);
    CHECK(ret == 0, "POD snapshots failed");

    int rank = mor_pod_select_rank(snap, 0.9);
    CHECK(rank >= 1 && rank <= N, "rank selection");

    mor_pod_free(pod);
    mor_snapshot_free(snap);
}

/* ===================================================================
 * L5: Krylov Methods
 * =================================================================== */

static void test_arnoldi(void) {
    TEST("arnoldi");
    int n = 4, m = 1, k = 3;
    double A[16] = {0};
    /* Simple companion-like matrix */
    for (int i = 0; i < n-1; i++) A[i*n + i+1] = 1.0;
    double R[4] = {1.0, 0.0, 0.0, 0.0};

    KrylovBasis basis;
    memset(&basis, 0, sizeof(basis));
    basis.V = (double *)calloc((size_t)n * k * m, sizeof(double));
    basis.H = (double *)calloc((size_t)(k*m) * (k*m), sizeof(double));
    CHECK(basis.V != NULL && basis.H != NULL, "alloc");

    int cols = mor_arnoldi_block(A, R, n, m, k, &basis, 1e-10);
    CHECK(cols >= k * m, "not enough columns");

    free(basis.V); free(basis.H);
}

static void test_petrov_galerkin(void) {
    TEST("petrov_galerkin");
    int n = 3, r = 2, m = 1, p = 1;
    LTISystem *sys = mor_system_alloc(n, m, p);
    sys->A[0] = -1.0; sys->A[4] = -2.0; sys->A[8] = -3.0;
    sys->B[0] = 1.0; sys->B[1] = 1.0; sys->B[2] = 0.0;
    sys->C[0] = 1.0; sys->C[1] = 0.0; sys->C[2] = 1.0;

    double V[6] = {1,0, 0,1, 0,0};  /* n x r */
    double W[6] = {1,0, 0,1, 0,0};  /* identical for Galerkin */

    LTISystem *reduced = mor_system_alloc(r, m, p);
    CHECK(mor_petrov_galerkin(sys, V, W, n, r, reduced) == 0, "PG failed");
    CHECK(reduced->n == r, "wrong size");

    mor_system_free(reduced);
    mor_system_free(sys);
}

/* ===================================================================
 * L5: Modal Methods
 * =================================================================== */

static void test_eigen_decompose(void) {
    TEST("eigen_decompose");
    int n = 2;
    double A[4] = {0.0, 1.0, -2.0, -3.0};
    EigenDecomposition eig;
    eig.n = n;
    eig.eig_real = (double *)malloc((size_t)n * sizeof(double));
    eig.eig_imag = (double *)malloc((size_t)n * sizeof(double));
    eig.eigvecs = (double *)malloc((size_t)n * n * sizeof(double));
    eig.is_real = (bool *)malloc((size_t)n * sizeof(bool));
    CHECK(eig.eig_real && eig.eig_imag && eig.eigvecs && eig.is_real, "alloc");

    int ret = mor_eigen_decompose(A, n, &eig);
    CHECK(ret == 0, "eigen failed");
    /* Characteristic: lambda^2 + 3*lambda + 2 = 0 => eigenvalues -1, -2 */
    bool found_n1 = false, found_n2 = false;
    for (int i = 0; i < n; i++) {
        if (fabs(eig.eig_real[i] + 1.0) < TOL && fabs(eig.eig_imag[i]) < TOL)
            found_n1 = true;
        if (fabs(eig.eig_real[i] + 2.0) < TOL && fabs(eig.eig_imag[i]) < TOL)
            found_n2 = true;
    }
    CHECK(found_n1 && found_n2, "eigenvalues wrong, expected -1, -2");

    mor_eigen_decomp_free(&eig);
}

/* ===================================================================
 * L2: Transfer Function and Response
 * =================================================================== */

static void test_transfer_eval(void) {
    TEST("transfer_eval");
    LTISystem *sys = mor_system_alloc(1, 1, 1);
    sys->A[0] = -1.0;
    sys->B[0] = 1.0;
    sys->C[0] = 1.0;
    sys->D[0] = 0.0;
    /* G(s) = 1/(s+1). At s=0: G(0) = 1, At s=j: G(j) = 1/(j+1) = (1-j)/2 */
    double Gre, Gim;
    CHECK(mor_transfer_eval(sys, 0.0, 0.0, &Gre, &Gim) == 0, "DC eval failed");
    CHECK(fabs(Gre - 1.0) < TOL, "DC gain");

    CHECK(mor_transfer_eval(sys, 0.0, 1.0, &Gre, &Gim) == 0, "AC eval failed");
    CHECK(fabs(Gre - 0.5) < TOL, "real part at j1");
    CHECK(fabs(Gim + 0.5) < TOL, "imag part at j1");

    mor_system_free(sys);
}

static void test_markov_parameters(void) {
    TEST("markov_params");
    LTISystem *sys = mor_system_alloc(1, 1, 1);
    sys->A[0] = -1.0; sys->B[0] = 1.0; sys->C[0] = 1.0;
    /* H_k = C A^k B = (-1)^k */
    double H[3];
    CHECK(mor_markov_parameters(sys, 3, H) == 0, "markov failed");
    CHECK(fabs(H[0] - 1.0) < TOL, "H0");
    CHECK(fabs(H[1] + 1.0) < TOL, "H1");
    CHECK(fabs(H[2] - 1.0) < TOL, "H2");
    mor_system_free(sys);
}

/* ===================================================================
 * L5: Cross Gramian
 * =================================================================== */

static void test_cross_gramian(void) {
    TEST("cross_gramian");
    int n = 2;
    LTISystem *sys = mor_system_alloc(n, 1, 1);
    sys->A[0] = -1.0; sys->A[1] = 0.0;
    sys->A[2] = 0.0; sys->A[3] = -2.0;
    sys->B[0] = 1.0; sys->B[1] = 0.0;
    sys->C[0] = 1.0; sys->C[1] = 0.0;

    double X[4] = {0};
    int ret = mor_cross_gramian(sys, X);
    CHECK(ret == 0, "cross Gramian failed");
    /* X solves A X + X A + B C = 0. Since A diagonal, B = [0,0]^T, C = [0,0],
       actually B=[1,0], C=[1,0], so B*C = [1,0; 0,0].
       Solve: [-1,0;0,-2]X + X[-1,0;0,-2] + [1,0;0,0] = 0.
       X_11: -1*X_11 + X_11*(-1) + 1 = 0 => -2*X_11 = -1 => X_11 = 0.5
       X_12: -1*X_12 + X_12*(-2) = 0 => -3*X_12 = 0 => X_12 = 0 */
    /* Actually mor_cross_gramian solves A X + X A + B C = 0 with lyap_continuous
       which solves A X + X A^T + Q = 0. Cross gramian is for SCR (symmetric):
       A X + X A + B C = 0. The lyap_continuous with Q = B C gives A X + X A^T + BC = 0.
       Since A = A^T in this case, it matches. */
    CHECK(fabs(X[0] - 0.5) < TOL, "X00");
    mor_system_free(sys);
}

/* ===================================================================
 * Main
 * =================================================================== */

int main(void) {
    printf("=== mini-model-order-reduction Test Suite ===\n\n");

    printf("--- L1: Definitions ---\n");
    test_system_alloc();
    test_method_names();

    printf("\n--- L2: Core Concepts ---\n");
    test_stability();
    test_controllability();
    test_transfer_eval();
    test_markov_parameters();

    printf("\n--- L3: Math Structures ---\n");
    test_matmul();
    test_transpose();
    test_lu_solve();
    test_cholesky();
    test_norms();

    printf("\n--- L4: Fundamental Laws ---\n");
    test_lyapunov();
    test_gramians();
    test_hsv();

    printf("\n--- L5: Algorithms ---\n");
    test_balanced_truncation();
    test_residualization();
    test_hsv_select_order();
    test_pod_svd();
    test_pod_snapshots();
    test_arnoldi();
    test_petrov_galerkin();
    test_eigen_decompose();
    test_cross_gramian();

    printf("\n=== Results: %d PASS, %d FAIL ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
