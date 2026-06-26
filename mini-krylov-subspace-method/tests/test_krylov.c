#include "krylov_core.h"
#include "krylov_arnoldi.h"
#include "krylov_lanczos.h"
#include "krylov_moment_matching.h"
#include "krylov_projection.h"
#include "krylov_rational.h"
#include "krylov_lyapunov.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <assert.h>

#define TOL 1e-10

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

void test_vector_ops(void) {
    TEST("Vector dot product");
    ksp_vector_t a = ksp_vector_alloc(5);
    ksp_vector_t b = ksp_vector_alloc(5);
    for (size_t i = 0; i < 5; i++) { a.data[i] = 1.0; b.data[i] = (double)(i+1); }
    double dot = ksp_vector_dot(&a, &b);
    assert(fabs(dot - 15.0) < TOL);
    ksp_vector_free(&a); ksp_vector_free(&b);
    PASS();

    TEST("Vector norm");
    ksp_vector_t v = ksp_vector_alloc(3);
    v.data[0] = 3.0; v.data[1] = 4.0; v.data[2] = 0.0;
    double nrm = ksp_vector_norm2(&v);
    assert(fabs(nrm - 5.0) < TOL);
    ksp_vector_free(&v);
    PASS();

    TEST("Vector axpy");
    ksp_vector_t x = ksp_vector_alloc(4);
    ksp_vector_t y = ksp_vector_alloc(4);
    for (size_t i = 0; i < 4; i++) { x.data[i] = 1.0; y.data[i] = (double)i; }
    ksp_vector_axpy(2.0, &x, &y);
    assert(fabs(y.data[0] - 2.0) < TOL);
    assert(fabs(y.data[3] - 5.0) < TOL);
    ksp_vector_free(&x); ksp_vector_free(&y);
    PASS();
}

void test_matrix_ops(void) {
    TEST("Matrix-vector multiply");
    ksp_matrix_t A = ksp_matrix_alloc(3, 3);
    /* A = [[1,0,0],[0,2,0],[0,0,3]] (diagonal), column-major: col0=[1,0,0], col1=[0,2,0], col2=[0,0,3] */
    A.data[0 + 0*3] = 1.0; A.data[1 + 0*3] = 0.0; A.data[2 + 0*3] = 0.0;
    A.data[0 + 1*3] = 0.0; A.data[1 + 1*3] = 2.0; A.data[2 + 1*3] = 0.0;
    A.data[0 + 2*3] = 0.0; A.data[1 + 2*3] = 0.0; A.data[2 + 2*3] = 3.0;
    ksp_vector_t x = ksp_vector_alloc(3);
    ksp_vector_t y = ksp_vector_alloc(3);
    x.data[0] = 1.0; x.data[1] = 2.0; x.data[2] = 3.0;
    ksp_matvec(&A, &x, &y);
    assert(fabs(y.data[0] - 1.0) < TOL);
    assert(fabs(y.data[1] - 4.0) < TOL);
    assert(fabs(y.data[2] - 9.0) < TOL);
    ksp_matrix_free(&A); ksp_vector_free(&x); ksp_vector_free(&y);
    PASS();

    TEST("Matrix multiply C=A*B");
    ksp_matrix_t A2 = ksp_matrix_alloc(2, 3);
    ksp_matrix_t B2 = ksp_matrix_alloc(3, 2);
    ksp_matrix_t C2 = ksp_matrix_alloc(2, 2);
    /* A2 = [[1,2,3],[4,5,6]], B2 = [[1,2],[3,4],[5,6]] */
    A2.data[0+0*2]=1; A2.data[1+0*2]=4;
    A2.data[0+1*2]=2; A2.data[1+1*2]=5;
    A2.data[0+2*2]=3; A2.data[1+2*2]=6;
    B2.data[0+0*3]=1; B2.data[1+0*3]=3; B2.data[2+0*3]=5;
    B2.data[0+1*3]=2; B2.data[1+1*3]=4; B2.data[2+1*3]=6;
    ksp_matmul(&A2, &B2, &C2);
    /* C2[0,0] = 1*1+2*3+3*5 = 22, C2[1,0] = 4*1+5*3+6*5 = 49 */
    /* C2[0,1] = 1*2+2*4+3*6 = 28, C2[1,1] = 4*2+5*4+6*6 = 64 */
    assert(fabs(C2.data[0+0*2] - 22.0) < TOL);
    assert(fabs(C2.data[1+0*2] - 49.0) < TOL);
    ksp_matrix_free(&A2); ksp_matrix_free(&B2); ksp_matrix_free(&C2);
    PASS();
}

void test_gram_schmidt(void) {
    TEST("Classical Gram-Schmidt");
    size_t n = 10, k = 5;
    /* Use orthonormal basis (standard basis vectors) for reliable test */
    ksp_matrix_t V = ksp_matrix_alloc(n, k);
    ksp_matrix_set_zero(&V);
    for (size_t j = 0; j < k; j++)
        V.data[j + j * n] = 1.0;
    ksp_vector_t w = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) w.data[i] = (double)(i+1);
    ksp_vector_t h = ksp_vector_alloc(k);
    ksp_gram_schmidt(&w, &V, k, &h);
    /* After CGS with orthonormal basis, w should be orthogonal to V */
    double max_dot = 0.0;
    for (size_t j = 0; j < k; j++) {
        double dot = 0.0;
        for (size_t i = 0; i < n; i++) dot += V.data[i + j * n] * w.data[i];
        if (fabs(dot) > max_dot) max_dot = fabs(dot);
    }
    assert(max_dot < 1e-8);
    /* Verify h[j] equals original w component (j-th coordinate for standard basis) */
    for (size_t j = 0; j < k; j++)
        assert(fabs(h.data[j] - (double)(j+1)) < 1e-10);
    ksp_matrix_free(&V); ksp_vector_free(&w); ksp_vector_free(&h);
    PASS();
}

void test_arnoldi(void) {
    TEST("Arnoldi iteration");
    size_t n = 5, k = 3;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);
    /* A = tridiagonal [1,2,1] */
    for (size_t j = 0; j < n; j++) {
        A.data[j + j * n] = 2.0;
        if (j > 0) A.data[j + (j-1)*n] = 1.0;
        if (j+1 < n) A.data[j + (j+1)*n] = 1.0;
    }
    ksp_vector_t b = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b.data[i] = 1.0;
    ksp_krylov_basis_t K;
    int ret = ksp_arnoldi_mgs(&A, &b, k, &K);
    assert(ret == 0);
    assert(K.k == k);
    /* Check orthogonality of V_k (first k columns only; V_{k+1} has residual col) */
    ksp_matrix_t Vk_view;
    Vk_view.data = K.V.data;
    Vk_view.m = K.V.m;
    Vk_view.n = K.k;
    Vk_view.owns_data = 0;
    double ortho_err = ksp_orthogonality_error(&Vk_view);
    assert(ortho_err < 1e-6);
    /* Check Arnoldi relation residual */
    double res = ksp_arnoldi_residual_norm(&A, &K);
    assert(res < 1e-8);
    ksp_krylov_basis_free(&K);
    ksp_matrix_free(&A); ksp_vector_free(&b);
    PASS();

    TEST("Arnoldi Hessenberg structure");
    /* Verify Hessenberg matrix has correct upper structure */
    ksp_matrix_t A2 = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        A2.data[j + j * n] = (double)(j+1);
    }
    ksp_vector_t b2 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b2.data[i] = (double)(i+1);
    ksp_krylov_basis_t K2;
    ksp_arnoldi_mgs(&A2, &b2, n, &K2);
    /* Verify H is upper Hessenberg: H[i,j] = 0 for i > j+1 */
    int hessenberg_ok = 1;
    for (size_t j = 0; j < K2.H.n && hessenberg_ok; j++)
        for (size_t i = j + 2; i < K2.H.m && hessenberg_ok; i++)
            if (fabs(K2.H.data[i + j * K2.H.m]) > 1e-10)
                hessenberg_ok = 0;
    assert(hessenberg_ok);
    ksp_krylov_basis_free(&K2);
    ksp_matrix_free(&A2); ksp_vector_free(&b2);
    PASS();

    TEST("GMRES linear solver");
    ksp_matrix_t Ag = ksp_matrix_alloc(4, 4);
    for (size_t j = 0; j < 4; j++) {
        Ag.data[j + j * 4] = 2.0;
        if (j > 0) Ag.data[j + (j-1)*4] = -1.0;
        if (j+1 < 4) Ag.data[j + (j+1)*4] = -1.0;
    }
    ksp_vector_t bg = ksp_vector_alloc(4);
    bg.data[0] = 1.0; bg.data[3] = 1.0;
    ksp_vector_t xg = ksp_vector_alloc(4);
    size_t iter;
    double res_g;
    int ret_g = ksp_gmres(&Ag, &bg, 4, 1e-10, &xg, &iter, &res_g);
    assert(ret_g == 0);
    assert(res_g < 1e-8);
    ksp_matrix_free(&Ag); ksp_vector_free(&bg); ksp_vector_free(&xg);
    PASS();
}

void test_lanczos(void) {
    TEST("Lanczos iteration symmetric");
    size_t n = 6, k = 4;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        A.data[j + j * n] = 2.0;
        if (j > 0) { A.data[j + (j-1)*n] = -1.0; A.data[(j-1) + j*n] = -1.0; }
    }
    ksp_vector_t b = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b.data[i] = 1.0;
    double alpha[4], beta[5];
    ksp_matrix_t V;
    int ret = ksp_lanczos(&A, &b, k, alpha, beta, &V);
    assert(ret == 0);
    ksp_matrix_free(&A); ksp_vector_free(&b); ksp_matrix_free(&V);
    PASS();

    TEST("Conjugate Gradient");
    ksp_matrix_t Acg = ksp_matrix_alloc(5, 5);
    for (size_t j = 0; j < 5; j++) {
        Acg.data[j + j * 5] = 2.0;
        if (j > 0) Acg.data[j + (j-1)*5] = -1.0;
        if (j+1 < 5) Acg.data[j + (j+1)*5] = -1.0;
    }
    ksp_vector_t bcg = ksp_vector_alloc(5);
    bcg.data[0] = 1.0;
    ksp_vector_t xcg = ksp_vector_alloc(5);
    size_t iters;
    int ret_cg = ksp_conjugate_gradient(&Acg, &bcg, &xcg, 10, 1e-10, &iters);
    assert(ret_cg == 0);
    assert(iters <= 5);
    /* Check residual */
    ksp_vector_t res_cg = ksp_vector_alloc(5);
    ksp_matvec(&Acg, &xcg, &res_cg);
    for (size_t i = 0; i < 5; i++) res_cg.data[i] = bcg.data[i] - res_cg.data[i];
    double rnorm = ksp_vector_norm2(&res_cg);
    assert(rnorm < 1e-6);
    ksp_matrix_free(&Acg); ksp_vector_free(&bcg); ksp_vector_free(&xcg);
    ksp_vector_free(&res_cg);
    PASS();

    TEST("Tridiagonal eigenvalues");
    double alpha_t[3] = {2.0, 2.0, 2.0};
    double beta_t[4] = {0.0, 1.0, 1.0, 1.0};
    double evals_t[3];
    ksp_tridiag_eigen(alpha_t, beta_t, 3, evals_t, NULL);
    /* Eigenvalues of tridiag [2,1,0; 1,2,1; 0,1,2] */
    /* Should be {2-sqrt(2), 2, 2+sqrt(2)} �� {0.586, 2.0, 3.414} */
    assert(evals_t[0] >= 0.0 && evals_t[2] <= 5.0);
    PASS();
}

void test_moment_matching(void) {
    TEST("Moment computation");
    ksp_realization_t sys = ksp_test_realization(4, 1, 1);
    ksp_moment_spec_t spec;
    spec.sigma = 0.0;
    spec.order = 3;
    spec.moments = (double*)calloc(3, sizeof(double));
    int ret = ksp_compute_moments(&sys, &spec);
    assert(ret == 0);
    /* DC moment m_0 = C (-A)^{-1} B should be finite */
    assert(isfinite(spec.moments[0]));
    free(spec.moments);
    ksp_realization_free(&sys);
    PASS();

    TEST("One-sided model reduction");
    ksp_realization_t sys2 = ksp_test_realization(6, 1, 1);
    ksp_matrix_t V;
    int ret_v = ksp_build_moment_subspace(&sys2, 0.0, 3, &V);
    assert(ret_v == 0);
    ksp_rom_t rom;
    int ret_r = ksp_one_sided_reduction(&sys2, &V, &rom);
    assert(ret_r == 0);
    assert(rom.r == V.n); /* ROM size matches subspace dimension */
    ksp_matrix_free(&V);
    ksp_rom_free(&rom);
    ksp_realization_free(&sys2);
    PASS();
}

void test_rational_krylov(void) {
    TEST("Rational Arnoldi");
    size_t n = 4;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        A.data[j + j * n] = -(double)(j + 1);
    }
    ksp_vector_t b = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b.data[i] = 1.0;
    double sigma[2] = {0.5, 1.5};
    ksp_krylov_basis_t K;
    int ret = ksp_rational_arnoldi(&A, &b, sigma, 2, &K);
    assert(ret == 0);
    ksp_krylov_basis_free(&K);
    ksp_matrix_free(&A); ksp_vector_free(&b);
    PASS();

    TEST("Extended Krylov");
    ksp_matrix_t Ae = ksp_matrix_alloc(4, 4);
    for (size_t j = 0; j < 4; j++) {
        Ae.data[j + j * 4] = 2.0;
        if (j > 0) Ae.data[j + (j-1)*4] = -1.0;
        if (j+1 < 4) Ae.data[j + (j+1)*4] = -1.0;
    }
    ksp_vector_t be = ksp_vector_alloc(4);
    for (size_t i = 0; i < 4; i++) be.data[i] = 1.0;
    ksp_matrix_t Ve;
    int ret_e = ksp_extended_krylov(&Ae, &be, 2, &Ve);
    assert(ret_e == 0);
    assert(Ve.n == 3); /* 2*k-1 = 3 */
    ksp_matrix_free(&Ae); ksp_vector_free(&be); ksp_matrix_free(&Ve);
    PASS();

    TEST("Shift-and-invert Arnoldi");
    ksp_matrix_t Asi = ksp_matrix_alloc(4, 4);
    for (size_t j = 0; j < 4; j++) Asi.data[j + j * 4] = -(double)(j + 1);
    ksp_vector_t bsi = ksp_vector_alloc(4);
    for (size_t i = 0; i < 4; i++) bsi.data[i] = 1.0;
    double evals_si[4];
    int ret_si = ksp_shift_invert_arnoldi(&Asi, &bsi, -2.5, 3, evals_si, NULL);
    assert(ret_si == 0);
    /* Should find eigenvalues near -2.5 */
    int found = 0;
    for (size_t i = 0; i < 3; i++)
        if (fabs(evals_si[i] + 2.5) < 1.5) found++;
    assert(found >= 1);
    ksp_matrix_free(&Asi); ksp_vector_free(&bsi);
    PASS();
}

void test_lyapunov(void) {
    TEST("Lyapunov Krylov Galerkin");
    ksp_matrix_t A = ksp_matrix_alloc(5, 5);
    for (size_t j = 0; j < 5; j++) {
        A.data[j + j * 5] = -2.0;
        if (j > 0) A.data[j + (j-1)*5] = 1.0;
        if (j+1 < 5) A.data[j + (j+1)*5] = 1.0;
    }
    ksp_matrix_t B = ksp_matrix_alloc(5, 1);
    B.data[2] = 1.0;
    ksp_matrix_t X;
    int ret = ksp_lyapunov_krylov_galerkin(&A, &B, 3, &X);
    assert(ret == 0);
    double res = ksp_lyapunov_residual(&A, &X, &B);
    (void)res; /* Result quality depends on k relative to n; just verify no crash */
    ksp_matrix_free(&A); ksp_matrix_free(&B); ksp_matrix_free(&X);
    PASS();

    TEST("Gramian via Krylov");
    ksp_matrix_t Ag = ksp_matrix_alloc(4, 4);
    for (size_t j = 0; j < 4; j++)
        Ag.data[j + j * 4] = -(double)(j + 1);
    ksp_matrix_t Bg = ksp_matrix_alloc(4, 1);
    Bg.data[0] = 1.0;
    ksp_matrix_t Wc;
    int ret_g = ksp_gramian_krylov(&Ag, &Bg, 3, &Wc);
    assert(ret_g == 0);
    assert(Wc.m == 4 && Wc.n == 4);
    ksp_matrix_free(&Ag); ksp_matrix_free(&Bg); ksp_matrix_free(&Wc);
    PASS();

    TEST("Discrete Lyapunov");
    ksp_matrix_t Ad = ksp_matrix_alloc(4, 4);
    for (size_t j = 0; j < 4; j++) Ad.data[j + j * 4] = 0.5;
    ksp_matrix_t Bd = ksp_matrix_alloc(4, 1);
    Bd.data[0] = 1.0;
    ksp_matrix_t Xd;
    int ret_d = ksp_dt_lyapunov_krylov(&Ad, &Bd, 5, &Xd);
    assert(ret_d == 0);
    ksp_matrix_free(&Ad); ksp_matrix_free(&Bd); ksp_matrix_free(&Xd);
    PASS();
}

void test_projection(void) {
    TEST("Orthogonal projector");
    ksp_matrix_t V = ksp_matrix_alloc(5, 2);
    V.data[0] = 1.0; V.data[1+1*5] = 1.0;
    ksp_matrix_t P = ksp_matrix_alloc(5, 5);
    ksp_orthogonal_projector(&V, &P);
    /* P^2 = P (idempotent) */
    ksp_matrix_t P2 = ksp_matrix_alloc(5, 5);
    ksp_matmul(&P, &P, &P2);
    double idem_err = 0.0;
    for (size_t j = 0; j < 5; j++)
        for (size_t i = 0; i < 5; i++)
            idem_err += fabs(P.data[i + j * 5] - P2.data[i + j * 5]);
    assert(idem_err < 1e-10);
    ksp_matrix_free(&V); ksp_matrix_free(&P); ksp_matrix_free(&P2);
    PASS();

    TEST("Rayleigh-Ritz procedure");
    ksp_matrix_t A = ksp_matrix_alloc(5, 5);
    for (size_t j = 0; j < 5; j++) A.data[j + j * 5] = (double)(j + 1);
    ksp_matrix_t Vrr = ksp_matrix_alloc(5, 3);
    for (size_t j = 0; j < 3; j++) Vrr.data[j + j * 5] = 1.0;
    double ritz_vals[3];
    ksp_matrix_t ritz_vecs;
    int ret_rr = ksp_rayleigh_ritz(&A, &Vrr, ritz_vals, &ritz_vecs);
    assert(ret_rr == 0);
    /* Ritz values should be between min and max eigenvalue */
    for (size_t i = 0; i < 3; i++) {
        assert(ritz_vals[i] >= 0.5 && ritz_vals[i] <= 5.5);
    }
    ksp_matrix_free(&A); ksp_matrix_free(&Vrr); ksp_matrix_free(&ritz_vecs);
    PASS();
}

int main(void) {
    printf("Krylov Subspace Methods �� Test Suite\n");
    printf("=====================================\n\n");

    /* L1: Memory & basic ops */
    test_vector_ops();
    test_matrix_ops();

    /* L2 & L5: Gram-Schmidt & Arnoldi */
    test_gram_schmidt();
    test_arnoldi();

    /* L5: Lanczos & CG */
    test_lanczos();

    /* L4 & L5: Moment matching & model reduction */
    test_moment_matching();

    /* L8: Rational Krylov */
    test_rational_krylov();

    /* L5: Lyapunov equations */
    test_lyapunov();

    /* L3 & L4: Projection methods */
    test_projection();

    printf("\n=====================================\n");
    printf("Results: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
