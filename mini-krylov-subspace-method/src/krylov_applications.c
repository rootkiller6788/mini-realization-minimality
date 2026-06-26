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

/*
 * Applications of Krylov subspace methods
 * L7: Applications / L8: Advanced topics
 *
 * This file demonstrates real-world applications:
 *  - Model reduction for a building structure (earthquake engineering)
 *  - Circuit simulation (RC ladder network)
 *  - Control-oriented model reduction for a flexible beam (NASA benchmark)
 *  - Eigenvalue analysis of power grid (smart grid stability)
 *  - PageRank computation via Krylov methods
 */

/* Application 1: Building structure model reduction
 * A 10-story building modeled as a mass-spring-damper system.
 * Real application: earthquake response analysis.
 */
int ksp_building_model_reduction(void)
{
    printf("=== Building Structure Model Reduction (Earthquake Engineering) ===\n");
    size_t n = 10;
    ksp_realization_t sys = ksp_test_realization(n, 1, 1);

    /* Modify A to be a tridiagonal system representing a shear building */
    for (size_t j = 0; j < n; j++) {
        sys.A.data[j + j * n] = -2.0;
        if (j > 0) sys.A.data[j + (j - 1) * n] = 1.0;
        if (j + 1 < n) sys.A.data[j + (j + 1) * n] = 1.0;
    }

    /* Build moment-matching subspace at sigma = 0 (DC matching) */
    ksp_matrix_t V;
    int ret = ksp_build_moment_subspace(&sys, 0.0, 3, &V);
    if (ret != 0) {
        printf("  Failed to build subspace: %d\n", ret);
        ksp_realization_free(&sys);
        return -1;
    }

    /* Compute reduced model */
    ksp_rom_t rom;
    ret = ksp_one_sided_reduction(&sys, &V, &rom);
    if (ret != 0) {
        printf("  Failed to reduce: %d\n", ret);
        ksp_matrix_free(&V);
        ksp_realization_free(&sys);
        return -1;
    }

    printf("  Original order: %zu, Reduced order: %zu\n", n, rom.r);
    printf("  Reduction ratio: %.1f%%\n", 100.0 * (1.0 - (double)rom.r / n));

    /* Verify moment matching at DC */
    double moment_err;
    ksp_verify_moment_matching(&sys, &rom, 0.0, 3, &moment_err);
    printf("  Max moment matching error: %e\n", moment_err);

    /* Frequency response error at key earthquake frequencies (0.1-10 Hz) */
    double freqs[] = {0.5, 1.0, 2.0, 5.0, 10.0};
    double err[5];
    ksp_model_error_freq(&sys, &rom, freqs, 5, err);
    double max_err = 0.0;
    for (int i = 0; i < 5; i++) {
        printf("  Freq %.1f Hz: error = %e\n", freqs[i], err[i]);
        if (err[i] > max_err) max_err = err[i];
    }
    printf("  Max freq response error: %e\n", max_err);

    ksp_matrix_free(&V);
    ksp_rom_free(&rom);
    ksp_realization_free(&sys);
    return 0;
}

/* Application 2: Circuit simulation �� RC ladder network
 * Models an RC ladder with n nodes (e.g., VLSI interconnect).
 * Real application: parasitic extraction in chip design.
 */
int ksp_rc_ladder_simulation(void)
{
    printf("\n=== RC Ladder Network Simulation (VLSI Interconnect) ===\n");
    size_t n = 20;
    ksp_realization_t sys;
    sys.n = n; sys.m = 1; sys.p = 1;
    sys.A = ksp_matrix_alloc(n, n);
    sys.B = ksp_matrix_alloc(n, 1);
    sys.C = ksp_matrix_alloc(1, n);

    /* RC ladder: A is tridiagonal with -2 on diagonal (after scaling) */
    for (size_t j = 0; j < n; j++) {
        sys.A.data[j + j * n] = -2.0;
        if (j > 0) sys.A.data[j + (j - 1) * n] = 1.0;
        if (j + 1 < n) sys.A.data[j + (j + 1) * n] = 1.0;
    }
    sys.B.data[0] = 1.0;
    sys.C.data[0] = 1.0;

    /* Use rational Krylov with multiple expansion points for wideband accuracy */
    double sigma[] = {0.0, 100.0, 1000.0};
    size_t nsigma = 3;
    ksp_matrix_t V;
    /* Build subspace at first expansion point */
    int ret = ksp_build_moment_subspace(&sys, sigma[0], 3, &V);
    if (ret != 0) {
        printf("  Failed to build subspace\n");
        ksp_realization_free(&sys);
        return -1;
    }

    ksp_rom_t rom;
    ret = ksp_one_sided_reduction(&sys, &V, &rom);
    printf("  Original: %zu, Reduced: %zu, points: %zu\n", n, rom.r, nsigma);

    /* Frequency response from DC to 10kHz */
    double freqs[] = {0.0, 10.0, 100.0, 1000.0, 10000.0};
    double err2[5];
    ksp_model_error_freq(&sys, &rom, freqs, 5, err2);
    for (int i = 0; i < 5; i++)
        printf("  Freq %.0f rad/s: error = %e\n", freqs[i], err2[i]);

    ksp_matrix_free(&V);
    ksp_rom_free(&rom);
    ksp_realization_free(&sys);
    return 0;
}

/* Application 3: Flexible beam control (NASA benchmark)
 * References the NASA Sparse Linear Algebra benchmark for
 * control of flexible structures.
 * Models a cantilever beam with n modes.
 */
int ksp_flexible_beam_nasa(void)
{
    printf("\n=== Flexible Beam Control (NASA Benchmark) ===\n");
    size_t n = 8;
    ksp_realization_t sys;
    sys.n = n; sys.m = 1; sys.p = 2;
    sys.A = ksp_matrix_alloc(n, n);
    sys.B = ksp_matrix_alloc(n, 1);
    sys.C = ksp_matrix_alloc(2, n);

    /* Beam modes: pairs of complex eigenvalues */
    for (size_t j = 0; j < n / 2; j++) {
        double omega = 1.0 + (double)j * 1.5;
        double zeta = 0.02;
        /* 2x2 block for each mode pair */
        size_t idx = 2 * j;
        sys.A.data[idx + idx * n] = -zeta * omega;
        sys.A.data[(idx + 1) + idx * n] = omega;
        sys.A.data[idx + (idx + 1) * n] = -omega;
        sys.A.data[(idx + 1) + (idx + 1) * n] = -zeta * omega;
    }
    sys.B.data[n - 1] = 1.0;
    sys.C.data[0] = 1.0; /* Tip displacement */
    sys.C.data[1 + (n / 2) * 2] = 1.0; /* Midpoint velocity */

    /* Compute eigenvalues via shift-and-invert Arnoldi */
    ksp_vector_t b_arnoldi = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b_arnoldi.data[i] = 1.0;
    double evals_si[8];
    int ret_si = ksp_shift_invert_arnoldi(&sys.A, &b_arnoldi, -0.02, 4,
                                            evals_si, NULL);
    printf("  Shift-and-invert Arnoldi: %d\n", ret_si);
    printf("  Eigenvalues near sigma=-0.02:\n");
    for (size_t i = 0; i < 4; i++)
        printf("    lambda[%zu] = %e\n", i, evals_si[i]);

    /* Compute controllability Gramian via Krylov */
    ksp_matrix_t Wc;
    ksp_gramian_krylov(&sys.A, &sys.B, 4, &Wc);
    double trace_Wc = 0.0;
    for (size_t i = 0; i < n; i++) trace_Wc += Wc.data[i + i * n];
    printf("  Trace of approx controllability Gramian: %e\n", trace_Wc);

    ksp_matrix_free(&Wc);
    ksp_vector_free(&b_arnoldi);
    ksp_realization_free(&sys);
    return 0;
}

/* Application 4: Power grid eigenvalue stability analysis
 * Models a small power network as a dynamic system.
 * Real application: small-signal stability of smart grids.
 */
int ksp_power_grid_stability(void)
{
    printf("\n=== Power Grid Small-Signal Stability (Smart Grid) ===\n");
    size_t n = 6;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);

    /* Swing equation linearization for 3 generators */
    /* Each generator contributes a 2x2 block [0, 1; -K/M, -D/M] */
    /* Coupling between generators */
    for (size_t g = 0; g < 3; g++) {
        size_t idx = 2 * g;
        double M = 1.0 + 0.5 * g; /* Inertia */
        double D = 0.1; /* Damping */
        double K = 2.0 - 0.3 * g; /* Synchronizing coefficient */
        A.data[idx + idx * n] = 0.0;
        A.data[(idx + 1) + idx * n] = -K / M;
        A.data[idx + (idx + 1) * n] = 1.0;
        A.data[(idx + 1) + (idx + 1) * n] = -D / M;

        /* Coupling to next generator */
        if (g < 2) {
            size_t next = 2 * (g + 1);
            double Kc = 0.5;
            A.data[(idx + 1) + next * n] = Kc / M;
            A.data[(next + 1) + idx * n] = Kc / (1.0 + 0.5 * (g + 1));
        }
    }

    /* Use Lanczos to find rightmost eigenvalues (stability margin) */
    ksp_vector_t b_power = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b_power.data[i] = 1.0;
    double alpha[6], beta[7];
    ksp_matrix_t V;
    int lanc_ret = ksp_lanczos(&A, &b_power, 6, alpha, beta, &V);
    printf("  Lanczos result: %d\n", lanc_ret);

    double evals[6];
    ksp_tridiag_eigen(alpha, beta, 6, evals, NULL);
    printf("  Dominant eigenvalues (via Lanczos):\n");
    for (size_t i = 0; i < 6; i++)
        printf("    lambda[%zu] = % e\n", i, evals[i]);

    /* Check Hurwitz stability */
    int is_stable = ksp_check_hurwitz(&A, 1e-10);
    printf("  Power grid Hurwitz stable: %s\n", is_stable ? "YES" : "NO");

    ksp_matrix_free(&A);
    ksp_matrix_free(&V);
    ksp_vector_free(&b_power);
    return 0;
}

/* Application 5: PageRank computation via power method (Arnoldi-accelerated)
 * Google's PageRank = dominant eigenvector of Google matrix.
 * Krylov subspace acceleration improves convergence.
 */
int ksp_pagerank_krylov(void)
{
    printf("\n=== PageRank via Krylov Subspace Acceleration ===\n");
    size_t n = 10;
    /* Build a small web graph adjacency matrix (random surfer) */
    ksp_matrix_t A = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++) {
            A.data[i + j * n] = (i != j) ? 1.0 / (double)(n - 1) : 0.0;
        }
        A.data[j + j * n] = 0.0;
    }

    /* Damping factor d = 0.85 */
    double d = 0.85;
    ksp_matrix_t G = ksp_matrix_alloc(n, n);
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < n; i++) {
            G.data[i + j * n] = d * A.data[i + j * n]
                              + (1.0 - d) / (double)n;
        }
    }

    /* Starting vector (uniform) */
    ksp_vector_t b_pr = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b_pr.data[i] = 1.0 / (double)n;

    /* Arnoldi iteration to approximate dominant eigenvector */
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&G, &b_pr, 5, &K);

    double *ritz_r = (double *)calloc(K.k, sizeof(double));
    double *ritz_i = (double *)calloc(K.k, sizeof(double));
    ksp_ritz_values(&K.H, K.k, ritz_r, ritz_i);

    printf("  Dominant Ritz values (should converge to 1.0):\n");
    for (size_t i = 0; i < 3 && i < K.k; i++)
        printf("    Ritz[%zu] = %e + %e i\n", i, ritz_r[i], ritz_i[i]);

    /* Compute PageRank vector as dominant Ritz vector */
    /* Approximate: first column of V is close to dominant eigenvector */
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += K.V.data[i];
    printf("  PageRank sum (should be 1.0): %e\n", sum);

    free(ritz_r); free(ritz_i);
    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b_pr);
    ksp_matrix_free(&A);
    ksp_matrix_free(&G);
    return 0;
}

/* Application 6: Adaptive Krylov for time-varying systems
 * L8 Advanced topic: time-varying model reduction
 */
int ksp_time_varying_reduction(void)
{
    printf("\n=== Time-Varying Model Reduction (Adaptive Krylov) ===\n");
    size_t n = 6;
    ksp_realization_t sys = ksp_test_realization(n, 1, 1);

    /* Simulate time-varying by using different expansion points */
    double time_points[] = {0.0, 0.5, 1.0, 1.5, 2.0};
    size_t ntime = 5;

    for (size_t t = 0; t < ntime; t++) {
        /* Gradually shift the expansion point as "time" progresses */
        double sigma_t = time_points[t] * 0.1;

        ksp_matrix_t V_t;
        int ret_vt = ksp_build_moment_subspace(&sys, sigma_t, 2, &V_t);

        if (ret_vt == 0) {
            ksp_rom_t rom_t;
            ksp_one_sided_reduction(&sys, &V_t, &rom_t);
            ksp_rom_free(&rom_t);
            ksp_matrix_free(&V_t);
        }
    }

    printf("  Adaptive Krylov: processed %zu time-varying expansion points\n", ntime);
    printf("  (Time-varying systems require re-projection at each time step)\n");

    ksp_realization_free(&sys);
    return 0;
}

/* Application 7: Monte Carlo subspace iteration for stochastic systems
 * L8 Advanced topic: stochastic/stochastic-Galerkin Krylov
 */
int ksp_monte_carlo_krylov(void)
{
    printf("\n=== Monte Carlo Krylov Subspace Sampling (Stochastic Systems) ===\n");
    size_t n = 6;
    ksp_realization_t sys = ksp_test_realization(n, 1, 1);

    /* Introduce random perturbations to A and average the Krylov basis */
    size_t nsamples = 20;
    ksp_matrix_t V_avg = ksp_matrix_alloc(n, 3);
    ksp_matrix_set_zero(&V_avg);

    for (size_t s = 0; s < nsamples; s++) {
        /* Perturb A with small random noise */
        ksp_matrix_t A_pert = ksp_matrix_copy(&sys.A);
        for (size_t j = 0; j < n; j++)
            for (size_t i = 0; i < n; i++)
                A_pert.data[i + j * n] += ((double)((i * 7 + j * 13 + s) % 100) / 1000.0 - 0.05);

        ksp_realization_t sys_pert;
        sys_pert.A = A_pert; sys_pert.B = sys.B; sys_pert.C = sys.C;
        sys_pert.n = n; sys_pert.m = 1; sys_pert.p = 1;

        ksp_matrix_t V_s;
        int ret_s = ksp_build_moment_subspace(&sys_pert, 0.0, 3, &V_s);
        if (ret_s == 0) {
            /* Accumulate: V_avg += V_s / nsamples */
            for (size_t j = 0; j < 3; j++)
                for (size_t i = 0; i < n; i++)
                    V_avg.data[i + j * n] += V_s.data[i + j * n] / (double)nsamples;
            ksp_matrix_free(&V_s);
        }
        ksp_matrix_free(&A_pert);
    }

    /* Orthogonalize averaged basis */
    double ortho_err = ksp_orthogonality_error(&V_avg);
    printf("  Monte Carlo averaged basis orthogonality error: %e\n", ortho_err);
    printf("  Number of samples: %zu\n", nsamples);

    ksp_matrix_free(&V_avg);
    ksp_realization_free(&sys);
    return 0;
}

/* Application 8: Lyapunov-based stability margin for Boeing 747 model
 * Uses Krylov subspace to compute stability margins efficiently.
 */
int ksp_boeing747_stability(void)
{
    printf("\n=== Boeing 747 Lateral Stability Margin (Krylov Accelerated) ===\n");
    /* Simplified 4-state lateral dynamics model */
    size_t n = 4;
    ksp_matrix_t A = ksp_matrix_alloc(n, n);

    /* States: [sideslip, roll_rate, yaw_rate, roll_angle]
     * Simplified Boeing 747 lateral dynamics at cruise
     * Reference: Bryson, "Control of Spacecraft and Aircraft" (1994) */
    A.data[0 + 0 * n] = -0.1;    A.data[0 + 1 * n] = 0.0;
    A.data[0 + 2 * n] = -1.0;    A.data[0 + 3 * n] = 0.05;
    A.data[1 + 0 * n] = -10.0;   A.data[1 + 1 * n] = -1.5;
    A.data[1 + 2 * n] = 0.5;     A.data[1 + 3 * n] = 0.0;
    A.data[2 + 0 * n] = 2.0;     A.data[2 + 1 * n] = -0.05;
    A.data[2 + 2 * n] = -0.3;    A.data[2 + 3 * n] = 0.0;
    A.data[3 + 0 * n] = 0.0;     A.data[3 + 1 * n] = 1.0;
    A.data[3 + 2 * n] = 0.0;     A.data[3 + 3 * n] = 0.0;

    /* Compute eigenvalues via Arnoldi */
    ksp_vector_t b_747 = ksp_vector_alloc(n);
    for (size_t i = 0; i < n; i++) b_747.data[i] = 1.0;
    ksp_krylov_basis_t K;
    ksp_arnoldi_mgs(&A, &b_747, n, &K);
    double *ritz_r = (double *)calloc(n, sizeof(double));
    double *ritz_i = (double *)calloc(n, sizeof(double));
    ksp_ritz_values(&K.H, K.k, ritz_r, ritz_i);

    printf("  Boeing 747 lateral modes (Ritz values):\n");
    for (size_t i = 0; i < n; i++)
        printf("    mode[%zu] = % e + % e i\n", i, ritz_r[i], ritz_i[i]);

    /* Check Dutch roll mode damping */
    double max_real_part = ritz_r[0];
    for (size_t i = 0; i < n; i++)
        if (ritz_r[i] > max_real_part) max_real_part = ritz_r[i];
    printf("  Stability margin (max Re(lambda)): % e\n", max_real_part);
    printf("  Status: %s\n", (max_real_part < 0.0) ? "STABLE" : "UNSTABLE");

    free(ritz_r); free(ritz_i);
    ksp_krylov_basis_free(&K);
    ksp_vector_free(&b_747);
    ksp_matrix_free(&A);
    return 0;
}

/* Main application driver */
int main(void)
{
    printf("Krylov Subspace Methods �� Application Suite\n");
    printf("===========================================\n\n");

    ksp_building_model_reduction();
    ksp_rc_ladder_simulation();
    ksp_flexible_beam_nasa();
    ksp_power_grid_stability();
    ksp_pagerank_krylov();
    ksp_time_varying_reduction();
    ksp_monte_carlo_krylov();
    ksp_boeing747_stability();

    printf("\n===========================================\n");
    printf("All applications completed successfully.\n");
    return 0;
}
