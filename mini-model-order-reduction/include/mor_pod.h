/**
 * @file mor_pod.h
 * @brief Proper Orthogonal Decomposition (POD) for Model Order Reduction
 *
 * Knowledge:
 *   L1 (Definitions): POD modes, snapshot matrix, singular value decomposition
 *   L2 (Core Concepts): Energy-based truncation, Galerkin projection
 *   L3 (Math Structures): Snapshot matrix X, POD basis Phi, correlation matrix
 *   L4 (Fundamental Laws): Schmidt-Eckart-Young-Mirsky optimality theorem
 *   L5 (Algorithms): Method of snapshots, SVD-based POD, POD-Galerkin
 *
 * POD (Lumley 1967 / Sirovich 1987) is also known as:
 *   - Principal Component Analysis (PCA) in statistics
 *   - Karhunen-Loeve decomposition in stochastic processes
 *   - Empirical Orthogonal Functions (EOF) in geophysics
 *
 * Core idea: Given snapshot data X = [x(t_1), ..., x(t_N)] in R^{n x N},
 * compute the SVD X = Phi Sigma Psi^T. The first r columns of Phi form
 * the optimal r-dimensional basis for representing the data in the
 * least-squares sense (Schmidt-Eckart-Young-Mirsky theorem).
 *
 * References:
 *   - Sirovich, "Turbulence and the Dynamics of Coherent Structures", QAM 1987
 *   - Holmes, Lumley, Berkooz, "Turbulence, Coherent Structures, ...", Cambridge 1996
 *   - Kunisch & Volkwein, "Galerkin POD for Parabolic PDEs", Numer. Math. 2001
 */

#ifndef MOR_POD_H
#define MOR_POD_H

#include "mor_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: POD Data Structures
 * =================================================================== */

/**
 * @brief Snapshot matrix
 *
 * X = [x(t_1) x(t_2) ... x(t_N)]  in R^{n x N}
 * Each column is a state snapshot at time t_k.
 * Snapshots can come from simulation, experiment, or analytic solution.
 */
typedef struct {
    int n;              /**< State dimension                        */
    int N;              /**< Number of snapshots                    */
    double *X;          /**< Snapshot data, n x N, column-major    */
    double *t;          /**< Time points, length N                  */
    double dt;          /**< (Average) time step                    */
} SnapshotMatrix;

/**
 * @brief POD basis
 *
 * The first r columns of the left singular vectors of X.
 * These are the POD modes, also called proper orthogonal modes,
 * empirical eigenfunctions, or principal components.
 */
typedef struct {
    int n;              /**< Full state dimension                   */
    int r;              /**< Number of retained POD modes           */
    double *Phi;        /**< POD basis, n x r, column-major         */
    double *singular_values; /**< Singular values of X, length r    */
    double *energy;     /**< Fractional energy per mode, length r   */
    double cum_energy;  /**< Cumulative energy captured             */
} PODBasis;

/* ===================================================================
 * L2: POD Computation Methods
 * =================================================================== */

/**
 * @brief Compute POD via direct SVD of snapshot matrix
 *
 * X = Phi Sigma Psi^T  (SVD, thin economy form)
 *
 * POD modes = first r columns of Phi.
 * Energy captured by mode i = sigma_i^2 / sum_j sigma_j^2.
 *
 * Complexity: O(n * N * min(n, N)) for thin SVD.
 * When N << n (typical), use the method of snapshots instead.
 *
 * @param snap   Snapshot matrix
 * @param r      Number of POD modes to retain
 * @param pod    Output: POD basis (caller-allocated)
 * @return       0 on success
 */
int mor_pod_svd(const SnapshotMatrix *snap, int r, PODBasis *pod);

/**
 * @brief Method of snapshots (Sirovich 1987)
 *
 * When N << n (few snapshots, many states), compute the
 * N x N correlation matrix K = X^T X, find its eigenvectors,
 * and construct POD modes as:
 *   phi_k = (1/sqrt(lambda_k)) * X * psi_k
 * where psi_k are eigenvectors of K with eigenvalues lambda_k.
 *
 * This reduces the SVD complexity from O(n N^2) to O(N^3 + n N^2).
 *
 * Complexity: O(N^3 + n * N^2)
 * Advantage:  Dramatic speedup when N << n (e.g., n=10^6, N=100)
 *
 * @param snap   Snapshot matrix
 * @param r      Number of POD modes
 * @param pod    Output: POD basis
 * @return       0 on success
 */
int mor_pod_snapshots(const SnapshotMatrix *snap, int r, PODBasis *pod);

/**
 * @brief Select POD modes by energy criterion
 *
 * Choose smallest r such that:
 *   sum_{i=1}^r sigma_i^2 / sum_{i=1}^N sigma_i^2 >= energy_threshold
 *
 * Typical threshold: 0.99 or 0.999 (capture 99% or 99.9% of energy).
 *
 * @param snap             Snapshot matrix
 * @param energy_threshold Fraction of energy to capture (0 < thr <= 1)
 * @return                 Recommended r
 */
int mor_pod_select_rank(const SnapshotMatrix *snap, double energy_threshold);

/* ===================================================================
 * L3: POD-Galerkin Model Reduction
 * =================================================================== */

/**
 * @brief POD-Galerkin reduction for linear systems
 *
 * Given snapshot data from simulating the linear system
 * dx/dt = A x + B u, construct POD basis Phi, then:
 *
 *   A_r = Phi^T A Phi    (r x r, reduced system matrix)
 *   B_r = Phi^T B        (r x m, reduced input matrix)
 *   C_r = C Phi          (p x r, reduced output matrix)
 *
 * If Phi is computed from impulse response snapshots, this
 * preserves the principal controllable subspace.
 *
 * @param sys    Original LTI system
 * @param snap   Snapshot data from system simulation
 * @param r      Number of POD modes
 * @param res    Output: reduction result
 * @return       0 on success
 */
int mor_pod_galerkin(const LTISystem *sys, const SnapshotMatrix *snap,
                     int r, ReductionResult *res);

/**
 * @brief POD reduction from dual (adjoint) snapshots
 *
 * Using snapshots from both the primal (forward) and adjoint systems
 * captures both controllability and observability information.
 *
 * Balanced POD (Rowley 2005): combines primal and adjoint snapshots
 * to approximate balanced truncation without solving Lyapunov equations.
 * Particularly useful for large-scale systems (n > 10^5).
 *
 * @param sys           Original system
 * @param snap_primal   Primal snapshots
 * @param snap_adjoint  Adjoint snapshots
 * @param r             Reduced order
 * @param res           Output: reduction result
 * @return              0 on success
 */
int mor_balanced_pod(const LTISystem *sys,
                     const SnapshotMatrix *snap_primal,
                     const SnapshotMatrix *snap_adjoint,
                     int r, ReductionResult *res);

/* ===================================================================
 * L5: Snapshot Generation Methods
 * =================================================================== */

/**
 * @brief Generate snapshots from impulse response simulation
 *
 * Simulate dx/dt = A x  with x(0) = B e_j (impulse in each input channel)
 * over time grid t = [0, dt, 2*dt, ..., T]. Store snapshots.
 *
 * @param sys   Stable LTI system
 * @param T     Final time
 * @param dt    Time step
 * @param snap  Output: snapshot matrix (caller-allocated)
 * @return      0 on success
 */
int mor_generate_impulse_snapshots(const LTISystem *sys, double T, double dt,
                                    SnapshotMatrix *snap);

/**
 * @brief Generate snapshots from frequency-domain data
 *
 * For each frequency omega_k, compute x_k = (j*omega_k I - A)^{-1} B.
 * Store as complex snapshots (real part, then imaginary part).
 *
 * @param sys       LTI system
 * @param omega     Frequency grid, length n_freq
 * @param n_freq    Number of frequency points
 * @param snap      Output: snapshot matrix
 * @return          0 on success
 */
int mor_generate_freq_snapshots(const LTISystem *sys,
                                 const double *omega, int n_freq,
                                 SnapshotMatrix *snap);

/**
 * @brief POD mode interpolation for parametric systems
 *
 * Given POD bases at different parameter values mu_1, ..., mu_K,
 * interpolate to obtain a POD basis at a new parameter mu.
 * Uses tangent-space interpolation on the Grassmann manifold.
 *
 * @param pod_bases Array of K POD bases
 * @param params    Parameter values, length K
 * @param K         Number of parameter samples
 * @param mu_new    Target parameter value
 * @param pod_out   Output: interpolated POD basis
 * @return          0 on success
 */
int mor_pod_grassmann_interp(PODBasis *pod_bases, const double *params,
                              int K, double mu_new, PODBasis *pod_out);

/* ===================================================================
 * Utilities
 * =================================================================== */

/** Allocate snapshot matrix */
SnapshotMatrix *mor_snapshot_alloc(int n, int N);
void mor_snapshot_free(SnapshotMatrix *snap);

/** Allocate POD basis structure */
PODBasis *mor_pod_alloc(int n, int r);
void mor_pod_free(PODBasis *pod);

/** Normalize columns of a matrix to unit length (n x k, column-major) */
void mor_normalize_cols(double *X, int n, int k);

/** Center snapshots by subtracting column mean */
void mor_center_snapshots(SnapshotMatrix *snap);

#ifdef __cplusplus
}
#endif

#endif /* MOR_POD_H */
