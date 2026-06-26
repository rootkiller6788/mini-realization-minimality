#ifndef POD_SNAPSHOT_H
#define POD_SNAPSHOT_H

#include "pod_core.h"

/* ============================================================================
 * POD Snapshot Collection and Processing Utilities
 *
 * Implements snapshot strategies for data-driven model reduction:
 *   - Uniform time sampling
 *   - Impulse/step response sampling
 *   - Random parameter space exploration
 *   - Adaptive sampling based on state change rate
 *   - Latin Hypercube Sampling (LHS) for parameter spaces
 *
 * References:
 *   Sirovich (1987) — Method of snapshots
 *   Kunisch & Volkwein (2003) — Galerkin POD
 *   Antoulas (2005) — Approximation of Large-Scale Dynamical Systems
 * ============================================================================ */

/* ============================================================================
 * L5: Snapshot Collection Strategies
 * ============================================================================ */

/* Collection based on system trajectory (uniform sampling).
 * Integrates system from t0 to tf, recording snapshots at uniform intervals.
 * Each snapshot is the full state vector of dimension n.
 * Returns: number of snapshots actually collected. */
int pod_collect_uniform(SnapshotMatrix* sm,
                        void (*system)(double t, const double* x, double* dx, int n),
                        const double* x0, int n,
                        double t0, double tf, int num_snaps,
                        PODIntegrationMethod integ);

/* Collect snapshots from impulse response of a linear system.
 * System: dx/dt = A x, with initial condition x0 = B (one per input channel).
 * Each input channel yields a separate impulse response trajectory. */
int pod_collect_impulse(SnapshotMatrix* sm,
                        const double** A, const double** B,
                        int n, int p, double tf, int snaps_per_channel,
                        PODIntegrationMethod integ);

/* Collect snapshots from step response.
 * For each input channel, applies unit step and records response. */
int pod_collect_step(SnapshotMatrix* sm,
                     const double** A, const double** B,
                     int n, int p, double tf, int snaps_per_channel,
                     PODIntegrationMethod integ);

/* Collect snapshots via random parameter sampling.
 * Evaluates the system at randomly sampled points in parameter space.
 * Useful for parametric PDEs where parameters vary. */
int pod_collect_random_params(SnapshotMatrix* sm,
                              double* (*solve_at_param)(const double* param, int n,
                                                         int param_dim),
                              int n, int param_dim,
                              const double* param_lower, const double* param_upper,
                              int num_samples);

/* Collect snapshots via Latin Hypercube Sampling in parameter space.
 * LHS ensures better coverage than pure random sampling. */
int pod_collect_lhs_params(SnapshotMatrix* sm,
                           double* (*solve_at_param)(const double* param, int n,
                                                      int param_dim),
                           int n, int param_dim,
                           const double* p_min, const double* p_max,
                           int num_samples);

/* Collect snapshots driven by white noise excitation.
 * For linear systems: x_{k+1} = A x_k + B w_k where w_k ~ N(0, I). */
int pod_collect_white_noise(SnapshotMatrix* sm,
                            const double** A, const double** B,
                            int n, int p, double dt, int num_snaps,
                            double noise_std);

/* ============================================================================
 * L5: Snapshot Preprocessing
 * ============================================================================ */

/* Compute the temporal mean of all snapshots.
 * mean[j] = (1/m) Σ_{i=1}^m X[j][i]
 * This is essential for the "shifted modes" approach where
 * the POD is computed on fluctuations around the mean. */
void pod_compute_mean(const SnapshotMatrix* sm, double* mean_out);

/* Center snapshots by subtracting the temporal mean.
 * After centering: X̃[:,i] = X[:,i] - mean
 * This removes the "zeroth mode" (mean flow for fluids). */
void pod_center_snapshots(SnapshotMatrix* sm);

/* Compute the correlation matrix C = X^T X using the centered data.
 * For method of snapshots with m ≪ n this is O(n m²) rather than O(n² m)
 * for full SVD. */
void pod_correlation_compute(const SnapshotMatrix* sm, double** C, int m);

/* Compute the Gram matrix G = X X^T (n × n).
 * Used when m > n (more snapshots than spatial DOF). */
void pod_gram_compute(const SnapshotMatrix* sm, double** G, int n);

/* Normalize each snapshot to unit L2 norm.
 * x̂_i = x_i / ‖x_i‖₂
 * Useful when snapshot magnitudes vary widely (e.g., multi-physics). */
void pod_normalize_unit_norm(SnapshotMatrix* sm);

/* Apply z-score normalization: x̃_i = (x_i - μ) / σ
 * where μ, σ are computed pointwise across all snapshots. */
void pod_normalize_zscore(SnapshotMatrix* sm);

/* Apply max-absolute normalization: x̂_i = x_i / max_j |x_i[j]|.
 * Preserves sign structure while bounding to [-1, 1]. */
void pod_normalize_max_abs(SnapshotMatrix* sm);

/* ============================================================================
 * L5: Adaptive and Incremental Snapshot Management
 * ============================================================================ */

/* Adaptive snapshot collection based on state change threshold.
 * Records a snapshot only when ‖x(t) - x_last‖ > threshold.
 * Prevents redundant snapshots during slow dynamics periods. */
int pod_collect_adaptive(SnapshotMatrix* sm,
                         void (*system)(double t, const double* x, double* dx, int n),
                         const double* x0, int n,
                         double t0, double tf, double dt_max, double threshold,
                         PODIntegrationMethod integ);

/* Down-sample a snapshot matrix by selecting a subset.
 * Uses max-min distance criterion for diversity. */
SnapshotMatrix* pod_downsample(const SnapshotMatrix* sm, int target_m);

/* Merge two snapshot matrices with the same spatial dimension.
 * Handles capacity expansion automatically. */
SnapshotMatrix* pod_merge_snapshots(const SnapshotMatrix* a,
                                    const SnapshotMatrix* b);

/* ============================================================================
 * L5: Snapshot Quality Metrics
 * ============================================================================ */

/* Compute the mutual coherence of the snapshot set.
 * μ = max_{i≠j} |⟨x_i, x_j⟩| / (‖x_i‖ ‖x_j‖)
 * Lower coherence means better basis learning potential. */
double pod_snapshot_coherence(const SnapshotMatrix* sm);

/* Compute the condition number of the Gram matrix.
 * Large condition number indicates poorly conditioned snapshot set.
 * Ideal: close to 1. Warn if > 10^6. */
double pod_snapshot_condition(const SnapshotMatrix* sm);

/* Estimate the intrinsic dimension of the snapshot set.
 * Based on singular value decay — find smallest k such that
 * σ_k / σ_1 < threshold. */
int pod_snapshot_intrinsic_dim(const SVDecomposition* svd, double threshold);

/* Compute the Kolmogorov n-width d_k(S) = min_{V_k} max_{x∈S} ‖x - P_{V_k} x‖.
 * This gives a theoretical lower bound on ROM error for a given k.
 * d_k is exactly σ_{k+1} for S = {snapshots}. */
double pod_kolmogorov_nwidth(const SVDecomposition* svd, int k);

#endif /* POD_SNAPSHOT_H */
