#ifndef POD_ROM_H
#define POD_ROM_H

#include "pod_core.h"

/* ============================================================================
 * POD-based Reduced-Order Model Construction and Analysis
 *
 * Converts a full-order dynamical system into a reduced-order model
 * via Galerkin projection onto the POD basis:
 *
 *   Full system:  x' = A x + B u,  y = C x     (x ∈ R^n, n ≫ 1)
 *   Approx:       x ≈ Φ x_r                    (Φ ∈ R^{n×r}, r ≪ n)
 *   ROM:          x_r' = (Φ^T A Φ) x_r + (Φ^T B) u
 *                 y ≈ (C Φ) x_r
 *
 * Key references:
 *   Antoulas (2005) — Approximation of Large-Scale Dynamical Systems
 *   Benner, Gugercin, Willcox (2015) — Survey of model reduction methods
 *   Rowley (2005) — Model reduction for fluids, POD-Galerkin
 *   Bui-Thanh, Willcox, Ghattas (2008) — Goal-oriented model reduction
 * ============================================================================ */

/* ============================================================================
 * L5: ROM Construction
 * ============================================================================ */

/* Construct a linear ROM via Galerkin projection.
 * A_r = Φ^T A Φ    (r × r)
 * B_r = Φ^T B      (r × p)
 * C_r = C Φ        (q × r)
 *
 * The POD basis Φ is stored column-wise in basis->modes[i].vector.
 * Complexity: O(n² r) if A is dense; O(nnz(A) · r) if sparse. */
LinearROM* pod_build_linear_rom(const PODBasis* basis,
                                const double** A, const double** B,
                                const double** C,
                                int n, int p, int q);

/* Construct a linear ROM for a discrete-time system.
 * x_{k+1} = A_d x_k + B_d u_k
 * Same projection as continuous-time but with the discrete matrices. */
LinearROM* pod_build_linear_rom_dt(const PODBasis* basis,
                                   const double** Ad, const double** Bd,
                                   const double** Cd,
                                   int n, int p, int q, double dt);

/* Construct ROM for a bilinear system:
 * x' = A x + Σ N_j x u_j + B u
 * The bilinear terms are projected as N_r,j = Φ^T N_j Φ. */
LinearROM* pod_build_bilinear_rom(const PODBasis* basis,
                                  const double** A, const double** B,
                                  const double** C,
                                  const double*** N, int n_n,  /* N[j] for each input */
                                  int n, int p, int q);

/* Construct ROM for a Linear Parameter-Varying (LPV) system.
 * x' = A(θ) x + B(θ) u   where θ is a scheduling parameter.
 * Requires POD basis computed from snapshots collected at multiple θ values. */
LinearROM* pod_build_lpv_rom(const PODBasis* basis,
                             void (*A_theta)(double theta, double** A_out, int n),
                             void (*B_theta)(double theta, double** B_out, int n, int p),
                             const double** C, int n, int p, int q,
                             double theta_nominal);

/* ============================================================================
 * L5: ROM Simulation
 * ============================================================================ */

/* Simulate linear ROM forward in time using the chosen integration method.
 * Stores history of reduced state x_r(t) and output y(t). */
void pod_rom_simulate(const LinearROM* rom,
                      const double* u, int u_len,
                      double t0, double tf, double dt,
                      PODIntegrationMethod method,
                      double** x_hist, double** y_hist, int* n_steps);

/* Compute ROM transfer function G_r(s) = C_r (sI - A_r)^{-1} B_r
 * at a specific frequency s = iω.
 * Returns complex-valued frequency response. */
void pod_rom_freq_response(const LinearROM* rom, double omega,
                           double* re_out, double* im_out);

/* Compute the full ROM frequency response over a range.
 * freq: array of frequencies (rad/s), n_freqs: number of frequencies.
 * mag_out, phase_out: magnitude (dB) and phase (degrees). */
void pod_rom_bode(const LinearROM* rom,
                  const double* freq, int n_freqs,
                  double* mag_out, double* phase_out);

/* ============================================================================
 * L4: Error Analysis and Validation
 * ============================================================================ */

/* Compute the H-infinity norm error between full and reduced systems.
 * ‖G - G_r‖_∞ = max_ω σ_max(G(iω) - G_r(iω))
 *
 * This is the worst-case frequency-domain error.
 * Computed approximately via sampling on a frequency grid. */
double pod_rom_hinf_error(const LinearROM* rom,
                          const double** A, const double** B, const double** C,
                          int n, const double* freq_grid, int n_freqs);

/* Compute the time-domain error ‖x(t) - Φ x_r(t)‖_2 at each time step.
 * Used for a posteriori verification of ROM accuracy. */
void pod_rom_time_error(const LinearROM* rom,
                        const double** A, const double** B,
                        int n, const double* u, int u_len,
                        double t0, double tf, double dt,
                        double* error_out, int* n_steps);

/* Estimate the ROM error bound using the neglected singular values.
 * Theorem (Volkwein, 2013): For a parabolic PDE,
 *   ‖x(t) - Φ x_r(t)‖ ≤ C · (σ_{k+1}^{1/2} + Δt²)
 * This gives an a priori error estimate. */
double pod_rom_error_estimate(const PODBasis* basis, double dt);

/* Check if the ROM preserves stability of the original system.
 * A_r is Hurwitz iff all eigenvalues of A_r have negative real part.
 * Returns true if ROM is stable. */
bool pod_rom_is_stable(const LinearROM* rom);

/* Compute the stability margin (distance to instability).
 * margin = -max_i Re(λ_i(A_r))
 * Positive margin means stable; negative means unstable. */
double pod_rom_stability_margin(const LinearROM* rom);

/* ============================================================================
 * L5: ROM Updating and Refinement
 * ============================================================================ */

/* Update ROM with new snapshot data (incremental POD).
 * Given existing basis and new snapshots, updates the basis to include
 * new information without recomputing from scratch.
 * Uses Gram-Schmidt with reorthogonalization. */
PODBasis* pod_rom_update_basis(PODBasis* existing,
                               const double** new_snapshots, int m_new,
                               const PODOption* opt);

/* POD with missing data: gappy POD (Everson & Sirovich, 1995).
 * Reconstructs a full state vector from partial observations using
 * the POD basis. Used for sensor placement and data assimilation. */
double* pod_gappy_reconstruct(const PODBasis* basis,
                              const double* partial_obs,
                              const int* observed_indices, int n_observed);

/* ============================================================================
 * L5: POD for Parametric Systems
 * ============================================================================ */

/* Interpolate the reduced-order matrices for a new parameter value.
 * Given ROMs computed at N sample parameters θ_i, interpolate
 * A_r(θ_new), B_r(θ_new) using barycentric Lagrange interpolation. */
LinearROM* pod_rom_interpolate(const LinearROM** rom_at_params,
                               const double* thetas, int n_thetas,
                               double theta_new);

/* Create a global POD basis from multiple local snapshot sets.
 * Useful when system behavior changes significantly across parameter ranges.
 * Uses SVD of concatenated snapshots. */
PODBasis* pod_global_basis(const SnapshotMatrix** snapshots_at_params,
                           int n_param_sets,
                           const PODOption* opt);

/* ============================================================================
 * L5: ROM Output
 * ============================================================================ */

/* Export ROM matrices to a file (MATLAB-compatible format). */
void pod_rom_export(const LinearROM* rom, const char* filename);

/* Import ROM matrices from a file. */
LinearROM* pod_rom_import(const char* filename);

/* Print detailed ROM summary including eigenvalues, DC gain, stability. */
void pod_rom_summary(const LinearROM* rom);

#endif /* POD_ROM_H */
