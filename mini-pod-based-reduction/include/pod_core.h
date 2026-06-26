#ifndef POD_CORE_H
#define POD_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Proper Orthogonal Decomposition (POD) — Core Types and Data Structures
 *
 * Theory Foundation:
 *   Lumley (1967) — POD in turbulent flows (coherent structures)
 *   Sirovich (1987) — Method of snapshots
 *   Holmes, Lumley, Berkooz (1996) — Turbulence, Coherent Structures
 *   Chatterjee (2000) — POD tutorial review
 *   Volkwein (2013) — POD for parabolic PDEs, optimal error bounds
 *
 * Mathematical Core:
 *   Given snapshot matrix X (n × m), SVD: X = U Σ V^T
 *   POD basis: Φ_k = first k columns of U
 *   Optimality: ‖X - Φ_k Φ_k^T X‖_F = σ_{k+1} (Eckart-Young-Mirsky)
 *   Energy captured: η_k = (Σ_{i=1}^k σ_i^2) / (Σ_{i=1}^m σ_i^2)
 * ============================================================================ */

/* ============================================================================
 * L1: Core Definitions — Enumerations
 * ============================================================================ */

typedef enum {
    POD_ENERGY_ABSOLUTE = 0,
    POD_ENERGY_RELATIVE = 1,
    POD_ENERGY_K_MODES = 2,
    POD_ENERGY_SIGMA_DROP = 3,
    POD_ENERGY_ELBOW = 4
} PODTruncationCriterion;

typedef enum {
    POD_SNAP_UNIFORM = 0,
    POD_SNAP_ADAPTIVE = 1,
    POD_SNAP_RANDOM = 2,
    POD_SNAP_LATIN_HYPERCUBE = 3,
    POD_SNAP_IMPULSE = 4,
    POD_SNAP_WHITE_NOISE = 5
} PODSnapshotStrategy;

typedef enum {
    POD_NORM_NONE = 0,
    POD_NORM_MEAN_CENTER = 1,
    POD_NORM_ZSCORE = 2,
    POD_NORM_MAX = 3,
    POD_NORM_VECTOR = 4,
    POD_NORM_MEAN_MAX = 5
} PODNormalization;

typedef enum {
    POD_ROM_STATIC = 0,
    POD_ROM_LINEAR = 1,
    POD_ROM_NONLINEAR = 2,
    POD_ROM_BILLINEAR = 3,
    POD_ROM_LPV = 4,
    POD_ROM_QUADRATIC = 5
} PODROMType;

typedef enum {
    POD_INTEG_EULER = 0,
    POD_INTEG_RK2 = 1,
    POD_INTEG_RK4 = 2,
    POD_INTEG_BACKWARD_EULER = 3,
    POD_INTEG_TRAPEZOIDAL = 4,
    POD_INTEG_ADAMS_BASHFORTH2 = 5
} PODIntegrationMethod;

/* ============================================================================
 * L1/L3: Core Data Structures
 * ============================================================================ */

/* PODMode: Single POD mode (basis vector) with diagnostic metadata.
 * Representation of one coherent structure extracted from data. */
typedef struct {
    double* vector;
    int spatial_dim;
    double singular_value;
    double energy_fraction;
    double cumulative_energy;
    int mode_index;
    double* time_coefficient;
    int time_steps;
} PODMode;

/* PODBasis: The reduced basis Φ_k = [φ₁, ..., φ_k], orthonormal. */
typedef struct {
    PODMode* modes;
    int n_modes;
    int spatial_dim;
    int n_snapshots;
    double total_energy;
    double captured_energy;
    double energy_ratio;
    double truncation_threshold;
    PODTruncationCriterion trunc_criterion;
} PODBasis;

/* Snapshot: One realization of system state at a given time/parameter. */
typedef struct {
    double* data;
    int spatial_dim;
    double timestamp;
    double* parameter;
    int param_dim;
    char* label;
} Snapshot;

/* SnapshotMatrix: X = [x₁, ..., x_m] ∈ R^{n×m}. */
typedef struct {
    double** snapshots;
    int n;
    int m;
    int capacity;
    double* mean;
    double* timestamps;
    PODNormalization normalization;
    PODSnapshotStrategy strategy;
} SnapshotMatrix;

/* SVDecomposition: Economy SVD of snapshot matrix. */
typedef struct {
    double** U;
    double* S;
    double** Vt;
    int n;
    int m;
    int rank;
} SVDecomposition;

/* CorrelationMatrix: C = X^T X (method of snapshots). */
typedef struct {
    double** matrix;
    double* eigenvalues;
    double** eigenvectors;
    int m;
} CorrelationMatrix;

/* PODDecomposition: Complete POD result bundle. */
typedef struct {
    SVDecomposition* svd;
    PODBasis* basis;
    SnapshotMatrix* snapshots;
    double computation_time_ms;
    int method_used;
    double* energy_cumulative;
    int energy_curve_length;
} PODDecomposition;

/* ============================================================================
 * L1: ROM System Definitions
 * ============================================================================ */

/* LinearROM: x_r' = A_r x_r + B_r u, y = C_r x_r */
typedef struct {
    double** A_r;
    double** B_r;
    double** C_r;
    int r;
    int p;
    int q;
    int n_orig;
    double* x0_r;
    bool stable;
} LinearROM;

/* NonlinearROM: x_r' = f_r(x_r) + g_r(x_r) u */
typedef struct {
    int r;
    int p;
    int n_orig;
    PODBasis* basis;
    double* x_r;
    void (*f_r)(const double* x_r, int r, double* f_out);
    void (*g_r)(const double* x_r, int r, int p, double** g_out);
    void* f_ctx;
    void* g_ctx;
    bool has_input;
    bool has_output;
    double* y_r;
} NonlinearROM;

/* PODOption: All tunable parameters for POD computation. */
typedef struct {
    double energy_threshold;
    int max_modes;
    int min_modes;
    PODTruncationCriterion criterion;
    PODNormalization normalization;
    bool compute_correlation;
    bool save_time_coefficients;
    bool check_orthonormality;
    bool verbose;
    double svd_tolerance;
} PODOption;

/* Matrix: Dense matrix in row-major storage. */
typedef struct {
    double* data;
    int rows;
    int cols;
    bool owns_data;
} Matrix;

/* Vector: Dense vector. */
typedef struct {
    double* data;
    int length;
    bool owns_data;
} Vector;

/* ============================================================================
 * L5: Core POD API — Memory Lifecycle
 * ============================================================================ */

Snapshot*           pod_snapshot_alloc(int spatial_dim);
void                pod_snapshot_free(Snapshot* s);
SnapshotMatrix*     pod_snapshot_matrix_create(int n, int initial_capacity);
void                pod_snapshot_matrix_free(SnapshotMatrix* sm);

PODOption           pod_option_default(void);

PODDecomposition*   pod_compute(const SnapshotMatrix* sm, const PODOption* opt);
void                pod_decomposition_free(PODDecomposition* pd);

PODBasis*           pod_basis_from_svd(const SVDecomposition* svd,
                                       const PODOption* opt);
void                pod_basis_free(PODBasis* basis);

SVDecomposition*    pod_svd_compute(const double** X, int n, int m);
void                pod_svd_free(SVDecomposition* svd);

/* Snapshot collection */
void  pod_snapshot_add(SnapshotMatrix* sm, const double* data, int n, double t);
void  pod_snapshot_add_from_system(SnapshotMatrix* sm,
                                   const double* state, int n, double t);
int   pod_snapshot_uniform_time(SnapshotMatrix* sm,
                                void (*system)(double t, double* state, int n),
                                int n, double t0, double tf, int num_snaps);
void  pod_snapshot_normalize(SnapshotMatrix* sm, PODNormalization norm);

/* Basis operations */
double   pod_energy_captured(const PODBasis* basis, int k);
int      pod_modes_for_energy(const PODBasis* basis, double target);
void     pod_basis_orthogonality_check(const PODBasis* basis, double* max_dev);
double   pod_mode_reconstruct_error(const PODBasis* basis, const double* snap,
                                    int n_modes, double* recon);
void     pod_project_snapshot(const PODBasis* basis, const double* snap,
                              double* coeffs);
void     pod_lift_to_full(const PODBasis* basis, const double* coeffs,
                          double* full_state);

/* ROM construction */
LinearROM*    pod_linear_rom_create(const PODBasis* basis,
                                    const double** A, const double** B,
                                    const double** C, int n, int p, int q);
void          pod_linear_rom_free(LinearROM* rom);
NonlinearROM* pod_nonlinear_rom_create(PODBasis* basis, int p,
                                       void (*f)(const double*, int, double*),
                                       void (*g)(const double*, int, int, double**),
                                       void* f_ctx, void* g_ctx);
void          pod_nonlinear_rom_free(NonlinearROM* rom);

/* ROM simulation */
void  pod_linear_rom_simulate(const LinearROM* rom, const double* u, int u_len,
                              double dt, double* x_out, double* y_out, int* steps);
void  pod_nonlinear_rom_step(NonlinearROM* rom, const double* u,
                             double dt, PODIntegrationMethod method);
void  pod_nonlinear_rom_simulate(NonlinearROM* rom, const double** u, int u_steps,
                                 double dt, PODIntegrationMethod method,
                                 double** x_hist_out, int* n_out);

/* Error analysis */
double  pod_projection_error(const SVDecomposition* svd, int k);
double  pod_pod_error_bound(const SVDecomposition* svd, int k);
double  pod_rom_h2_error(const LinearROM* rom, const double** A, int n);

/* Utilities */
void          pod_print_basis(const PODBasis* basis);
void          pod_print_rom(const LinearROM* rom);
void          pod_print_decomposition(const PODDecomposition* pd);
const char*   pod_truncation_name(PODTruncationCriterion c);
const char*   pod_snapshot_strategy_name(PODSnapshotStrategy s);

/* Method of snapshots (Sirovich, 1987) */
CorrelationMatrix*  pod_correlation_from_snapshots(const SnapshotMatrix* sm);
void                pod_correlation_free(CorrelationMatrix* cm);
PODBasis*           pod_basis_from_correlation(const SnapshotMatrix* sm,
                                               const CorrelationMatrix* cm,
                                               const PODOption* opt);
double**            pod_gram_matrix(const SnapshotMatrix* sm);
void                pod_gram_free(double** G, int m);

#endif /* POD_CORE_H */
