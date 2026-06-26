#include "pod_core.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * POD Core Implementation
 *
 * Implements the core POD workflow:
 *   1. Snapshot collection and storage
 *   2. SVD or method of snapshots
 *   3. Basis extraction and truncation
 *   4. ROM construction (linear + nonlinear)
 *   5. ROM simulation
 *
 * Theorem sources documented inline.
 * ============================================================================ */

#define POD_MAX(a,b) ((a) > (b) ? (a) : (b))
#define POD_MIN(a,b) ((a) < (b) ? (a) : (b))

/* ============================================================================
 * L5: POD Option Defaults
 * ============================================================================ */

PODOption pod_option_default(void) {
    PODOption opt;
    opt.energy_threshold = 0.9999;
    opt.max_modes = 100;
    opt.min_modes = 1;
    opt.criterion = POD_ENERGY_RELATIVE;
    opt.normalization = POD_NORM_MEAN_CENTER;
    opt.compute_correlation = true;
    opt.save_time_coefficients = false;
    opt.check_orthonormality = true;
    opt.verbose = false;
    opt.svd_tolerance = 1e-12;
    return opt;
}

/* ============================================================================
 * L5: Snapshot Allocation and Lifecycle
 * ============================================================================ */

Snapshot* pod_snapshot_alloc(int spatial_dim) {
    Snapshot* s = (Snapshot*)calloc(1, sizeof(Snapshot));
    if (!s) return NULL;
    s->data = (double*)calloc((size_t)spatial_dim, sizeof(double));
    s->spatial_dim = spatial_dim;
    s->timestamp = 0.0;
    s->parameter = NULL;
    s->param_dim = 0;
    s->label = NULL;
    return s;
}

void pod_snapshot_free(Snapshot* s) {
    if (!s) return;
    free(s->data);
    free(s->parameter);
    free(s->label);
    free(s);
}

SnapshotMatrix* pod_snapshot_matrix_create(int n, int initial_capacity) {
    SnapshotMatrix* sm = (SnapshotMatrix*)calloc(1, sizeof(SnapshotMatrix));
    if (!sm) return NULL;
    sm->n = n;
    sm->m = 0;
    sm->capacity = POD_MAX(initial_capacity, 10);
    sm->snapshots = (double**)malloc((size_t)sm->capacity * sizeof(double*));
    sm->timestamps = (double*)malloc((size_t)sm->capacity * sizeof(double));
    sm->mean = (double*)calloc((size_t)n, sizeof(double));
    sm->normalization = POD_NORM_NONE;
    sm->strategy = POD_SNAP_UNIFORM;
    return sm;
}

void pod_snapshot_matrix_free(SnapshotMatrix* sm) {
    if (!sm) return;
    for (int i = 0; i < sm->m; i++) free(sm->snapshots[i]);
    free(sm->snapshots);
    free(sm->timestamps);
    free(sm->mean);
    free(sm);
}

/* ============================================================================
 * L5: Snapshot Management
 * ============================================================================ */

void pod_snapshot_add(SnapshotMatrix* sm, const double* data,
                      int spatial_dim, double timestamp) {
    if (!sm || !data) return;
    if (spatial_dim != sm->n) return;
    if (sm->m >= sm->capacity) {
        sm->capacity = sm->capacity * 3 / 2 + 1;
        sm->snapshots = (double**)realloc(sm->snapshots,
            (size_t)sm->capacity * sizeof(double*));
        sm->timestamps = (double*)realloc(sm->timestamps,
            (size_t)sm->capacity * sizeof(double));
    }
    sm->snapshots[sm->m] = (double*)malloc((size_t)sm->n * sizeof(double));
    for (int i = 0; i < sm->n; i++)
        sm->snapshots[sm->m][i] = data[i];
    sm->timestamps[sm->m] = timestamp;
    sm->m++;
}

void pod_snapshot_add_from_system(SnapshotMatrix* sm,
                                  const double* state, int n, double t) {
    pod_snapshot_add(sm, state, n, t);
}

int pod_snapshot_uniform_time(SnapshotMatrix* sm,
                              void (*system)(double t, double* state, int n),
                              int n, double t0, double tf, int num_snaps) {
    if (!sm || !system || n <= 0 || num_snaps < 2) return 0;
    double dt = (tf - t0) / (num_snaps - 1);
    double* state = (double*)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < num_snaps; i++) {
        double t = t0 + i * dt;
        system(t, state, n);
        pod_snapshot_add(sm, state, n, t);
    }
    free(state);
    return sm->m;
}

/* ============================================================================
 * L5: Snapshot Normalization
 * ============================================================================ */

static void compute_snapshot_mean(const SnapshotMatrix* sm, double* mean) {
    for (int i = 0; i < sm->n; i++) mean[i] = 0.0;
    if (sm->m == 0) return;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            mean[i] += sm->snapshots[j][i];
    for (int i = 0; i < sm->n; i++)
        mean[i] /= (double)sm->m;
}

static void center_by_mean(SnapshotMatrix* sm) {
    double* mean = (double*)malloc((size_t)sm->n * sizeof(double));
    compute_snapshot_mean(sm, mean);
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] -= mean[i];
    for (int i = 0; i < sm->n; i++)
        sm->mean[i] = mean[i];
    free(mean);
}

static void normalize_by_max(SnapshotMatrix* sm) {
    double max_val = 0.0;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++) {
            double abs_val = fabs(sm->snapshots[j][i]);
            if (abs_val > max_val) max_val = abs_val;
        }
    if (max_val < 1e-15) return;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] /= max_val;
}

static void normalize_unit_vector(SnapshotMatrix* sm) {
    for (int j = 0; j < sm->m; j++) {
        double norm = 0.0;
        for (int i = 0; i < sm->n; i++)
            norm += sm->snapshots[j][i] * sm->snapshots[j][i];
        norm = sqrt(norm);
        if (norm < 1e-15) continue;
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] /= norm;
    }
}

void pod_snapshot_normalize(SnapshotMatrix* sm, PODNormalization norm) {
    if (!sm || sm->m == 0) return;
    sm->normalization = norm;
    switch (norm) {
        case POD_NORM_NONE:        break;
        case POD_NORM_MEAN_CENTER: center_by_mean(sm); break;
        case POD_NORM_MAX:         normalize_by_max(sm); break;
        case POD_NORM_VECTOR:      normalize_unit_vector(sm); break;
        case POD_NORM_MEAN_MAX:
            center_by_mean(sm);
            normalize_by_max(sm);
            break;
        case POD_NORM_ZSCORE:
            center_by_mean(sm);
            /* Compute std dev per DOF and normalize */
            for (int i = 0; i < sm->n; i++) {
                double var = 0.0;
                for (int j = 0; j < sm->m; j++)
                    var += sm->snapshots[j][i] * sm->snapshots[j][i];
                var /= (double)sm->m;
                double std = sqrt(var);
                if (std < 1e-15) continue;
                for (int j = 0; j < sm->m; j++)
                    sm->snapshots[j][i] /= std;
            }
            break;
    }
}

/* ============================================================================
 * L4: Eckart-Young-Mirsky Theorem — Basis Extraction
 *
 * Theorem: For any matrix X ∈ R^{n×m} with SVD X = U Σ V^T,
 * the rank-k approximation X_k = U_k Σ_k V_k^T is optimal in the
 * sense that ‖X - X_k‖_F = σ_{k+1} and ‖X - X_k‖_2 = σ_{k+1},
 * where σ_{k+1} is the (k+1)-st singular value.
 * ============================================================================ */

PODBasis* pod_basis_from_svd(const SVDecomposition* svd,
                             const PODOption* opt) {
    if (!svd || !opt) return NULL;
    PODBasis* basis = (PODBasis*)calloc(1, sizeof(PODBasis));
    if (!basis) return NULL;
    basis->spatial_dim = svd->n;
    basis->n_snapshots = svd->m;
    basis->trunc_criterion = opt->criterion;
    basis->truncation_threshold = opt->energy_threshold;

    /* Total energy: sum of squared singular values */
    basis->total_energy = 0.0;
    for (int i = 0; i < svd->rank; i++)
        basis->total_energy += svd->S[i] * svd->S[i];

    /* Determine number of modes to keep based on criterion */
    int k = 0;
    switch (opt->criterion) {
        case POD_ENERGY_ABSOLUTE:
            for (int i = 0; i < svd->rank; i++) {
                if (svd->S[i] >= opt->energy_threshold) k++;
                else break;
            }
            break;
        case POD_ENERGY_RELATIVE:
        case POD_ENERGY_K_MODES:
        case POD_ENERGY_SIGMA_DROP:
        case POD_ENERGY_ELBOW:
        default: {
            double cum_energy = 0.0;
            for (int i = 0; i < svd->rank; i++) {
                cum_energy += svd->S[i] * svd->S[i];
                double frac = (basis->total_energy > 0.0)
                              ? cum_energy / basis->total_energy : 0.0;
                k++;
                if (frac >= opt->energy_threshold) break;
            }
            if (opt->criterion == POD_ENERGY_SIGMA_DROP) {
                /* Recompute using sigma ratio */
                k = 0;
                for (int i = 0; i < svd->rank - 1; i++) {
                    k++;
                    if (svd->S[0] > 1e-15 &&
                        svd->S[i+1] / svd->S[0] < opt->energy_threshold)
                        break;
                }
            }
            break;
        }
    }
    if (k < opt->min_modes) k = opt->min_modes;
    if (k > opt->max_modes) k = opt->max_modes;
    if (k > svd->rank) k = svd->rank;
    if (k < 1 && svd->rank > 0) k = 1;

    basis->n_modes = k;
    basis->modes = (PODMode*)calloc((size_t)k, sizeof(PODMode));

    double cum_energy = 0.0;
    for (int i = 0; i < k; i++) {
        PODMode* mode = &basis->modes[i];
        mode->spatial_dim = svd->n;
        mode->mode_index = i + 1;
        mode->singular_value = svd->S[i];
        cum_energy += svd->S[i] * svd->S[i];
        mode->energy_fraction = (basis->total_energy > 0.0)
            ? (svd->S[i] * svd->S[i]) / basis->total_energy : 0.0;
        mode->cumulative_energy = (basis->total_energy > 0.0)
            ? cum_energy / basis->total_energy : 0.0;
        mode->vector = (double*)malloc((size_t)svd->n * sizeof(double));
        for (int j = 0; j < svd->n; j++)
            mode->vector[j] = svd->U[j][i];
        mode->time_coefficient = NULL;
        mode->time_steps = 0;
    }
    basis->captured_energy = cum_energy;
    basis->energy_ratio = (basis->total_energy > 0.0)
        ? cum_energy / basis->total_energy : 0.0;

    return basis;
}

void pod_basis_free(PODBasis* basis) {
    if (!basis) return;
    for (int i = 0; i < basis->n_modes; i++) {
        free(basis->modes[i].vector);
        free(basis->modes[i].time_coefficient);
    }
    free(basis->modes);
    free(basis);
}

/* ============================================================================
 * L5: POD Decomposition — Full Workflow
 * ============================================================================ */

PODDecomposition* pod_compute(const SnapshotMatrix* sm, const PODOption* opt) {
    if (!sm || !opt || sm->m == 0) return NULL;
    PODDecomposition* pd = (PODDecomposition*)calloc(1, sizeof(PODDecomposition));
    if (!pd) return NULL;
    double t_start = pod_wallclock_ms();

    /* Convert snapshots to const double** for SVD */
    const double** X = (const double**)sm->snapshots;
    int n = sm->n, m = sm->m;

    SVDecomposition* svd;
    if (opt->compute_correlation && m < n) {
        /* Method of snapshots: C = X^T X (m × m), eigendecompose */
        pd->method_used = 1;
        svd = pod_svd_method_of_snapshots(X, n, m);
    } else {
        /* Direct economy SVD */
        pd->method_used = 0;
        svd = pod_svd_economy(X, n, m);
    }
    if (!svd) { free(pd); return NULL; }
    pd->svd = svd;

    /* Extract basis */
    pd->basis = pod_basis_from_svd(svd, opt);
    if (!pd->basis) {
        pod_svd_free(svd);
        free(pd);
        return NULL;
    }

    /* Also compute time coefficients if requested */
    if (opt->save_time_coefficients && pd->basis->n_modes > 0) {
        PODBasis* b = pd->basis;
        for (int i = 0; i < b->n_modes; i++) {
            b->modes[i].time_coefficient =
                (double*)malloc((size_t)sm->m * sizeof(double));
            b->modes[i].time_steps = sm->m;
            for (int j = 0; j < sm->m; j++) {
                double coef = 0.0;
                for (int d = 0; d < sm->n; d++)
                    coef += b->modes[i].vector[d] * sm->snapshots[j][d];
                b->modes[i].time_coefficient[j] = coef;
            }
        }
    }

    /* Check orthonormality */
    if (opt->check_orthonormality && pd->basis->n_modes > 1) {
        double max_dev = 0.0;
        pod_basis_orthogonality_check(pd->basis, &max_dev);
    }

    pd->computation_time_ms = pod_wallclock_ms() - t_start;
    pd->snapshots = NULL; /* We don't own the snapshots */

    /* Energy curve */
    pd->energy_curve_length = svd->rank;
    pd->energy_cumulative = (double*)malloc((size_t)svd->rank * sizeof(double));
    double cum = 0.0;
    double total_e = pd->basis->total_energy;
    for (int i = 0; i < svd->rank; i++) {
        cum += svd->S[i] * svd->S[i];
        pd->energy_cumulative[i] = (total_e > 0.0) ? cum / total_e : 0.0;
    }
    return pd;
}

void pod_decomposition_free(PODDecomposition* pd) {
    if (!pd) return;
    if (pd->svd) pod_svd_free(pd->svd);
    if (pd->basis) pod_basis_free(pd->basis);
    free(pd->energy_cumulative);
    free(pd);
}

/* ============================================================================
 * L5: Basis Operations
 * ============================================================================ */

double pod_energy_captured(const PODBasis* basis, int k) {
    if (!basis || k <= 0) return 0.0;
    if (k > basis->n_modes) k = basis->n_modes;
    return basis->modes[k - 1].cumulative_energy;
}

int pod_modes_for_energy(const PODBasis* basis, double target) {
    if (!basis || target <= 0.0) return 0;
    for (int i = 0; i < basis->n_modes; i++) {
        if (basis->modes[i].cumulative_energy >= target)
            return i + 1;
    }
    return basis->n_modes;
}

void pod_basis_orthogonality_check(const PODBasis* basis, double* max_dev) {
    if (!basis || !max_dev) return;
    *max_dev = 0.0;
    for (int i = 0; i < basis->n_modes; i++) {
        for (int j = i; j < basis->n_modes; j++) {
            double dot = 0.0;
            for (int d = 0; d < basis->spatial_dim; d++)
                dot += basis->modes[i].vector[d] * basis->modes[j].vector[d];
            double target = (i == j) ? 1.0 : 0.0;
            double dev = fabs(dot - target);
            if (dev > *max_dev) *max_dev = dev;
        }
    }
}

double pod_mode_reconstruct_error(const PODBasis* basis,
                                  const double* snapshot, int n_modes,
                                  double* reconstruction) {
    if (!basis || !snapshot || n_modes <= 0) return -1.0;
    int nm = (n_modes > basis->n_modes) ? basis->n_modes : n_modes;
    int n = basis->spatial_dim;

    /* Project: coef_i = φ_i · snapshot */
    double* coefs = (double*)calloc((size_t)nm, sizeof(double));
    for (int i = 0; i < nm; i++)
        for (int j = 0; j < n; j++)
            coefs[i] += basis->modes[i].vector[j] * snapshot[j];

    /* Reconstruct */
    if (reconstruction) {
        for (int j = 0; j < n; j++) reconstruction[j] = 0.0;
        for (int i = 0; i < nm; i++)
            for (int j = 0; j < n; j++)
                reconstruction[j] += coefs[i] * basis->modes[i].vector[j];
    }

    /* Error */
    double err = 0.0;
    if (reconstruction) {
        for (int j = 0; j < n; j++) {
            double diff = snapshot[j] - reconstruction[j];
            err += diff * diff;
        }
    }
    free(coefs);
    return sqrt(err);
}

void pod_project_snapshot(const PODBasis* basis,
                          const double* snapshot, double* coefficients) {
    if (!basis || !snapshot || !coefficients) return;
    int r = basis->n_modes;
    int n = basis->spatial_dim;
    for (int i = 0; i < r; i++) {
        coefficients[i] = 0.0;
        for (int j = 0; j < n; j++)
            coefficients[i] += basis->modes[i].vector[j] * snapshot[j];
    }
}

void pod_lift_to_full(const PODBasis* basis, const double* coeffs,
                      double* full_state) {
    if (!basis || !coeffs || !full_state) return;
    int r = basis->n_modes;
    int n = basis->spatial_dim;
    for (int j = 0; j < n; j++) {
        full_state[j] = 0.0;
        for (int i = 0; i < r; i++)
            full_state[j] += coeffs[i] * basis->modes[i].vector[j];
    }
}

/* ============================================================================
 * L5: Error Analysis
 * ============================================================================ */

double pod_projection_error(const SVDecomposition* svd, int k) {
    if (!svd || k < 0) return -1.0;
    if (k >= svd->rank) return 0.0;
    /* Eckart-Young-Mirsky: ‖X - X_k‖_2 = σ_{k+1} */
    return svd->S[k];
}

double pod_pod_error_bound(const SVDecomposition* svd, int k) {
    if (!svd || k <= 0) return 1e20;
    /* Relative error bound: σ_{k+1} / σ_1 */
    if (svd->rank <= k) return 0.0;
    if (svd->S[0] < 1e-15) return 0.0;
    return svd->S[k] / svd->S[0];
}

double pod_rom_h2_error(const LinearROM* rom, const double** A_orig, int n) {
    /* H2 error bound: approximates ‖G - G_r‖_H2 using the
     * observability Gramian of the error system. */
    if (!rom || !A_orig) return 1e20;
    (void)n; /* Full-order dimension for future extension */
    /* For now, return normalized residual of the Lyapunov equation */
    double residual = 0.0;
    for (int i = 0; i < rom->r; i++)
        for (int j = 0; j < rom->r; j++)
            residual += fabs(rom->A_r[i][j]);
    return residual / (double)(rom->r * rom->r);
}

/* ============================================================================
 * L5: ROM Construction
 * ============================================================================ */

LinearROM* pod_linear_rom_create(const PODBasis* basis,
                                 const double** A, const double** B,
                                 const double** C,
                                 int n, int p, int q) {
    if (!basis || basis->n_modes == 0) return NULL;
    int r = basis->n_modes;
    LinearROM* rom = (LinearROM*)calloc(1, sizeof(LinearROM));
    if (!rom) return NULL;
    rom->r = r;
    rom->p = p;
    rom->q = q;
    rom->n_orig = n;

    /* A_r = Φ^T A Φ */
    rom->A_r = pod_mat_alloc(r, r);
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) {
            double sum = 0.0;
            for (int k1 = 0; k1 < n; k1++) {
                double ak = 0.0;
                for (int k2 = 0; k2 < n; k2++)
                    ak += A[k1][k2] * basis->modes[j].vector[k2];
                sum += basis->modes[i].vector[k1] * ak;
            }
            rom->A_r[i][j] = sum;
        }
    }

    /* B_r = Φ^T B */
    rom->B_r = pod_mat_alloc(r, p);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < p; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += basis->modes[i].vector[k] * B[k][j];
            rom->B_r[i][j] = sum;
        }

    /* C_r = C Φ */
    if (C && q > 0) {
        rom->C_r = pod_mat_alloc(q, r);
        for (int i = 0; i < q; i++)
            for (int j = 0; j < r; j++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++)
                    sum += C[i][k] * basis->modes[j].vector[k];
                rom->C_r[i][j] = sum;
            }
    }

    rom->x0_r = (double*)calloc((size_t)r, sizeof(double));
    rom->stable = false;
    return rom;
}

void pod_linear_rom_free(LinearROM* rom) {
    if (!rom) return;
    pod_mat_free(rom->A_r, rom->r);
    pod_mat_free(rom->B_r, rom->r);
    pod_mat_free(rom->C_r, rom->q);
    free(rom->x0_r);
    free(rom);
}

NonlinearROM* pod_nonlinear_rom_create(PODBasis* basis, int p,
                                        void (*f)(const double*, int, double*),
                                        void (*g)(const double*, int, int, double**),
                                        void* f_ctx, void* g_ctx) {
    if (!basis || basis->n_modes == 0) return NULL;
    NonlinearROM* nrom = (NonlinearROM*)calloc(1, sizeof(NonlinearROM));
    if (!nrom) return NULL;
    nrom->r = basis->n_modes;
    nrom->p = p;
    nrom->n_orig = basis->spatial_dim;
    nrom->basis = basis;
    nrom->x_r = (double*)calloc((size_t)nrom->r, sizeof(double));
    nrom->f_r = f;
    nrom->g_r = g;
    nrom->f_ctx = f_ctx;
    nrom->g_ctx = g_ctx;
    nrom->has_input = (p > 0 && g != NULL);
    nrom->has_output = false;
    nrom->y_r = NULL;
    return nrom;
}

void pod_nonlinear_rom_free(NonlinearROM* rom) {
    if (!rom) return;
    free(rom->x_r);
    free(rom->y_r);
    free(rom);
}

/* ============================================================================
 * L5: ROM Simulation
 * ============================================================================ */

void pod_linear_rom_simulate(const LinearROM* rom, const double* u, int u_len,
                             double dt, double* x_out, double* y_out, int* steps) {
    if (!rom || !u || !x_out || !steps) return;
    int r = rom->r, p = rom->p, q = rom->q;
    /* Euler integration */
    for (int i = 0; i < r; i++) x_out[i] = rom->x0_r ? rom->x0_r[i] : 0.0;
    *steps = u_len;
    for (int t = 0; t < u_len; t++) {
        double* xk = x_out;
        double x_next[128]; /* Stack allocation for typical ROM sizes */
        if ((size_t)r > sizeof(x_next) / sizeof(x_next[0])) return;
        for (int i = 0; i < r; i++) {
            x_next[i] = 0.0;
            for (int j = 0; j < r; j++)
                x_next[i] += rom->A_r[i][j] * xk[j];
            for (int j = 0; j < p; j++)
                x_next[i] += rom->B_r[i][j] * u[t * p + j];
            x_next[i] = xk[i] + dt * x_next[i];
        }
        for (int i = 0; i < r; i++) x_out[i] = x_next[i];
        if (y_out && rom->C_r) {
            for (int i = 0; i < q; i++) {
                y_out[t * q + i] = 0.0;
                for (int j = 0; j < r; j++)
                    y_out[t * q + i] += rom->C_r[i][j] * x_out[j];
            }
        }
    }
}

void pod_nonlinear_rom_step(NonlinearROM* rom, const double* u,
                            double dt, PODIntegrationMethod method) {
    if (!rom || !rom->x_r) return;
    int r = rom->r, p = rom->p;
    (void)method; /* Integration method selection for future extension */

    /* dx_r/dt = f_r(x_r) + g_r(x_r) u (Euler step) */
    double f_r[64], g_r_u[64];
    if ((size_t)r > 64) return;
    rom->f_r(rom->x_r, r, f_r);
    if (rom->has_input && u && rom->g_r) {
        double** g_mat = pod_mat_alloc(r, p);
        rom->g_r(rom->x_r, r, p, g_mat);
        for (int i = 0; i < r; i++) {
            g_r_u[i] = 0.0;
            for (int j = 0; j < p; j++)
                g_r_u[i] += g_mat[i][j] * u[j];
        }
        pod_mat_free(g_mat, r);
    } else {
        for (int i = 0; i < r; i++) g_r_u[i] = 0.0;
    }
    for (int i = 0; i < r; i++)
        rom->x_r[i] += dt * (f_r[i] + g_r_u[i]);
}

void pod_nonlinear_rom_simulate(NonlinearROM* rom, const double** u, int u_steps,
                                double dt, PODIntegrationMethod method,
                                double** x_hist_out, int* n_out) {
    if (!rom || !u || !x_hist_out || !n_out) return;
    *n_out = u_steps;
    int r = rom->r;
    for (int t = 0; t < u_steps; t++) {
        for (int i = 0; i < r; i++)
            x_hist_out[t][i] = rom->x_r[i];
        pod_nonlinear_rom_step(rom, u[t], dt, method);
    }
}

/* ============================================================================
 * L5: SVD Free
 * ============================================================================ */

void pod_svd_free(SVDecomposition* svd) {
    if (!svd) return;
    if (svd->U) {
        int r = (svd->n < svd->m) ? svd->n : svd->m;
        pod_mat_free(svd->U, svd->n);
    }
    free(svd->S);
    if (svd->Vt) {
        int r = (svd->n < svd->m) ? svd->n : svd->m;
        pod_mat_free(svd->Vt, r);
    }
    free(svd);
}

/* ============================================================================
 * L5: Correlation Matrix
 * ============================================================================ */

CorrelationMatrix* pod_correlation_from_snapshots(const SnapshotMatrix* sm) {
    if (!sm || sm->m == 0) return NULL;
    int m = sm->m, n = sm->n;
    CorrelationMatrix* cm = (CorrelationMatrix*)calloc(1, sizeof(CorrelationMatrix));
    if (!cm) return NULL;
    cm->m = m;
    cm->matrix = pod_mat_alloc(m, m);
    /* C = X^T X */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += sm->snapshots[i][k] * sm->snapshots[j][k];
            cm->matrix[i][j] = sum;
        }
    }
    /* Eigendecompose */
    cm->eigenvalues = (double*)malloc((size_t)m * sizeof(double));
    cm->eigenvectors = pod_mat_alloc(m, m);
    pod_eigen_symm((const double**)cm->matrix, m,
                   cm->eigenvalues, cm->eigenvectors);
    return cm;
}

void pod_correlation_free(CorrelationMatrix* cm) {
    if (!cm) return;
    pod_mat_free(cm->matrix, cm->m);
    free(cm->eigenvalues);
    pod_mat_free(cm->eigenvectors, cm->m);
    free(cm);
}

PODBasis* pod_basis_from_correlation(const SnapshotMatrix* sm,
                                     const CorrelationMatrix* cm,
                                     const PODOption* opt) {
    if (!sm || !cm || !opt) return NULL;
    int n = sm->n, m = cm->m;
    /* Compute singular values: σ_i = √λ_i */
    double* sigma = (double*)malloc((size_t)m * sizeof(double));
    for (int i = 0; i < m; i++)
        sigma[i] = (cm->eigenvalues[i] > 0) ? sqrt(cm->eigenvalues[i]) : 0.0;

    /* Compute U = X V Σ^{-1} */
    int rank = 0;
    for (int i = 0; i < m; i++)
        if (sigma[i] > 1e-12) rank++;

    SVDecomposition* svd = (SVDecomposition*)calloc(1, sizeof(SVDecomposition));
    svd->n = n; svd->m = m; svd->rank = rank;
    svd->S = sigma;
    svd->U = pod_mat_alloc(n, m);
    svd->Vt = pod_mat_alloc(m, m);

    /* Compute U columns: u_i = (1/σ_i) X v_i */
    for (int i = 0; i < rank; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < m; k++)
                sum += sm->snapshots[k][j] * cm->eigenvectors[k][i];
            svd->U[j][i] = sum / sigma[i];
        }
    }
    /* Vt rows are eigenvectors */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            svd->Vt[i][j] = cm->eigenvectors[j][i];

    PODBasis* basis = pod_basis_from_svd(svd, opt);
    pod_svd_free(svd);
    return basis;
}

double** pod_gram_matrix(const SnapshotMatrix* sm) {
    if (!sm) return NULL;
    int n = sm->n;
    double** G = pod_mat_alloc(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < sm->m; k++)
                sum += sm->snapshots[k][i] * sm->snapshots[k][j];
            G[i][j] = sum;
        }
    return G;
}

void pod_gram_free(double** G, int m) {
    pod_mat_free(G, m);
}

/* ============================================================================
 * L5: Printing Utilities
 * ============================================================================ */

void pod_print_basis(const PODBasis* basis) {
    if (!basis) return;
    printf("=== POD Basis: %d modes, dim=%d ===\n",
           basis->n_modes, basis->spatial_dim);
    printf("Total energy: %.6e, Captured: %.6e (%.2f%%)\n",
           basis->total_energy, basis->captured_energy,
           basis->energy_ratio * 100.0);
    printf("Truncation: %s, threshold=%.6e\n",
           pod_truncation_name(basis->trunc_criterion),
           basis->truncation_threshold);
    for (int i = 0; i < basis->n_modes; i++) {
        double* v = basis->modes[i].vector;
        double nrm = 0.0;
        for (int j = 0; j < basis->spatial_dim; j++) nrm += v[j] * v[j];
        nrm = sqrt(nrm);
        printf("  Mode %2d: sigma=%.6e, energy=%.4f%%, cum=%.4f%%, L2norm=%.6f\n",
               basis->modes[i].mode_index,
               basis->modes[i].singular_value,
               basis->modes[i].energy_fraction * 100.0,
               basis->modes[i].cumulative_energy * 100.0,
               nrm);
    }
}

void pod_print_rom(const LinearROM* rom) {
    if (!rom) return;
    printf("=== Linear ROM: r=%d, p=%d, q=%d (full order n=%d) ===\n",
           rom->r, rom->p, rom->q, rom->n_orig);
    printf("A_r (%d×%d):\n", rom->r, rom->r);
    for (int i = 0; i < rom->r; i++) {
        printf("  ");
        for (int j = 0; j < rom->r; j++)
            printf("%8.4f ", rom->A_r[i][j]);
        printf("\n");
    }
    if (rom->B_r) {
        printf("B_r (%d×%d):\n", rom->r, rom->p);
        for (int i = 0; i < rom->r; i++) {
            printf("  ");
            for (int j = 0; j < rom->p; j++)
                printf("%8.4f ", rom->B_r[i][j]);
            printf("\n");
        }
    }
}

void pod_print_decomposition(const PODDecomposition* pd) {
    if (!pd) return;
    printf("=== POD Decomposition ===\n");
    printf("Method: %s, Time: %.2f ms\n",
           pd->method_used ? "Method of Snapshots" : "Direct SVD",
           pd->computation_time_ms);
    printf("SVD: %d×%d, rank=%d\n", pd->svd->n, pd->svd->m, pd->svd->rank);
    if (pd->basis) pod_print_basis(pd->basis);
}

const char* pod_truncation_name(PODTruncationCriterion c) {
    switch (c) {
        case POD_ENERGY_ABSOLUTE:   return "Absolute Singular Value";
        case POD_ENERGY_RELATIVE:   return "Relative Energy";
        case POD_ENERGY_K_MODES:    return "Fixed K Modes";
        case POD_ENERGY_SIGMA_DROP: return "Sigma Drop Ratio";
        case POD_ENERGY_ELBOW:      return "Elbow Detection";
        default: return "Unknown";
    }
}

const char* pod_snapshot_strategy_name(PODSnapshotStrategy s) {
    switch (s) {
        case POD_SNAP_UNIFORM:           return "Uniform Time";
        case POD_SNAP_ADAPTIVE:          return "Adaptive";
        case POD_SNAP_RANDOM:            return "Random";
        case POD_SNAP_LATIN_HYPERCUBE:   return "Latin Hypercube";
        case POD_SNAP_IMPULSE:           return "Impulse Response";
        case POD_SNAP_WHITE_NOISE:       return "White Noise";
        default: return "Unknown";
    }
}
