#include "pod_core.h"
#include "pod_snapshot.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * POD Snapshot Collection Implementation
 *
 * Implements all snapshot collection strategies defined in pod_snapshot.h:
 *   - Uniform time sampling
 *   - Impulse/step response
 *   - Random parameter sampling
 *   - Latin Hypercube Sampling (LHS)
 *   - White noise excitation
 *   - Adaptive sampling
 *
 * Each strategy serves different use cases:
 *   - Uniform: baseline, controlled time resolution
 *   - Impulse/Step: linear system identification style
 *   - Random/LHS: parametric ROM construction
 *   - White noise: input-output balanced reduction
 *   - Adaptive: efficient for stiff/multiscale systems
 * ============================================================================ */

/* ============================================================================
 * L5: Uniform Time Sampling
 *
 * Integrates the system dx/dt = f(t, x) from t0 to tf using the
 * specified integration method, recording num_snaps equally spaced snapshots.
 * Each snapshot is the full state vector.
 * ============================================================================ */

int pod_collect_uniform(SnapshotMatrix* sm,
                        void (*system)(double t, const double* x, double* dx, int n),
                        const double* x0, int n,
                        double t0, double tf, int num_snaps,
                        PODIntegrationMethod integ) {
    if (!sm || !system || !x0 || n <= 0 || num_snaps < 2) return 0;
    if (n != sm->n) return 0;

    double dt = (tf - t0) / (double)(num_snaps * 10); /* Fine integration steps */
    double snap_dt = (tf - t0) / (double)(num_snaps - 1);

    double* x = (double*)malloc((size_t)n * sizeof(double));
    double* dx = (double*)malloc((size_t)n * sizeof(double));
    double* k1 = (double*)malloc((size_t)n * sizeof(double));
    double* k2 = (double*)malloc((size_t)n * sizeof(double));
    double* k3 = (double*)malloc((size_t)n * sizeof(double));
    double* k4 = (double*)malloc((size_t)n * sizeof(double));
    double* xtmp = (double*)malloc((size_t)n * sizeof(double));

    for (int i = 0; i < n; i++) x[i] = x0[i];

    double t = t0;
    int snap_idx = 0;
    double next_snap_t = t0;

    while (t < tf - 0.5 * dt && snap_idx < num_snaps) {
        /* Record snapshot if we are at a snapshot time */
        if (t >= next_snap_t - 0.5 * dt) {
            pod_snapshot_add(sm, x, n, t);
            snap_idx++;
            next_snap_t = t0 + snap_idx * snap_dt;
        }

        /* Take integration step */
        switch (integ) {
            case POD_INTEG_EULER:
                system(t, x, dx, n);
                for (int i = 0; i < n; i++)
                    x[i] += dt * dx[i];
                break;
            case POD_INTEG_RK4:
                system(t, x, dx, n);
                for (int i = 0; i < n; i++) k1[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * k1[i];
                system(t + 0.5 * dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k2[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * k2[i];
                system(t + 0.5 * dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k3[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + k3[i];
                system(t + dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k4[i] = dt * dx[i];
                for (int i = 0; i < n; i++)
                    x[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
                break;
            case POD_INTEG_RK2:
                system(t, x, dx, n);
                for (int i = 0; i < n; i++) k1[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + k1[i];
                system(t + dt, xtmp, dx, n);
                for (int i = 0; i < n; i++)
                    x[i] += 0.5 * (k1[i] + dt * dx[i]);
                break;
            default:
                system(t, x, dx, n);
                for (int i = 0; i < n; i++)
                    x[i] += dt * dx[i];
                break;
        }
        t += dt;
    }

    /* Record final snapshot if not already done */
    if (snap_idx < num_snaps) {
        pod_snapshot_add(sm, x, n, tf);
    }

    free(x); free(dx); free(k1); free(k2); free(k3); free(k4); free(xtmp);
    return sm->m;
}

/* ============================================================================
 * L5: Impulse Response Collection
 *
 * For linear system dx/dt = A x + B u, the impulse response from
 * input channel j is the solution with x(0) = B[:, j] and u = 0.
 * This captures the system's natural dynamics excited by each input separately.
 * ============================================================================ */

int pod_collect_impulse(SnapshotMatrix* sm,
                        const double** A, const double** B,
                        int n, int p, double tf, int snaps_per_channel,
                        PODIntegrationMethod integ) {
    if (!sm || !A || !B || n <= 0 || p <= 0 || snaps_per_channel < 2) return 0;
    if (n != sm->n) return 0;
    int total_added = 0;

    for (int ch = 0; ch < p; ch++) {
        /* Initial condition: B column */
        double* x0 = (double*)malloc((size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) x0[i] = B[i][ch];

        /* Define the autonomous system f(t,x) = A x */
        /* Cannot easily pass A; use a wrapper approach — simulate manually */
        double dt = tf / (double)(snaps_per_channel * 5);
        double snap_dt = tf / (double)(snaps_per_channel - 1);
        double* x = (double*)malloc((size_t)n * sizeof(double));
        double* dx = (double*)malloc((size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) x[i] = x0[i];

        double t = 0.0;
        int snap_idx = 0;
        while (t < tf - 0.5 * dt && snap_idx < snaps_per_channel) {
            double next_snap_t = snap_idx * snap_dt;
            if (t >= next_snap_t - 0.5 * dt) {
                pod_snapshot_add(sm, x, n, t);
                snap_idx++;
            }
            /* Euler step */
            for (int i = 0; i < n; i++) {
                dx[i] = 0.0;
                for (int j = 0; j < n; j++)
                    dx[i] += A[i][j] * x[j];
            }
            for (int i = 0; i < n; i++)
                x[i] += dt * dx[i];
            t += dt;
        }
        free(x); free(dx); free(x0);
        total_added += snap_idx;
    }
    (void)integ;
    return total_added;
}

/* ============================================================================
 * L5: Step Response Collection
 * ============================================================================ */

int pod_collect_step(SnapshotMatrix* sm,
                     const double** A, const double** B,
                     int n, int p, double tf, int snaps_per_channel,
                     PODIntegrationMethod integ) {
    if (!sm || !A || !B || n <= 0 || p <= 0) return 0;
    if (n != sm->n) return 0;
    int total_added = 0;
    double dt = tf / (double)(snaps_per_channel * 5);
    double snap_dt = tf / (double)(snaps_per_channel - 1);

    for (int ch = 0; ch < p; ch++) {
        double* x = (double*)calloc((size_t)n, sizeof(double));
        double* dx = (double*)malloc((size_t)n * sizeof(double));
        double t = 0.0;
        int snap_idx = 0;
        while (t < tf - 0.5 * dt && snap_idx < snaps_per_channel) {
            double next_snap_t = snap_idx * snap_dt;
            if (t >= next_snap_t - 0.5 * dt) {
                pod_snapshot_add(sm, x, n, t);
                snap_idx++;
            }
            for (int i = 0; i < n; i++) {
                dx[i] = 0.0;
                for (int j = 0; j < n; j++)
                    dx[i] += A[i][j] * x[j];
                dx[i] += B[i][ch]; /* Unit step on channel ch */
            }
            for (int i = 0; i < n; i++)
                x[i] += dt * dx[i];
            t += dt;
        }
        free(x); free(dx);
        total_added += snap_idx;
    }
    (void)integ;
    return total_added;
}

/* ============================================================================
 * L5: Random Parameter Sampling
 *
 * For parametric PDEs: u(θ) = solve_pde(θ) where θ ∈ parameter_domain.
 * Each sample is a full spatial field from one parameter value.
 * ============================================================================ */

int pod_collect_random_params(SnapshotMatrix* sm,
                              double* (*solve_at_param)(const double* param, int n,
                                                         int param_dim),
                              int n, int param_dim,
                              const double* p_min, const double* p_max,
                              int num_samples) {
    if (!sm || !solve_at_param || n <= 0) return 0;
    if (n != sm->n) return 0;

    for (int s = 0; s < num_samples; s++) {
        /* Sample random parameter in hypercube */
        double* param = (double*)malloc((size_t)param_dim * sizeof(double));
        for (int d = 0; d < param_dim; d++)
            param[d] = p_min[d] + pod_rand_uniform() * (p_max[d] - p_min[d]);

        /* Solve at this parameter point */
        double* state = solve_at_param(param, n, param_dim);
        if (state) {
            pod_snapshot_add(sm, state, n, (double)s);
            free(state);
        }
        free(param);
    }
    return sm->m;
}

/* ============================================================================
 * L5: Latin Hypercube Sampling (LHS)
 *
 * Divides each parameter dimension into num_samples equal-probability
 * intervals and samples one point from each, ensuring better coverage
 * than pure random sampling (McKay, Beckman, Conover, 1979).
 * ============================================================================ */

int pod_collect_lhs_params(SnapshotMatrix* sm,
                           double* (*solve_at_param)(const double* param, int n,
                                                      int param_dim),
                           int n, int param_dim,
                           const double* p_min, const double* p_max,
                           int num_samples) {
    if (!sm || !solve_at_param || n <= 0 || num_samples < 1) return 0;
    if (n != sm->n) return 0;

    /* Generate LHS design: for each dimension, permute the strata */
    int** strata = (int**)malloc((size_t)param_dim * sizeof(int*));
    for (int d = 0; d < param_dim; d++) {
        strata[d] = (int*)malloc((size_t)num_samples * sizeof(int));
        for (int i = 0; i < num_samples; i++) strata[d][i] = i;
        /* Fisher-Yates shuffle */
        for (int i = num_samples - 1; i > 0; i--) {
            int j = rand() % (i + 1);
            int tmp = strata[d][i];
            strata[d][i] = strata[d][j];
            strata[d][j] = tmp;
        }
    }

    for (int s = 0; s < num_samples; s++) {
        double* param = (double*)malloc((size_t)param_dim * sizeof(double));
        for (int d = 0; d < param_dim; d++) {
            double lo = p_min[d] + (p_max[d] - p_min[d]) * strata[d][s] / num_samples;
            double hi = p_min[d] + (p_max[d] - p_min[d]) * (strata[d][s] + 1) / num_samples;
            param[d] = lo + pod_rand_uniform() * (hi - lo);
        }
        double* state = solve_at_param(param, n, param_dim);
        if (state) {
            pod_snapshot_add(sm, state, n, (double)s);
            free(state);
        }
        free(param);
    }

    for (int d = 0; d < param_dim; d++) free(strata[d]);
    free(strata);
    return sm->m;
}

/* ============================================================================
 * L5: White Noise Excitation
 *
 * Drive the system with Gaussian white noise and record the response.
 * For discrete-time: x_{k+1} = A x_k + B w_k, w_k ~ N(0, σ² I)
 * The resulting trajectory explores the reachable subspace.
 * ============================================================================ */

int pod_collect_white_noise(SnapshotMatrix* sm,
                            const double** A, const double** B,
                            int n, int p, double dt, int num_snaps,
                            double noise_std) {
    if (!sm || !A || !B || n <= 0 || p <= 0) return 0;
    if (n != sm->n) return 0;

    double* x = (double*)calloc((size_t)n, sizeof(double));
    double* x_next = (double*)malloc((size_t)n * sizeof(double));
    double* w = (double*)malloc((size_t)p * sizeof(double));

    for (int k = 0; k < num_snaps; k++) {
        pod_snapshot_add(sm, x, n, k * dt);

        /* Generate white noise */
        for (int j = 0; j < p; j++)
            w[j] = noise_std * pod_rand_normal();

        /* x_next = x + dt * (A x + B w) */
        for (int i = 0; i < n; i++) {
            double ax = 0.0, bw = 0.0;
            for (int j = 0; j < n; j++) ax += A[i][j] * x[j];
            for (int j = 0; j < p; j++) bw += B[i][j] * w[j];
            x_next[i] = x[i] + dt * (ax + bw);
        }
        for (int i = 0; i < n; i++) x[i] = x_next[i];
    }

    free(x); free(x_next); free(w);
    return sm->m;
}

/* ============================================================================
 * L5: Adaptive Snapshot Collection
 *
 * Records a snapshot only when the state changes sufficiently.
 * ‖x(t) - x_last‖ > threshold → record snapshot.
 * Efficient for systems with multiple time scales where uniform sampling
 * wastes snapshots on slow dynamics periods.
 * ============================================================================ */

int pod_collect_adaptive(SnapshotMatrix* sm,
                         void (*system)(double t, const double* x, double* dx, int n),
                         const double* x0, int n,
                         double t0, double tf, double dt_max, double threshold,
                         PODIntegrationMethod integ) {
    if (!sm || !system || !x0 || n <= 0) return 0;
    if (n != sm->n) return 0;

    double* x = (double*)malloc((size_t)n * sizeof(double));
    double* x_last = (double*)malloc((size_t)n * sizeof(double));
    double* dx = (double*)malloc((size_t)n * sizeof(double));

    for (int i = 0; i < n; i++) {
        x[i] = x0[i];
        x_last[i] = x0[i];
    }

    /* Record initial */
    pod_snapshot_add(sm, x, n, t0);

    double t = t0;
    while (t < tf) {
        /* Integration step */
        switch (integ) {
            case POD_INTEG_RK4: {
                double *k1 = (double*)malloc((size_t)n * sizeof(double));
                double *k2 = (double*)malloc((size_t)n * sizeof(double));
                double *k3 = (double*)malloc((size_t)n * sizeof(double));
                double *k4 = (double*)malloc((size_t)n * sizeof(double));
                double *xtmp = (double*)malloc((size_t)n * sizeof(double));
                double dt = dt_max;
                system(t, x, dx, n);
                for (int i = 0; i < n; i++) k1[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * k1[i];
                system(t + 0.5 * dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k2[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * k2[i];
                system(t + 0.5 * dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k3[i] = dt * dx[i];
                for (int i = 0; i < n; i++) xtmp[i] = x[i] + k3[i];
                system(t + dt, xtmp, dx, n);
                for (int i = 0; i < n; i++) k4[i] = dt * dx[i];
                for (int i = 0; i < n; i++)
                    x[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
                free(k1); free(k2); free(k3); free(k4); free(xtmp);
                break;
            }
            default:
                system(t, x, dx, n);
                for (int i = 0; i < n; i++)
                    x[i] += dt_max * dx[i];
                break;
        }
        t += dt_max;

        /* Check distance from last recorded snapshot */
        double dist = 0.0;
        for (int i = 0; i < n; i++) {
            double diff = x[i] - x_last[i];
            dist += diff * diff;
        }
        dist = sqrt(dist);

        if (dist > threshold) {
            pod_snapshot_add(sm, x, n, t);
            for (int i = 0; i < n; i++) x_last[i] = x[i];
        }
    }

    free(x); free(x_last); free(dx);
    return sm->m;
}

/* ============================================================================
 * L5: Snapshot Preprocessing
 * ============================================================================ */

void pod_compute_mean(const SnapshotMatrix* sm, double* mean_out) {
    if (!sm || !mean_out) return;
    for (int i = 0; i < sm->n; i++) mean_out[i] = 0.0;
    if (sm->m == 0) return;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            mean_out[i] += sm->snapshots[j][i];
    for (int i = 0; i < sm->n; i++)
        mean_out[i] /= (double)sm->m;
}

void pod_center_snapshots(SnapshotMatrix* sm) {
    if (!sm) return;
    double* mean = (double*)malloc((size_t)sm->n * sizeof(double));
    pod_compute_mean(sm, mean);
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] -= mean[i];
    for (int i = 0; i < sm->n; i++)
        sm->mean[i] = mean[i];
    free(mean);
}

void pod_correlation_compute(const SnapshotMatrix* sm, double** C, int m) {
    if (!sm || !C || m != sm->m) return;
    int n = sm->n;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += sm->snapshots[i][k] * sm->snapshots[j][k];
            C[i][j] = sum;
        }
}

void pod_gram_compute(const SnapshotMatrix* sm, double** G, int n) {
    if (!sm || !G || n != sm->n) return;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < sm->m; k++)
                sum += sm->snapshots[k][i] * sm->snapshots[k][j];
            G[i][j] = sum;
        }
}

void pod_normalize_unit_norm(SnapshotMatrix* sm) {
    if (!sm) return;
    for (int j = 0; j < sm->m; j++) {
        double nrm = 0.0;
        for (int i = 0; i < sm->n; i++)
            nrm += sm->snapshots[j][i] * sm->snapshots[j][i];
        nrm = sqrt(nrm);
        if (nrm < 1e-15) continue;
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] /= nrm;
    }
}

void pod_normalize_zscore(SnapshotMatrix* sm) {
    if (!sm || sm->m < 2) return;
    double* mean = (double*)malloc((size_t)sm->n * sizeof(double));
    pod_compute_mean(sm, mean);
    for (int i = 0; i < sm->n; i++) {
        double var = 0.0;
        for (int j = 0; j < sm->m; j++) {
            double diff = sm->snapshots[j][i] - mean[i];
            var += diff * diff;
        }
        var /= (double)sm->m;
        double std = sqrt(var);
        if (std < 1e-15) continue;
        for (int j = 0; j < sm->m; j++)
            sm->snapshots[j][i] = (sm->snapshots[j][i] - mean[i]) / std;
    }
    free(mean);
}

void pod_normalize_max_abs(SnapshotMatrix* sm) {
    if (!sm) return;
    double max_val = 0.0;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++) {
            double av = fabs(sm->snapshots[j][i]);
            if (av > max_val) max_val = av;
        }
    if (max_val < 1e-15) return;
    for (int j = 0; j < sm->m; j++)
        for (int i = 0; i < sm->n; i++)
            sm->snapshots[j][i] /= max_val;
}

/* ============================================================================
 * L5: Snapshot Quality Metrics
 * ============================================================================ */

double pod_snapshot_coherence(const SnapshotMatrix* sm) {
    if (!sm || sm->m < 2) return 0.0;
    double max_coherence = 0.0;
    for (int i = 0; i < sm->m; i++) {
        double ni = 0.0;
        for (int k = 0; k < sm->n; k++) ni += sm->snapshots[i][k] * sm->snapshots[i][k];
        ni = sqrt(ni);
        if (ni < 1e-15) continue;
        for (int j = i + 1; j < sm->m; j++) {
            double nj = 0.0, dot = 0.0;
            for (int k = 0; k < sm->n; k++) {
                dot += sm->snapshots[i][k] * sm->snapshots[j][k];
                nj += sm->snapshots[j][k] * sm->snapshots[j][k];
            }
            nj = sqrt(nj);
            if (nj < 1e-15) continue;
            double coh = fabs(dot) / (ni * nj);
            if (coh > max_coherence) max_coherence = coh;
        }
    }
    return max_coherence;
}

double pod_snapshot_condition(const SnapshotMatrix* sm) {
    if (!sm || sm->m < 2) return 1.0;
    double** G = pod_gram_matrix(sm);
    int mm = (sm->n < sm->m) ? sm->n : sm->m;
    double* ev = (double*)malloc((size_t)mm * sizeof(double));
    double** evec = pod_mat_alloc(mm, mm);

    /* For Gram matrix G (n×n), extract the top mm eigenvalues via smaller dim */
    if (sm->m < sm->n) {
        /* Use correlation instead */
        pod_mat_free(G, sm->n);
        G = pod_mat_alloc(sm->m, sm->m);
        pod_correlation_compute(sm, G, sm->m);
        pod_eigen_symm((const double**)G, sm->m, ev, evec);
        pod_mat_free(G, sm->m);
    } else {
        pod_eigen_symm((const double**)G, sm->n, ev, evec);
        pod_mat_free(G, sm->n);
    }
    pod_mat_free(evec, mm);

    double cond = 1.0;
    if (ev[0] > 1e-15 && ev[mm - 1] > 1e-15)
        cond = ev[0] / ev[mm - 1];
    free(ev);
    return cond;
}

int pod_snapshot_intrinsic_dim(const SVDecomposition* svd, double threshold) {
    if (!svd || svd->rank == 0) return 0;
    if (svd->S[0] < 1e-15) return 0;
    for (int i = 0; i < svd->rank; i++)
        if (svd->S[i] / svd->S[0] <= threshold)
            return i;
    return svd->rank;
}

double pod_kolmogorov_nwidth(const SVDecomposition* svd, int k) {
    /* d_k = σ_{k+1} */
    if (!svd || k < 0) return -1.0;
    if (k >= svd->rank) return 0.0;
    return svd->S[k];
}

/* ============================================================================
 * L5: Down-sampling and Merging
 * ============================================================================ */

SnapshotMatrix* pod_downsample(const SnapshotMatrix* sm, int target_m) {
    if (!sm || target_m <= 0 || sm->m <= target_m) return NULL;
    SnapshotMatrix* out = pod_snapshot_matrix_create(sm->n, target_m);
    int step = sm->m / target_m;
    if (step < 1) step = 1;
    for (int i = 0; i < sm->m && out->m < target_m; i += step)
        pod_snapshot_add(out, sm->snapshots[i], sm->n, sm->timestamps[i]);
    return out;
}

SnapshotMatrix* pod_merge_snapshots(const SnapshotMatrix* a,
                                    const SnapshotMatrix* b) {
    if (!a || !b) return NULL;
    if (a->n != b->n) return NULL;
    SnapshotMatrix* out = pod_snapshot_matrix_create(a->n, a->m + b->m);
    for (int i = 0; i < a->m; i++)
        pod_snapshot_add(out, a->snapshots[i], a->n, a->timestamps[i]);
    for (int i = 0; i < b->m; i++)
        pod_snapshot_add(out, b->snapshots[i], b->n, b->timestamps[i]);
    return out;
}
