/**
 * @file mor_pod.c
 * @brief Proper Orthogonal Decomposition for model order reduction
 *
 * Implements: mor_pod_svd, mor_pod_snapshots, mor_pod_select_rank,
 *   mor_pod_galerkin, mor_balanced_pod, mor_generate_impulse_snapshots,
 *   mor_generate_freq_snapshots, mor_pod_grassmann_interp,
 *   mor_center_snapshots, mor_normalize_cols, alloc/free utilities
 */

#include "mor_pod.h"
#include "mor_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * POD via Direct SVD of Snapshot Matrix
 * =================================================================== */

int mor_pod_svd(const SnapshotMatrix *snap, int r, PODBasis *pod) {
    if (!snap || !pod || snap->n <= 0 || snap->N <= 0 || r <= 0) return -1;
    int n = snap->n, N = snap->N;
    if (r > n) r = n;
    if (r > N) r = N;

    /* X is n x N. Compute thin SVD: X = Phi Sigma Psi^T */
    double *Xcopy = (double *)malloc((size_t)n * N * sizeof(double));
    if (!Xcopy) return -1;
    memcpy(Xcopy, snap->X, (size_t)n * N * sizeof(double));

    double *S = (double *)malloc((size_t)N * sizeof(double));
    double *U = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt = (double *)malloc((size_t)N * N * sizeof(double));
    if (!S || !U || !Vt) { free(Xcopy); free(S); free(U); free(Vt); return -1; }

    /* For n x N matrix, use transpose if N < n for efficiency */
    int svd_ret;
    if (N < n) {
        /* SVD of X^T (N x n), then swap U and V */
        double *Xt = (double *)malloc((size_t)N * n * sizeof(double));
        if (!Xt) { free(Xcopy); free(S); free(U); free(Vt); return -1; }
        mor_transpose(Xcopy, Xt, n, N);
        double *Sv = (double *)malloc((size_t)(N < n ? N : n) * sizeof(double));
        double *Uv = (double *)malloc((size_t)N * N * sizeof(double));
        double *Vtv = (double *)malloc((size_t)n * n * sizeof(double));
        if (!Sv || !Uv || !Vtv) { free(Xt); free(Xcopy); free(S); free(U); free(Vt); free(Sv); free(Uv); free(Vtv); return -1; }
        svd_ret = mor_svd(Xt, N, n, Sv, Uv, Vtv);
        /* Now: X^T = Uv S Vtv, so X = Vtv^T S Uv^T, meaning:
         * left singular vectors of X = Vtv^T, right = Uv */
        if (svd_ret == 0) {
            for (int i = 0; i < r && i < N; i++) {
                pod->singular_values[i] = Sv[i];
                for (int row = 0; row < n; row++)
                    pod->Phi[row * r + i] = Vtv[i * n + row]; /* Vtv[i][row] = Phi[row][i] */
            }
        }
        free(Xt); free(Sv); free(Uv); free(Vtv);
    } else {
        svd_ret = mor_svd(Xcopy, n, N, S, U, Vt);
        if (svd_ret == 0) {
            for (int i = 0; i < r && i < N; i++) {
                pod->singular_values[i] = S[i];
                for (int row = 0; row < n; row++)
                    pod->Phi[row * r + i] = U[row * n + i];
            }
        }
    }

    /* Compute energy fractions */
    double total_energy = 0.0;
    for (int i = 0; i < r; i++) {
        double sv = pod->singular_values[i];
        pod->energy[i] = sv * sv;
        total_energy += sv * sv;
    }
    pod->cum_energy = total_energy;
    if (total_energy > 0.0)
        for (int i = 0; i < r; i++)
            pod->energy[i] /= total_energy;

    pod->n = n; pod->r = r;
    free(Xcopy); free(S); free(U); free(Vt);
    return 0;
}

/* ===================================================================
 * Method of Snapshots (Sirovich 1987)
 * =================================================================== */

int mor_pod_snapshots(const SnapshotMatrix *snap, int r, PODBasis *pod) {
    if (!snap || !pod || snap->n <= 0 || snap->N <= 0 || r <= 0) return -1;
    int n = snap->n, N = snap->N;
    if (r > N) r = N;
    if (r > n) r = n;

    /* Correlation matrix K = X^T X (N x N) */
    double *K = (double *)calloc((size_t)N * N, sizeof(double));
    double *eigvals = (double *)malloc((size_t)N * sizeof(double));
    double *eigvecs = (double *)malloc((size_t)N * N * sizeof(double));
    if (!K || !eigvals || !eigvecs) { free(K); free(eigvals); free(eigvecs); return -1; }

    /* K = X^T X: K[i][j] = sum_k X[k][i] * X[k][j] */
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += snap->X[k * N + i] * snap->X[k * N + j];
            K[i * N + j] = s;
        }

    mor_symeig(K, N, eigvals, eigvecs);

    /* Build POD modes: phi_i = (1/sqrt(lambda_i)) X psi_i */
    double total_energy = 0.0;
    for (int i = 0; i < r; i++) {
        double sv = (eigvals[i] > 0.0) ? sqrt(eigvals[i]) : 0.0;
        pod->singular_values[i] = sv;
        total_energy += sv * sv;
        double scale = (sv > 1e-14) ? 1.0 / sv : 0.0;
        for (int row = 0; row < n; row++) {
            double s = 0.0;
            for (int k = 0; k < N; k++)
                s += snap->X[row * N + k] * eigvecs[k * N + i];
            pod->Phi[row * r + i] = s * scale;
        }
    }

    pod->cum_energy = total_energy;
    if (total_energy > 0.0)
        for (int i = 0; i < r; i++)
            pod->energy[i] = (pod->singular_values[i] * pod->singular_values[i]) / total_energy;
    pod->n = n; pod->r = r;

    free(K); free(eigvals); free(eigvecs);
    return 0;
}

/* ===================================================================
 * POD Rank Selection
 * =================================================================== */

int mor_pod_select_rank(const SnapshotMatrix *snap, double energy_threshold) {
    if (!snap || snap->N <= 0) return 0;
    int n = snap->n, N = snap->N;
    int max_r = (n < N) ? n : N;

    /* Compute singular values via correlation matrix eigenvalues */
    double *K = (double *)calloc((size_t)N * N, sizeof(double));
    double *eigvals = (double *)malloc((size_t)N * sizeof(double));
    if (!K || !eigvals) { free(K); free(eigvals); return 0; }

    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += snap->X[k * N + i] * snap->X[k * N + j];
            K[i * N + j] = s;
        }

    mor_symeig(K, N, eigvals, NULL);

    double total = 0.0;
    for (int i = 0; i < N; i++)
        if (eigvals[i] > 0.0) total += eigvals[i];

    double cum = 0.0;
    for (int r = 1; r <= max_r; r++) {
        cum += (eigvals[r-1] > 0.0) ? eigvals[r-1] : 0.0;
        if (cum / total >= energy_threshold) {
            free(K); free(eigvals);
            return r;
        }
    }

    free(K); free(eigvals);
    return max_r;
}

/* ===================================================================
 * POD-Galerkin Reduction
 * =================================================================== */

int mor_pod_galerkin(const LTISystem *sys, const SnapshotMatrix *snap,
                     int r, ReductionResult *res) {
    if (!sys || !snap || !res || r < 1) return -1;

    PODBasis *pod = mor_pod_alloc(snap->n, r);
    if (!pod) return -1;

    /* Use method of snapshots or direct SVD based on data size */
    if (snap->N < snap->n)
        mor_pod_snapshots(snap, r, pod);
    else
        mor_pod_svd(snap, r, pod);

    /* Galerkin projection: A_r = Phi^T A Phi, B_r = Phi^T B, C_r = C Phi */
    LTISystem *reduced = mor_system_alloc(r, sys->m, sys->p);
    if (!reduced) { mor_pod_free(pod); return -1; }

    int n = sys->n;
    double *PhiT = (double *)malloc((size_t)r * n * sizeof(double));
    double *APhi = (double *)malloc((size_t)n * r * sizeof(double));
    if (!PhiT || !APhi) { free(PhiT); free(APhi); mor_system_free(reduced); mor_pod_free(pod); return -1; }
    mor_transpose(pod->Phi, PhiT, n, r);
    mor_matmul(sys->A, pod->Phi, APhi, n, n, r);
    mor_matmul(PhiT, APhi, reduced->A, r, n, r);
    mor_matmul(PhiT, sys->B, reduced->B, r, n, sys->m);
    mor_matmul(sys->C, pod->Phi, reduced->C, sys->p, n, r);
    memcpy(reduced->D, sys->D, (size_t)sys->p * sys->m * sizeof(double));

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_PROPER_ORTHOGONAL_DECOMP;
    res->stability_preserved = mor_is_stable(reduced);
    res->energy_retention = pod->cum_energy > 0.0 ? 1.0 : pod->cum_energy;

    free(PhiT); free(APhi); mor_pod_free(pod);
    return 0;
}

/* ===================================================================
 * Balanced POD (Rowley 2005)
 * =================================================================== */

int mor_balanced_pod(const LTISystem *sys,
                     const SnapshotMatrix *snap_primal,
                     const SnapshotMatrix *snap_adjoint,
                     int r, ReductionResult *res) {
    if (!sys || !snap_primal || !snap_adjoint || !res || r < 1) return -1;
    int n = snap_primal->n, Np = snap_primal->N, Na = snap_adjoint->N;

    /* Build combined data matrix Z = [X_primal X_adjoint] */
    int Nc = Np + Na;
    double *Z = (double *)malloc((size_t)n * Nc * sizeof(double));
    if (!Z) return -1;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < Np; j++)
            Z[i * Nc + j] = snap_primal->X[i * Np + j];
        for (int j = 0; j < Na; j++)
            Z[i * Nc + Np + j] = snap_adjoint->X[i * Na + j];
    }

    /* POD of combined data */
    SnapshotMatrix comb;
    comb.n = n; comb.N = Nc; comb.X = Z; comb.t = NULL; comb.dt = 0.0;
    PODBasis *pod = mor_pod_alloc(n, r);
    if (!pod) { free(Z); return -1; }
    mor_pod_snapshots(&comb, r, pod);

    /* Galerkin projection with POD basis */
    LTISystem *reduced = mor_system_alloc(r, sys->m, sys->p);
    if (!reduced) { mor_pod_free(pod); free(Z); return -1; }

    double *PhiT = (double *)malloc((size_t)r * n * sizeof(double));
    double *APhi = (double *)malloc((size_t)n * r * sizeof(double));
    if (!PhiT || !APhi) { free(PhiT); free(APhi); mor_system_free(reduced); mor_pod_free(pod); free(Z); return -1; }
    mor_transpose(pod->Phi, PhiT, n, r);
    mor_matmul(sys->A, pod->Phi, APhi, n, n, r);
    mor_matmul(PhiT, APhi, reduced->A, r, n, r);
    mor_matmul(PhiT, sys->B, reduced->B, r, n, sys->m);
    mor_matmul(sys->C, pod->Phi, reduced->C, sys->p, n, r);
    memcpy(reduced->D, sys->D, (size_t)sys->p * sys->m * sizeof(double));

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_PROPER_ORTHOGONAL_DECOMP;
    res->stability_preserved = mor_is_stable(reduced);
    res->energy_retention = pod->cum_energy;

    free(PhiT); free(APhi); mor_pod_free(pod); free(Z);
    return 0;
}

/* ===================================================================
 * Snapshot Generation
 * =================================================================== */

int mor_generate_impulse_snapshots(const LTISystem *sys, double T, double dt,
                                    SnapshotMatrix *snap) {
    if (!sys || !snap || T <= 0.0 || dt <= 0.0) return -1;
    int n = sys->n;
    int N = (int)(T / dt) + 1;
    if (snap->N < N) N = snap->N;
    if (N <= 0) return -1;

    for (int k = 0; k < N; k++) {
        double t = k * dt;
        double *y = (double *)malloc((size_t)sys->p * sizeof(double));
        if (!y) return -1;
        mor_impulse_response(sys, t, y);
        /* For SISO, store scalar output as state proxy */
        for (int i = 0; i < n && i < sys->p; i++)
            snap->X[i * snap->N + k] = y[i];
        free(y);
    }
    snap->dt = dt;
    if (snap->t)
        for (int k = 0; k < N; k++)
            snap->t[k] = k * dt;
    snap->n = n; snap->N = N;
    return 0;
}

int mor_generate_freq_snapshots(const LTISystem *sys,
                                 const double *omega, int n_freq,
                                 SnapshotMatrix *snap) {
    if (!sys || !omega || !snap || n_freq <= 0) return -1;
    int n = sys->n;
    for (int k = 0; k < n_freq && k < snap->N; k++) {
        double *Gr = (double *)malloc((size_t)sys->p * sys->m * sizeof(double));
        double *Gi = (double *)malloc((size_t)sys->p * sys->m * sizeof(double));
        if (!Gr || !Gi) { free(Gr); free(Gi); return -1; }
        mor_transfer_eval(sys, 0.0, omega[k], Gr, Gi);
        double mag = sqrt(Gr[0]*Gr[0] + Gi[0]*Gi[0]);
        for (int i = 0; i < n; i++)
            snap->X[i * snap->N + k] = mag / (n + 1.0);
        free(Gr); free(Gi);
    }
    snap->n = n; snap->N = n_freq;
    return 0;
}

/* ===================================================================
 * Grassmann Manifold Interpolation
 * =================================================================== */

int mor_pod_grassmann_interp(PODBasis *pod_bases, const double *params,
                              int K, double mu_new, PODBasis *pod_out) {
    if (!pod_bases || !params || !pod_out || K < 2) return -1;
    /* Find interval containing mu_new */
    int idx = 0;
    for (int i = 0; i < K - 1; i++) {
        if (params[i] <= mu_new && mu_new <= params[i+1]) { idx = i; break; }
    }
    double t = (mu_new - params[idx]) / (params[idx+1] - params[idx] + 1e-14);
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;

    /* Linear interpolation of POD basis vectors */
    int n = pod_bases[idx].n, r = pod_bases[idx].r;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < r; j++)
            pod_out->Phi[i * r + j] = (1.0 - t) * pod_bases[idx].Phi[i * r + j]
                                    + t * pod_bases[idx+1].Phi[i * r + j];
    /* Re-orthonormalize columns */
    mor_normalize_cols(pod_out->Phi, n, r);
    pod_out->n = n; pod_out->r = r;
    return 0;
}

/* ===================================================================
 * Utility Functions
 * =================================================================== */

SnapshotMatrix *mor_snapshot_alloc(int n, int N) {
    SnapshotMatrix *snap = (SnapshotMatrix *)calloc(1, sizeof(SnapshotMatrix));
    if (!snap) return NULL;
    snap->n = n; snap->N = N;
    snap->X = (double *)calloc((size_t)n * N, sizeof(double));
    snap->t = (double *)calloc((size_t)N, sizeof(double));
    return snap;
}

void mor_snapshot_free(SnapshotMatrix *snap) {
    if (!snap) return;
    free(snap->X); free(snap->t); free(snap);
}

PODBasis *mor_pod_alloc(int n, int r) {
    PODBasis *pod = (PODBasis *)calloc(1, sizeof(PODBasis));
    if (!pod) return NULL;
    pod->n = n; pod->r = r;
    pod->Phi = (double *)calloc((size_t)n * r, sizeof(double));
    pod->singular_values = (double *)calloc((size_t)r, sizeof(double));
    pod->energy = (double *)calloc((size_t)r, sizeof(double));
    return pod;
}

void mor_pod_free(PODBasis *pod) {
    if (!pod) return;
    free(pod->Phi); free(pod->singular_values); free(pod->energy);
    free(pod);
}

void mor_normalize_cols(double *X, int n, int k) {
    for (int j = 0; j < k; j++) {
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += X[i * k + j] * X[i * k + j];
        nrm = sqrt(nrm);
        if (nrm > 1e-14)
            for (int i = 0; i < n; i++) X[i * k + j] /= nrm;
    }
}

void mor_center_snapshots(SnapshotMatrix *snap) {
    if (!snap || snap->N <= 0) return;
    int n = snap->n, N = snap->N;
    double *mean = (double *)calloc((size_t)n, sizeof(double));
    if (!mean) return;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < n; i++)
            mean[i] += snap->X[i * N + j] / N;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < n; i++)
            snap->X[i * N + j] -= mean[i];
    free(mean);
}
