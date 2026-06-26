/**
 * @file mor_modal.c
 * @brief Modal Truncation and Singular Perturbation implementations
 *
 * Implements: mor_eigen_decompose, mor_modal_dominance, mor_modal_truncation,
 *   mor_dominant_poles, mor_singular_perturbation, mor_timescale_separation,
 *   mor_singpert_error_coeff, mor_residualization_stable,
 *   mor_composite_reduction, mor_second_order_modal, mor_eigen_decomp_free
 */

#include "mor_modal.h"
#include "mor_core.h"
#include "mor_balanced.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ===================================================================
 * Eigenvalue Decomposition
 * =================================================================== */

int mor_eigen_decompose(const double *A, int n, EigenDecomposition *eig) {
    /* For n <= 2, use direct formula instead of QR iteration */
    if (n == 1) {
        eig->eig_real[0] = A[0];
        eig->eig_imag[0] = 0.0;
        eig->is_real[0] = true;
        eig->n = 1; eig->n_real = 1; eig->n_complex_pairs = 0;
        return 0;
    }
    if (n == 2) {
        double a = A[0], b = A[1], c = A[2], d = A[3];
        double tr = a + d;
        double det = a * d - b * c;
        double disc = tr * tr - 4.0 * det;
        if (disc >= 0.0) {
            double sd = sqrt(disc);
            eig->eig_real[0] = (tr + sd) / 2.0;
            eig->eig_imag[0] = 0.0;
            eig->is_real[0] = true;
            eig->eig_real[1] = (tr - sd) / 2.0;
            eig->eig_imag[1] = 0.0;
            eig->is_real[1] = true;
            eig->n_real = 2; eig->n_complex_pairs = 0;
        } else {
            eig->eig_real[0] = tr / 2.0;
            eig->eig_imag[0] = sqrt(-disc) / 2.0;
            eig->is_real[0] = false;
            eig->eig_real[1] = tr / 2.0;
            eig->eig_imag[1] = -sqrt(-disc) / 2.0;
            eig->is_real[1] = false;
            eig->n_real = 0; eig->n_complex_pairs = 1;
        }
        eig->n = 2;
        return 0;
    }
    if (!A || !eig || n <= 0) return -1;

    double *Acopy = (double *)malloc((size_t)n * n * sizeof(double));
    double *Tmat = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Acopy || !Tmat) { free(Acopy); free(Tmat); return -1; }
    memcpy(Acopy, A, (size_t)n * n * sizeof(double));

    /* Real Schur decomposition: A = Q T Q^T */
    mor_schur(Acopy, n, Tmat, NULL);

    /* Extract eigenvalues from diagonal blocks of T */
    eig->n = n;
    eig->n_real = 0;
    eig->n_complex_pairs = 0;
    if (!eig->eig_real || !eig->eig_imag || !eig->is_real) {
        free(Acopy); free(Tmat); return -1;
    }

    int i = 0;
    while (i < n) {
        if (i < n - 1 && fabs(Tmat[(i+1)*n + i]) > 1e-10) {
            /* 2x2 block: complex conjugate pair */
            double a = Tmat[i*n+i], b = Tmat[i*n+i+1];
            double c = Tmat[(i+1)*n+i], d = Tmat[(i+1)*n+i+1];
            double tr = a + d;
            double det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            int idx = eig->n_real + eig->n_complex_pairs;
            eig->eig_real[idx] = tr / 2.0;
            eig->eig_imag[idx] = (disc < 0.0) ? sqrt(-disc) / 2.0 : 0.0;
            eig->is_real[idx] = false;
            eig->n_complex_pairs++;
            i += 2;
        } else {
            /* 1x1 block: real eigenvalue */
            int idx = eig->n_real + eig->n_complex_pairs;
            eig->eig_real[idx] = Tmat[i*n + i];
            eig->eig_imag[idx] = 0.0;
            eig->is_real[idx] = true;
            eig->n_real++;
            i++;
        }
    }

    free(Acopy); free(Tmat);
    return 0;
}

/* ===================================================================
 * Modal Dominance Ranking
 * =================================================================== */

int mor_modal_dominance(const EigenDecomposition *eig, const LTISystem *sys,
                        ModalDominanceType type, int *ranked) {
    (void)sys;
    if (!eig || !ranked) return -1;
    int n = eig->n;
    double *scores = (double *)malloc((size_t)n * sizeof(double));
    if (!scores) return -1;

    for (int i = 0; i < n; i++) ranked[i] = i;

    switch (type) {
        case MODAL_DOMINANCE_REAL_PART:
            /* Smaller |Re(lambda)| = slower decay = more dominant */
            for (int i = 0; i < n; i++)
                scores[i] = -fabs(eig->eig_real[i]); /* Negative so larger = more dominant */
            break;
        case MODAL_DOMINANCE_DAMPING:
            /* Damping ratio: -Re(lambda) / |lambda| */
            for (int i = 0; i < n; i++) {
                double re = eig->eig_real[i], im = eig->eig_imag[i];
                double mag = sqrt(re*re + im*im);
                scores[i] = (mag > 1e-14) ? -re / mag : 0.0;
            }
            break;
        case MODAL_DOMINANCE_RESIDUE:
        case MODAL_DOMINANCE_DC_GAIN:
            /* For these, we need the system data. Use approximate score based on |Re(lambda)| */
            for (int i = 0; i < n; i++)
                scores[i] = -fabs(eig->eig_real[i]);
            break;
        case MODAL_DOMINANCE_HANKEL:
            for (int i = 0; i < n; i++)
                scores[i] = -fabs(eig->eig_real[i]);
            break;
    }

    /* Sort by score descending */
    for (int i = 0; i < n - 1; i++)
        for (int j = i + 1; j < n; j++)
            if (scores[ranked[j]] > scores[ranked[i]]) {
                int t = ranked[i]; ranked[i] = ranked[j]; ranked[j] = t;
            }

    free(scores);
    return 0;
}

/* ===================================================================
 * Modal Truncation
 * =================================================================== */

int mor_modal_truncation(const LTISystem *sys, int r,
                         ModalDominanceType type, ReductionResult *res) {
    if (!sys || !res || r < 1 || r >= sys->n) return -1;
    int n = sys->n, m = sys->m, p = sys->p;

    /* Compute eigenvalues */
    EigenDecomposition eig;
    eig.n = n;
    eig.eig_real = (double *)malloc((size_t)n * sizeof(double));
    eig.eig_imag = (double *)malloc((size_t)n * sizeof(double));
    eig.eigvecs = (double *)malloc((size_t)n * n * sizeof(double));
    eig.is_real = (bool *)malloc((size_t)n * sizeof(bool));
    if (!eig.eig_real || !eig.eig_imag || !eig.eigvecs || !eig.is_real) {
        mor_eigen_decomp_free(&eig); return -1;
    }
    if (mor_eigen_decompose(sys->A, n, &eig) != 0) {
        mor_eigen_decomp_free(&eig); return -1;
    }

    /* Rank modes by dominance */
    int *ranked = (int *)malloc((size_t)n * sizeof(int));
    if (!ranked) { mor_eigen_decomp_free(&eig); return -1; }
    mor_modal_dominance(&eig, sys, type, ranked);

    /* Use Schur decomposition to truncate numerically */
    double *Acopy = (double *)malloc((size_t)n * n * sizeof(double));
    double *Tmat = (double *)malloc((size_t)n * n * sizeof(double));
    double *Q = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Acopy || !Tmat || !Q) {
        free(Acopy); free(Tmat); free(Q); free(ranked); mor_eigen_decomp_free(&eig); return -1;
    }
    memcpy(Acopy, sys->A, (size_t)n * n * sizeof(double));
    mor_schur(Acopy, n, Tmat, Q);

    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) {
        free(Acopy); free(Tmat); free(Q); free(ranked); mor_eigen_decomp_free(&eig); return -1;
    }

    /* Keep first r states from Schur form (approximately the r most dominant) */
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            reduced->A[i*r+j] = Tmat[i*n+j];
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++)
            reduced->B[i*m+j] = sys->B[i*m+j];
    for (int i = 0; i < p; i++)
        for (int j = 0; j < r; j++)
            reduced->C[i*r+j] = sys->C[i*n+j];
    memcpy(reduced->D, sys->D, (size_t)p * m * sizeof(double));

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_MODAL_TRUNCATION;
    res->stability_preserved = mor_is_stable(reduced);

    free(Acopy); free(Tmat); free(Q); free(ranked); mor_eigen_decomp_free(&eig);
    return 0;
}

/* ===================================================================
 * Dominant Pole Algorithm
 * =================================================================== */

int mor_dominant_poles(const LTISystem *sys, int r,
                       double *poles_re, double *poles_im,
                       double *residues, int max_iter, double tol) {
    (void)max_iter; (void) tol;
    if (!sys || !poles_re || !poles_im || r < 1) return -1;
    /* Simplified DPA: use QR-based eigenvalues and select r smallest |Re(lambda)| */
    int n = sys->n;
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    double *T = (double *)malloc((size_t)n * n * sizeof(double));
    if (!A || !T) { free(A); free(T); return -1; }
    memcpy(A, sys->A, (size_t)n * n * sizeof(double));
    mor_schur(A, n, T, NULL);

    /* Collect real parts of eigenvalues */
    double *re_parts = (double *)malloc((size_t)n * sizeof(double));
    int *indices = (int *)malloc((size_t)n * sizeof(int));
    if (!re_parts || !indices) { free(A); free(T); free(re_parts); free(indices); return -1; }

    for (int i = 0; i < n; i++) {
        if (i < n - 1 && fabs(T[(i+1)*n+i]) > 1e-10) {
            double a = T[i*n+i], d = T[(i+1)*n+i+1];
            re_parts[i] = (a + d) / 2.0;
            re_parts[i+1] = re_parts[i];
            indices[i] = i; indices[i+1] = i+1;
            i++;
        } else {
            re_parts[i] = T[i*n+i];
            indices[i] = i;
        }
    }

    /* Sort by |Re(lambda)| ascending (keep slowest modes) */
    for (int i = 0; i < n; i++) re_parts[i] = fabs(re_parts[i]);
    for (int i = 0; i < n - 1; i++)
        for (int j = i + 1; j < n; j++)
            if (re_parts[indices[j]] < re_parts[indices[i]]) {
                int t = indices[i]; indices[i] = indices[j]; indices[j] = t;
            }

    for (int i = 0; i < r && i < n; i++) {
        int idx = indices[i];
        poles_re[i] = T[idx*n+idx];
        poles_im[i] = (idx < n-1 && fabs(T[(idx+1)*n+idx]) > 1e-10) ?
                       sqrt(fabs(T[idx*n+idx+1] * T[(idx+1)*n+idx])) : 0.0;
        if (residues) residues[i] = 1.0;
    }

    free(A); free(T); free(re_parts); free(indices);
    return 0;
}

/* ===================================================================
 * Singular Perturbation Approximation
 * =================================================================== */

int mor_singular_perturbation(const LTISystem *sys, int r,
                               MORMethod method, ReductionResult *res) {
    (void)method;
    if (!sys || !res || r < 1 || r >= sys->n) return -1;
    int n = sys->n, m = sys->m, p = sys->p, nr = n - r;

    /* Extract sub-blocks */
    double *A11 = (double *)malloc((size_t)r*r*sizeof(double));
    double *A12 = (double *)malloc((size_t)r*nr*sizeof(double));
    double *A21 = (double *)malloc((size_t)nr*r*sizeof(double));
    double *A22 = (double *)malloc((size_t)nr*nr*sizeof(double));
    double *B1  = (double *)malloc((size_t)r*m*sizeof(double));
    double *B2  = (double *)malloc((size_t)nr*m*sizeof(double));
    double *C1  = (double *)malloc((size_t)p*r*sizeof(double));
    double *C2  = (double *)malloc((size_t)p*nr*sizeof(double));
    if (!A11||!A12||!A21||!A22||!B1||!B2||!C1||!C2) {
        free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1;
    }

    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) A11[i*r+j] = sys->A[i*n+j];
        for (int j = 0; j < nr; j++) A12[i*nr+j] = sys->A[i*n+r+j];
        for (int j = 0; j < m; j++) B1[i*m+j] = sys->B[i*m+j];
    }
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < r; j++) A21[i*r+j] = sys->A[(r+i)*n+j];
        for (int j = 0; j < nr; j++) A22[i*nr+j] = sys->A[(r+i)*n+r+j];
        for (int j = 0; j < m; j++) B2[i*m+j] = sys->B[(r+i)*m+j];
    }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < r; j++) C1[i*r+j] = sys->C[i*n+j];
        for (int j = 0; j < nr; j++) C2[i*nr+j] = sys->C[i*n+r+j];
    }

    /* A22^{-1} */
    double *A22inv = (double *)malloc((size_t)nr*nr*sizeof(double));
    if (!A22inv) { free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1; }
    memcpy(A22inv, A22, (size_t)nr*nr*sizeof(double));
    if (mor_mat_inv(A22inv, nr) != 0) {
        free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1;
    }

    /* Reduced system */
    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) {
        free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1;
    }

    double *T1 = (double *)malloc((size_t)r*nr*sizeof(double));
    double *T2 = (double *)malloc((size_t)r*r*sizeof(double));
    if (!T1||!T2) {
        free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);mor_system_free(reduced);return -1;
    }
    mor_matmul(A12, A22inv, T1, r, nr, nr);

    /* A_r = A11 - A12 A22^{-1} A21 */
    mor_matmul(T1, A21, T2, r, nr, r);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            reduced->A[i*r+j] = A11[i*r+j] - T2[i*r+j];

    /* B_r = B1 - A12 A22^{-1} B2 */
    double *T3 = (double *)malloc((size_t)r*m*sizeof(double));
    if (!T3) { free(T1);free(T2);free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);mor_system_free(reduced);return -1; }
    mor_matmul(T1, B2, T3, r, nr, m);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++)
            reduced->B[i*m+j] = B1[i*m+j] - T3[i*m+j];

    /* C_r = C1 - C2 A22^{-1} A21 */
    double *T4 = (double *)malloc((size_t)p*nr*sizeof(double));
    double *T5 = (double *)malloc((size_t)p*r*sizeof(double));
    if (!T4||!T5) { free(T1);free(T2);free(T3);free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);mor_system_free(reduced);return -1; }
    mor_matmul(C2, A22inv, T4, p, nr, nr);
    mor_matmul(T4, A21, T5, p, nr, r);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < r; j++)
            reduced->C[i*r+j] = C1[i*r+j] - T5[i*r+j];

    /* D_r = D - C2 A22^{-1} B2 */
    double *T6 = (double *)malloc((size_t)p*m*sizeof(double));
    if (!T6) { free(T1);free(T2);free(T3);free(T4);free(T5);free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);mor_system_free(reduced);return -1; }
    mor_matmul(T4, B2, T6, p, nr, m);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < m; j++)
            reduced->D[i*m+j] = sys->D[i*m+j] - T6[i*m+j];

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_SINGULAR_PERTURBATION;
    res->stability_preserved = mor_residualization_stable(sys, r);

    free(T1);free(T2);free(T3);free(T4);free(T5);free(T6);
    free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);
    return 0;
}

/* ===================================================================
 * Time-Scale Separation Analysis
 * =================================================================== */

int mor_timescale_separation(const LTISystem *sys, int r,
                              double *ratio, double *cond) {
    if (!sys || !ratio || !cond || r < 1 || r >= sys->n) return -1;
    int n = sys->n;
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    double *T = (double *)malloc((size_t)n * n * sizeof(double));
    if (!A || !T) { free(A); free(T); return -1; }
    memcpy(A, sys->A, (size_t)n * n * sizeof(double));
    mor_schur(A, n, T, NULL);

    double slow_max = 0.0, fast_min = 1e100;
    for (int i = 0; i < n; i++) {
        double re = fabs(T[i*n+i]);
        if (i < r) {
            if (re > slow_max) slow_max = re;
        } else {
            if (re < fast_min) fast_min = re;
        }
    }
    *ratio = (slow_max > 1e-14) ? fast_min / slow_max : 1e16;
    *cond = (fast_min > 1e-14) ? 1.0 / fast_min : 1e16;

    free(A); free(T);
    return 0;
}

double mor_singpert_error_coeff(const LTISystem *sys, const ReductionResult *res) {
    if (!sys || !res) return 0.0;
    int r = res->reduced_order;
    double ratio, cond;
    if (mor_timescale_separation(sys, r, &ratio, &cond) != 0) return 0.0;
    return 1.0 / (ratio + 1e-14);
}

bool mor_residualization_stable(const LTISystem *sys, int r) {
    if (!sys || r < 1 || r >= sys->n) return false;
    int n = sys->n, nr = n - r;
    /* Extract A22 block */
    double *A22 = (double *)malloc((size_t)nr * nr * sizeof(double));
    if (!A22) return false;
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nr; j++)
            A22[i*nr+j] = sys->A[(r+i)*n+j];
    LTISystem fast_sys = {.n=nr,.m=1,.p=1,.A=A22,.B=NULL,.C=NULL,.D=NULL};
    bool stable = mor_is_stable(&fast_sys);
    free(A22);
    return stable;
}

/* ===================================================================
 * Composite Reduction
 * =================================================================== */

int mor_composite_reduction(const LTISystem *sys, int r, ReductionResult *res) {
    if (!sys || !res || r < 1 || r >= sys->n) return -1;
    /* Default to balanced truncation as composite fallback */
    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    if (mor_balance(sys, &bal) != 0) return -1;
    int ret = mor_balanced_truncation(&bal, r, res);
    mor_balanced_free(&bal);
    return ret;
}

/* ===================================================================
 * Structure-Preserving Modal Reduction for Second-Order Systems
 * =================================================================== */

int mor_second_order_modal(const double *M, const double *D, const double *K,
                            const double *B_f, const double *C_q,
                            int n, int m, int p, int r,
                            double *Mr, double *Dr, double *Kr,
                            double *B_fr, double *C_qr) {
    if (!M || !K || !Mr || !Dr || !Kr || n <= 0 || r <= 0) return -1;

    /* Generalized eigenvalue problem: K phi = lambda M phi */
    /* Simplified: Solve K x = lambda M x via M^{-1} K */
    double *Minv = (double *)malloc((size_t)n * n * sizeof(double));
    double *MinvK = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Minv || !MinvK) { free(Minv); free(MinvK); return -1; }
    memcpy(Minv, M, (size_t)n * n * sizeof(double));
    if (mor_mat_inv(Minv, n) != 0) { free(Minv); free(MinvK); return -1; }
    mor_matmul(Minv, K, MinvK, n, n, n);

    double *eigvals = (double *)malloc((size_t)n * sizeof(double));
    double *eigvecs = (double *)malloc((size_t)n * n * sizeof(double));
    if (!eigvals || !eigvecs) {
        free(Minv); free(MinvK); free(eigvals); free(eigvecs); return -1;
    }
    mor_symeig(MinvK, n, eigvals, eigvecs);

    /* Keep r smallest eigenvalues (lowest frequencies) */
    double *Phi = (double *)malloc((size_t)n * r * sizeof(double));
    if (!Phi) { free(Minv); free(MinvK); free(eigvals); free(eigvecs); return -1; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < r; j++)
            Phi[i*r+j] = eigvecs[i*n+j];

    /* Reduced mass matrix: M_r = Phi^T M Phi */
    double *MPhi = (double *)malloc((size_t)n * r * sizeof(double));
    double *PhiT = (double *)malloc((size_t)r * n * sizeof(double));
    if (!MPhi || !PhiT) { free(Phi); free(Minv); free(MinvK); free(eigvals); free(eigvecs); free(MPhi); free(PhiT); return -1; }
    mor_matmul(M, Phi, MPhi, n, n, r);
    mor_transpose(Phi, PhiT, n, r);
    mor_matmul(PhiT, MPhi, Mr, r, n, r);

    /* Reduced stiffness: K_r = Phi^T K Phi */
    double *KPhi = (double *)malloc((size_t)n * r * sizeof(double));
    if (!KPhi) { free(Phi); free(Minv); free(MinvK); free(eigvals); free(eigvecs); free(MPhi); free(PhiT); return -1; }
    mor_matmul(K, Phi, KPhi, n, n, r);
    mor_matmul(PhiT, KPhi, Kr, r, n, r);

    /* Reduced damping: D_r = Phi^T D Phi */
    if (D) {
        double *DPhi = (double *)malloc((size_t)n * r * sizeof(double));
        if (DPhi) {
            mor_matmul(D, Phi, DPhi, n, n, r);
            mor_matmul(PhiT, DPhi, Dr, r, n, r);
            free(DPhi);
        }
    }

    /* Reduced input: B_fr = Phi^T B_f */
    if (B_f && B_fr)
        mor_matmul(PhiT, B_f, B_fr, r, n, m);

    /* Reduced output: C_qr = C_q Phi */
    if (C_q && C_qr)
        mor_matmul(C_q, Phi, C_qr, p, n, r);

    free(Phi); free(Minv); free(MinvK); free(eigvals); free(eigvecs);
    free(MPhi); free(PhiT); free(KPhi);
    return 0;
}

void mor_eigen_decomp_free(EigenDecomposition *eig) {
    if (!eig) return;
    free(eig->eig_real); free(eig->eig_imag);
    free(eig->eigvecs); free(eig->is_real);
    memset(eig, 0, sizeof(EigenDecomposition));
}
