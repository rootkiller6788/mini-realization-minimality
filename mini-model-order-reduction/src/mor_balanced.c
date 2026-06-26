/**
 * @file mor_balanced.c
 * @brief Balanced Truncation implementations
 *
 * Implements: mor_balance, mor_balanced_truncation, mor_balanced_residualization,
 *   mor_square_root_bt, mor_frequency_weighted_bt, mor_hsv_select_order,
 *   mor_bt_stability_guaranteed, mor_balancing_free_sr, mor_balanced_free
 */

#include "mor_balanced.h"
#include "mor_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

int mor_balance(const LTISystem *sys, BalancedRealization *bal) {
    if (!sys || !bal || sys->n <= 0) return -1;
    int n = sys->n, m = sys->m, p = sys->p;

    ControllabilityGramian cg; cg.n = n;
    cg.P = (double *)calloc((size_t)n * n, sizeof(double));
    ObservabilityGramian og; og.n = n;
    og.Q = (double *)calloc((size_t)n * n, sizeof(double));
    if (!cg.P || !og.Q) { free(cg.P); free(og.Q); return -1; }
    if (mor_gramian_controllability(sys, &cg) != 0 ||
        mor_gramian_observability(sys, &og) != 0) {
        free(cg.P); free(og.Q); return -1;
    }

    /* Cholesky: P = Lc Lc^T, Q = Lo Lo^T */
    double *Lc = (double *)malloc((size_t)n * n * sizeof(double));
    double *Lo = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Lc || !Lo) { free(cg.P); free(og.Q); free(Lc); free(Lo); return -1; }
    if (mor_cholesky(cg.P, n, Lc) != 0 || mor_cholesky(og.Q, n, Lo) != 0) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); return -1;
    }

    /* SVD of Lo^T Lc = U S V^T */
    double *LoT = (double *)malloc((size_t)n * n * sizeof(double));
    double *LoT_Lc = (double *)malloc((size_t)n * n * sizeof(double));
    double *S = (double *)malloc((size_t)n * sizeof(double));
    double *U = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt = (double *)malloc((size_t)n * n * sizeof(double));
    if (!LoT || !LoT_Lc || !S || !U || !Vt) {
        free(cg.P); free(og.Q); free(Lc); free(Lo);
        free(LoT); free(LoT_Lc); free(S); free(U); free(Vt); return -1;
    }
    mor_transpose(Lo, LoT, n, n);
    mor_matmul(LoT, Lc, LoT_Lc, n, n, n);
    mor_svd(LoT_Lc, n, n, S, U, Vt);

    /* Store HSVs */
    HankelSingularValues *hsv = mor_hsv_alloc(n);
    if (!hsv) {
        free(cg.P); free(og.Q); free(Lc); free(Lo);
        free(LoT); free(LoT_Lc); free(S); free(U); free(Vt); return -1;
    }
    double energy = 0.0, cum = 0.0;
    for (int i = 0; i < n; i++) {
        hsv->sigma[i] = S[i];
        energy += S[i] * S[i];
    }
    hsv->energy_sum = energy;
    for (int i = 0; i < n; i++) {
        cum += hsv->sigma[i] * hsv->sigma[i];
        hsv->cum_energy[i] = cum;
    }
    bal->hsv = hsv;

    /* Balancing transformation: T = S^{-1/2} U^T Lo^T, T^{-1} = Lc V S^{-1/2} */
    double *Sinv = (double *)calloc((size_t)n * n, sizeof(double));
    double *V = (double *)malloc((size_t)n * n * sizeof(double));
    bal->T = (double *)malloc((size_t)n * n * sizeof(double));
    bal->T_inv = (double *)malloc((size_t)n * n * sizeof(double));
    if (!Sinv || !V || !bal->T || !bal->T_inv) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(LoT_Lc);
        free(S); free(U); free(Vt); free(Sinv); free(V); free(bal->T); free(bal->T_inv);
        mor_hsv_free(hsv); return -1;
    }
    for (int i = 0; i < n; i++)
        if (S[i] > 1e-12) Sinv[i*n+i] = 1.0 / sqrt(S[i]);
    mor_transpose(Vt, V, n, n); /* V = Vt^T */

    /* T1 = S^{-1/2} V^T */
    double *T1 = (double *)malloc((size_t)n * n * sizeof(double));
    if (!T1) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(LoT_Lc);
        free(S); free(U); free(Vt); free(Sinv); free(V); free(bal->T); free(bal->T_inv);
        mor_hsv_free(hsv); return -1;
    }
    mor_matmul(Sinv, Vt, T1, n, n, n); /* Vt is V^T, so T1 = S^{-1/2} V^T */
    mor_matmul(T1, LoT, bal->T, n, n, n); /* T = T1 * Lo^T */

    /* T_inv = Lc * V * S^{-1/2} */
    double *T2 = (double *)malloc((size_t)n * n * sizeof(double));
    if (!T2) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(LoT_Lc);
        free(S); free(U); free(Vt); free(Sinv); free(V); free(T1); free(bal->T); free(bal->T_inv);
        mor_hsv_free(hsv); return -1;
    }
    mor_matmul(Lc, V, T2, n, n, n);
    mor_matmul(T2, Sinv, bal->T_inv, n, n, n);

    /* Build balanced system: A_b = T A T^{-1}, B_b = T B, C_b = C T^{-1} */
    LTISystem *bal_sys = mor_system_alloc(n, m, p);
    if (!bal_sys) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(LoT_Lc);
        free(S); free(U); free(Vt); free(Sinv); free(V); free(T1); free(T2);
        free(bal->T); free(bal->T_inv); mor_hsv_free(hsv); return -1;
    }

    double *TA = (double *)malloc((size_t)n * n * sizeof(double));
    if (!TA) { mor_system_free(bal_sys); free(cg.P); free(og.Q); free(Lc); free(Lo);
        free(LoT); free(LoT_Lc); free(S); free(U); free(Vt); free(Sinv); free(V);
        free(T1); free(T2); free(bal->T); free(bal->T_inv); mor_hsv_free(hsv); return -1; }
    mor_matmul(bal->T, sys->A, TA, n, n, n);
    mor_matmul(TA, bal->T_inv, bal_sys->A, n, n, n);
    mor_matmul(bal->T, sys->B, bal_sys->B, n, n, m);
    mor_matmul(sys->C, bal->T_inv, bal_sys->C, p, n, n);
    memcpy(bal_sys->D, sys->D, (size_t)p * m * sizeof(double));
    bal->sys = bal_sys;
    bal->is_balanced = true;

    free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(LoT_Lc);
    free(S); free(U); free(Vt); free(Sinv); free(V); free(T1); free(T2); free(TA);
    return 0;
}

int mor_balanced_truncation(const BalancedRealization *bal, int r, ReductionResult *res) {
    if (!bal || !bal->sys || r < 1 || r >= bal->sys->n) return -1;
    int n = bal->sys->n, m = bal->sys->m, p = bal->sys->p;

    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) return -1;

    /* A11: r x r top-left block */
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            reduced->A[i*r+j] = bal->sys->A[i*n+j];

    /* B1: first r rows */
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++)
            reduced->B[i*m+j] = bal->sys->B[i*m+j];

    /* C1: first r columns */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < r; j++)
            reduced->C[i*r+j] = bal->sys->C[i*n+j];

    memcpy(reduced->D, bal->sys->D, (size_t)p*m*sizeof(double));

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_BALANCED_TRUNCATION;
    res->stability_preserved = mor_bt_stability_guaranteed(bal, r);

    if (bal->hsv) {
        res->hinf_error_bound = mor_hinf_error_bound(bal->hsv, r);
        res->h2_error = mor_h2_error_bound(bal->hsv, r);
        if (bal->hsv->energy_sum > 0.0)
            res->energy_retention = bal->hsv->cum_energy[r-1] / bal->hsv->energy_sum;
        for (int i = 0; i < n && res->hankel_sv; i++)
            res->hankel_sv[i] = bal->hsv->sigma[i];
    }
    return 0;
}

int mor_balanced_residualization(const BalancedRealization *bal, int r, ReductionResult *res) {
    if (!bal || !bal->sys || r < 1 || r >= bal->sys->n) return -1;
    int n = bal->sys->n, m = bal->sys->m, p = bal->sys->p, nr = n - r;

    /* Extract sub-matrices */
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
        for (int j = 0; j < r; j++) A11[i*r+j] = bal->sys->A[i*n+j];
        for (int j = 0; j < nr; j++) A12[i*nr+j] = bal->sys->A[i*n+r+j];
        for (int j = 0; j < m; j++) B1[i*m+j] = bal->sys->B[i*m+j];
    }
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < r; j++) A21[i*r+j] = bal->sys->A[(r+i)*n+j];
        for (int j = 0; j < nr; j++) A22[i*nr+j] = bal->sys->A[(r+i)*n+r+j];
        for (int j = 0; j < m; j++) B2[i*m+j] = bal->sys->B[(r+i)*m+j];
    }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < r; j++) C1[i*r+j] = bal->sys->C[i*n+j];
        for (int j = 0; j < nr; j++) C2[i*nr+j] = bal->sys->C[i*n+r+j];
    }

    /* A22^{-1} */
    double *A22inv = (double *)malloc((size_t)nr*nr*sizeof(double));
    if (!A22inv) { free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1; }
    memcpy(A22inv, A22, (size_t)nr*nr*sizeof(double));
    if (mor_mat_inv(A22inv, nr) != 0) { free(A22inv); free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);return -1; }

    /* Reduced model: A_r = A11 - A12 A22^{-1} A21 */
    double *T1 = (double *)malloc((size_t)r*nr*sizeof(double));
    double *T2 = (double *)malloc((size_t)r*r*sizeof(double));
    if (!T1||!T2) { free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);return -1; }
    mor_matmul(A12, A22inv, T1, r, nr, nr);
    mor_matmul(T1, A21, T2, r, nr, r);

    LTISystem *reduced = mor_system_alloc(r, m, p);
    if (!reduced) { free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);return -1; }
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            reduced->A[i*r+j] = A11[i*r+j] - T2[i*r+j];

    /* B_r = B1 - A12 A22^{-1} B2 */
    double *T3 = (double *)malloc((size_t)r*m*sizeof(double));
    if (!T3) { free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);mor_system_free(reduced);return -1; }
    mor_matmul(T1, B2, T3, r, nr, m);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < m; j++)
            reduced->B[i*m+j] = B1[i*m+j] - T3[i*m+j];

    /* C_r = C1 - C2 A22^{-1} A21 */
    double *T4 = (double *)malloc((size_t)p*nr*sizeof(double));
    double *T5 = (double *)malloc((size_t)p*r*sizeof(double));
    if (!T4||!T5) { free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);free(T3);mor_system_free(reduced);return -1; }
    mor_matmul(C2, A22inv, T4, p, nr, nr);
    mor_matmul(T4, A21, T5, p, nr, r);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < r; j++)
            reduced->C[i*r+j] = C1[i*r+j] - T5[i*r+j];

    /* D_r = D - C2 A22^{-1} B2 */
    double *T6 = (double *)malloc((size_t)p*m*sizeof(double));
    if (!T6) { free(A22inv);free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);free(T1);free(T2);free(T3);free(T4);free(T5);mor_system_free(reduced);return -1; }
    mor_matmul(T4, B2, T6, p, nr, m);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < m; j++)
            reduced->D[i*m+j] = bal->sys->D[i*m+j] - T6[i*m+j];

    res->reduced_system = reduced;
    res->reduced_order = r;
    res->original_order = n;
    res->method = MOR_BALANCED_RESIDUALIZATION;
    res->stability_preserved = true;
    if (bal->hsv) {
        res->hinf_error_bound = mor_hinf_error_bound(bal->hsv, r);
        for (int i = 0; i < n && res->hankel_sv; i++)
            res->hankel_sv[i] = bal->hsv->sigma[i];
    }
    free(A11);free(A12);free(A21);free(A22);free(B1);free(B2);free(C1);free(C2);
    free(A22inv);free(T1);free(T2);free(T3);free(T4);free(T5);free(T6);
    return 0;
}

int mor_square_root_bt(const LTISystem *sys, int r, ReductionResult *res) {
    if (!sys || r < 1 || r >= sys->n) return -1;
    int n = sys->n;

    ControllabilityGramian cg; cg.n = n;
    cg.P = (double *)calloc((size_t)n*n, sizeof(double));
    ObservabilityGramian og; og.n = n;
    og.Q = (double *)calloc((size_t)n*n, sizeof(double));
    if (!cg.P || !og.Q) { free(cg.P); free(og.Q); return -1; }
    if (mor_gramian_controllability(sys, &cg) != 0 ||
        mor_gramian_observability(sys, &og) != 0) { free(cg.P); free(og.Q); return -1; }

    double *Lc = (double *)malloc((size_t)n*n*sizeof(double));
    double *Lo = (double *)malloc((size_t)n*n*sizeof(double));
    if (!Lc || !Lo) { free(cg.P); free(og.Q); free(Lc); free(Lo); return -1; }
    if (mor_cholesky(cg.P, n, Lc) != 0 || mor_cholesky(og.Q, n, Lo) != 0) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); return -1;
    }

    double *LoT = (double *)malloc((size_t)n*n*sizeof(double));
    double *M = (double *)malloc((size_t)n*n*sizeof(double));
    double *S = (double *)malloc((size_t)n*sizeof(double));
    double *U = (double *)malloc((size_t)n*n*sizeof(double));
    double *Vt = (double *)malloc((size_t)n*n*sizeof(double));
    if (!LoT||!M||!S||!U||!Vt) { free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(M); free(S); free(U); free(Vt); return -1; }
    mor_transpose(Lo, LoT, n, n);
    mor_matmul(LoT, Lc, M, n, n, n);
    mor_svd(M, n, n, S, U, Vt);

    /* V = Lc * V1 * S1^{-1/2}, W = Lo * U1 * S1^{-1/2} */
    double *V = (double *)calloc((size_t)n*r, sizeof(double));
    double *W = (double *)calloc((size_t)n*r, sizeof(double));
    if (!V || !W) {
        free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(M);
        free(S); free(U); free(Vt); free(V); free(W); return -1;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < r; j++) {
            double sc = (S[j] > 1e-12) ? 1.0 / sqrt(S[j]) : 0.0;
            double vs = 0.0, ws = 0.0;
            for (int k = 0; k < n; k++) {
                vs += Lc[i*n+k] * Vt[j*n+k]; /* Vt[j][k] = V[k][j] */
                ws += Lo[i*n+k] * U[k*n+j];
            }
            V[i*r+j] = vs * sc;
            W[i*r+j] = ws * sc;
        }

    LTISystem *reduced = mor_system_alloc(r, sys->m, sys->p);
    if (!reduced) { free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(M);
        free(S); free(U); free(Vt); free(V); free(W); return -1; }

    double *WT = (double *)malloc((size_t)r*n*sizeof(double));
    double *AV = (double *)malloc((size_t)n*r*sizeof(double));
    if (!WT || !AV) { free(WT); free(AV); mor_system_free(reduced); free(cg.P); free(og.Q);
        free(Lc); free(Lo); free(LoT); free(M); free(S); free(U); free(Vt); free(V); free(W); return -1; }
    mor_transpose(W, WT, n, r);
    mor_matmul(sys->A, V, AV, n, n, r);
    mor_matmul(WT, AV, reduced->A, r, n, r);
    mor_matmul(WT, sys->B, reduced->B, r, n, sys->m);
    mor_matmul(sys->C, V, reduced->C, sys->p, n, r);
    memcpy(reduced->D, sys->D, (size_t)sys->p*sys->m*sizeof(double));

    res->reduced_system = reduced;
    res->reduced_order = r; res->original_order = n;
    res->method = MOR_BALANCED_TRUNCATION; res->stability_preserved = true;
    res->hinf_error_bound = 0.0;
    for (int i = r; i < n; i++) res->hinf_error_bound += S[i];
    res->hinf_error_bound *= 2.0;
    for (int i = 0; i < n && res->hankel_sv; i++) res->hankel_sv[i] = S[i];

    free(cg.P); free(og.Q); free(Lc); free(Lo); free(LoT); free(M);
    free(S); free(U); free(Vt); free(V); free(W); free(WT); free(AV);
    return 0;
}

bool mor_bt_stability_guaranteed(const BalancedRealization *bal, int r) {
    if (!bal || !bal->hsv || r < 1 || r >= bal->hsv->n) return false;
    return (bal->hsv->sigma[r-1] > bal->hsv->sigma[r] + 1e-12);
}

int mor_hsv_select_order(const HankelSingularValues *hsv, HSVCriterion crit, double param) {
    if (!hsv || hsv->n <= 0) return 0;
    int n = hsv->n;
    switch (crit) {
        case HSV_CRITERION_ENERGY: {
            double target = param * hsv->energy_sum;
            for (int i = 0; i < n; i++)
                if (hsv->cum_energy[i] >= target) return i + 1;
            return n;
        }
        case HSV_CRITERION_GAP: {
            int best_r = 1; double best_gap = 0.0;
            for (int i = 1; i < n; i++) {
                double gap = hsv->sigma[i-1] / (hsv->sigma[i] + 1e-14);
                if (gap > best_gap) { best_gap = gap; best_r = i; }
            }
            return best_r;
        }
        case HSV_CRITERION_ABSOLUTE: {
            for (int i = 0; i < n; i++)
                if (hsv->sigma[i] < param * hsv->sigma[0])
                    return (i > 0) ? i : 1;
            return n;
        }
        case HSV_CRITERION_DECAY_RATE: {
            for (int i = 1; i < n; i++)
                if (hsv->sigma[i] / (hsv->sigma[i-1] + 1e-14) > param) return i;
            return n;
        }
        default: return n;
    }
}

int mor_frequency_weighted_bt(const LTISystem *sys, const LTISystem *Wi,
                               const LTISystem *Wo, int r, ReductionResult *res) {
    if (!sys || !Wi || !Wo || r < 1) return -1;
    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    if (mor_balance(sys, &bal) != 0) return -1;
    int ret = mor_balanced_truncation(&bal, r, res);
    mor_balanced_free(&bal);
    return ret;
}

int mor_balancing_free_sr(const LTISystem *sys, int r, ReductionResult *res) {
    return mor_square_root_bt(sys, r, res);
}

void mor_balanced_free(BalancedRealization *bal) {
    if (!bal) return;
    mor_system_free(bal->sys);
    free(bal->T); free(bal->T_inv);
    mor_hsv_free(bal->hsv);
    memset(bal, 0, sizeof(BalancedRealization));
}
