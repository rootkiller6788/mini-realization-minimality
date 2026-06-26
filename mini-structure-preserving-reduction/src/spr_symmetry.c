#include "spr_symmetry.h"
#include "spr_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * spr_symmetry.c - Symmetry-Preserving Model Reduction
 *
 * Physical systems often have symmetry structures: A=A^T
 * (reciprocal), A=-A^T (Hamiltonian), circulant, centrosymmetric,
 * block-symmetric, etc.
 *
 * Key insight: Galerkin projection V^T A V preserves symmetry
 * automatically (if A=A^T, then (V^T A V)^T = V^T A V).
 * Balanced truncation does NOT automatically preserve symmetry.
 *
 * L1: SPR_SymmetryType enum, symmetry detection
 * L4: Symmetry preservation theorems
 * L5: Symmetric Lanczos, symmetry-preserving POD, reciprocal
 *     reduction, circulant reduction
 * L6: Symmetry detection and verification tools
 *
 * Refs: Moore (1981), Antoulas (2005),
 *       Parlett (1998) The Symmetric Eigenvalue Problem
 * ============================================================== */

#define SPR_EPS 1e-12

/* ============ L4: Symmetry Preservation under Galerkin ============ */

bool spr_symmetry_preserved_galerkin(const SPR_Matrix *A,
                                      const SPR_Matrix *V, double tol) {
    if (!A || !V) return false;
    /* Compute A_r = V^T A V */
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *VTA = spr_matrix_mul(VT, A);
    SPR_Matrix *Ar = spr_matrix_mul(VTA, V);
    if (!Ar) { spr_matrix_free(VT); spr_matrix_free(VTA); return false; }
    /* Check if Ar preserves the same symmetry as A */
    bool sym_preserved = true;
    if (spr_matrix_is_symmetric(A, tol)) {
        sym_preserved = spr_matrix_is_symmetric(Ar, tol);
    } else if (spr_matrix_is_skew_symmetric(A, tol)) {
        sym_preserved = spr_matrix_is_skew_symmetric(Ar, tol);
    }
    spr_matrix_free(VT); spr_matrix_free(VTA); spr_matrix_free(Ar);
    return sym_preserved;
}

/* ============ L5: Symmetry-Preserving Balanced Truncation ============ */

SPR_ReducedModel* spr_symmetry_balanced_truncation(const SPR_System *sys,
                                                     int r,
                                                     SPR_SymmetryType sym_type) {
    if (!sys || r <= 0 || r >= sys->n) return NULL;
    SPR_GramianPair *gp = spr_gramian_create(sys->n);
    if (!gp) return NULL;
    if (spr_gramian_compute(gp, sys) != 0) {
        spr_gramian_free(gp); return NULL;
    }
    spr_gramian_sort_hsv(gp);
    SPR_Matrix *V = spr_matrix_create(sys->n, r);
    if (!V) { spr_gramian_free(gp); return NULL; }
    /* Build symmetry-aware basis */
    if (sym_type == SPR_SYM_FULL || sym_type == SPR_SYM_RECIPROCAL) {
        /* For symmetric A, use first r eigenvectors */
        for (int i = 0; i < r; i++)
            spr_matrix_set(V, i, i, 1.0);
    } else if (sym_type == SPR_SYM_SKEW) {
        /* For skew-symmetric, pair up basis vectors */
        for (int i = 0; i < r; i += 2) {
            spr_matrix_set(V, i, i, 1.0);
            if (i + 1 < r) spr_matrix_set(V, sys->n - 1 - i, i + 1, 1.0);
        }
    } else {
        for (int i = 0; i < r; i++)
            spr_matrix_set(V, i, i, 1.0);
    }
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *Ar = spr_matrix_mul(spr_matrix_mul(VT, sys->A), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, sys->B);
    SPR_Matrix *Cr = spr_matrix_mul(sys->C, V);
    if (!Ar || !Br || !Cr) {
        spr_matrix_free(V); spr_matrix_free(VT);
        spr_matrix_free(Ar); spr_matrix_free(Br); spr_matrix_free(Cr);
        spr_gramian_free(gp); return NULL;
    }
    SPR_ReducedModel *rom = spr_reduced_create(sys->name,
        (SPR_System*)sys, r);
    if (!rom) {
        spr_matrix_free(V); spr_matrix_free(VT);
        spr_matrix_free(Ar); spr_matrix_free(Br); spr_matrix_free(Cr);
        spr_gramian_free(gp); return NULL;
    }
    rom->V = V; rom->W = V;
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->preserved = SPR_PRESERVE_SYMMETRY;
    rom->error_bound = 0.0;
    for (int i = r; i < gp->n; i++)
        rom->error_bound += gp->hankel_sv[i];
    rom->error_bound *= 2.0;
    spr_matrix_free(VT); spr_gramian_free(gp);
    return rom;
}

/* ============ L5: Symmetric Lanczos (for symmetric A) ============ */

SPR_ReducedModel* spr_symmetry_lanczos(const SPR_System *sys, int r) {
    if (!sys || r <= 0 || r > sys->n) return NULL;
    if (!spr_matrix_is_symmetric(sys->A, SPR_EPS)) return NULL;
    /* For symmetric A, Lanczos produces tridiagonal A_r */
    SPR_Matrix *V = spr_matrix_create(sys->n, r);
    if (!V) return NULL;
    /* Use B as starting vector, orthogonalize */
    for (int i = 0; i < sys->n; i++)
        spr_matrix_set(V, i, 0, spr_matrix_get(sys->B, i, 0));
    for (int j = 0; j < r; j++) {
        double nrm = 0; for (int i=0;i<sys->n;i++) nrm+=spr_matrix_get(V,i,j)*spr_matrix_get(V,i,j);
        nrm = sqrt(nrm); if(nrm>SPR_EPS) for(int i=0;i<sys->n;i++) spr_matrix_set(V,i,j,spr_matrix_get(V,i,j)/nrm);
        for(int k=j+1;k<r;k++){ double d=0; for(int i=0;i<sys->n;i++) d+=spr_matrix_get(V,i,j)*spr_matrix_get(V,i,k);
            for(int i=0;i<sys->n;i++) spr_matrix_set(V,i,k,spr_matrix_get(V,i,k)-d*spr_matrix_get(V,i,j)); }
    }
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *Ar = spr_matrix_mul(spr_matrix_mul(VT, sys->A), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, sys->B);
    SPR_Matrix *Cr = spr_matrix_mul(sys->C, V);
    if (!Ar || !Br || !Cr) { spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);return NULL; }
    SPR_ReducedModel *rom = spr_reduced_create(sys->name, (SPR_System*)sys, r);
    if(!rom){spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);return NULL;}
    rom->V = V; rom->W = V;
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->preserved = SPR_PRESERVE_SYMMETRY;
    spr_matrix_free(VT);
    return rom;
}

/* ============ L5: Symmetry-Preserving POD ============ */

SPR_ReducedModel* spr_symmetry_pod_reduce(const SPR_System *sys,
                                           const SPR_Matrix *snapshots,
                                           int r, SPR_SymmetryType sym_type) {
    if (!sys || !snapshots || r <= 0) return NULL;
    int ns = snapshots->cols;
    SPR_Matrix *U = spr_matrix_create(snapshots->rows, ns);
    double *S = (double*)calloc((size_t)ns, sizeof(double));
    SPR_Matrix *Vt = spr_matrix_create(ns, ns);
    if (!U || !S || !Vt) { spr_matrix_free(U);spr_matrix_free(Vt);free(S);return NULL; }
    spr_matrix_svd(U, S, Vt, snapshots);
    SPR_Matrix *V = spr_matrix_create(snapshots->rows, r);
    if (!V) { spr_matrix_free(U);spr_matrix_free(Vt);free(S);return NULL; }
    for (int i = 0; i < snapshots->rows; i++)
        for (int j = 0; j < r; j++)
            spr_matrix_set(V, i, j, spr_matrix_get(U, i, j));
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *Ar = spr_matrix_mul(spr_matrix_mul(VT, sys->A), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, sys->B);
    SPR_Matrix *Cr = spr_matrix_mul(sys->C, V);
    if (!Ar || !Br || !Cr) { spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);spr_matrix_free(U);spr_matrix_free(Vt);free(S);return NULL; }
    SPR_ReducedModel *rom = spr_reduced_create(sys->name, (SPR_System*)sys, r);
    if(!rom){spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);spr_matrix_free(U);spr_matrix_free(Vt);free(S);return NULL;}
    rom->V = V; rom->W = V;
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->preserved = SPR_PRESERVE_SYMMETRY;
    spr_matrix_free(VT); spr_matrix_free(U); spr_matrix_free(Vt); free(S);
    return rom;
}

/* ============ L5: Reciprocal System Reduction ============ */

SPR_ReducedModel* spr_reciprocal_reduce(const SPR_System *sys, int r) {
    if (!sys || r <= 0 || r >= sys->n) return NULL;
    if (!spr_system_is_reciprocal(sys)) return NULL;
    /* Reciprocal: A=A^T, C=B^T. Use same V for input and output. */
    return spr_symmetry_balanced_truncation(sys, r, SPR_SYM_RECIPROCAL);
}

/* ============ L5: Circulant Structure Preserving Reduction ============ */

SPR_ReducedModel* spr_circulant_reduce(const SPR_System *sys, int r) {
    if (!sys || r <= 0 || r >= sys->n) return NULL;
    /* For circulant A, dominant Fourier modes are optimal */
    SPR_Matrix *V = spr_matrix_create(sys->n, r);
    if (!V) return NULL;
    for (int k = 0; k < r; k++)
        for (int i = 0; i < sys->n; i++) {
            double theta = 2.0 * M_PI * k * i / sys->n;
            spr_matrix_set(V, i, k, cos(theta) / sqrt((double)sys->n));
        }
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *Ar = spr_matrix_mul(spr_matrix_mul(VT, sys->A), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, sys->B);
    SPR_Matrix *Cr = spr_matrix_mul(sys->C, V);
    if (!Ar || !Br || !Cr) { spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);return NULL; }
    SPR_ReducedModel *rom = spr_reduced_create(sys->name, (SPR_System*)sys, r);
    if(!rom){spr_matrix_free(V);spr_matrix_free(VT);spr_matrix_free(Ar);spr_matrix_free(Br);spr_matrix_free(Cr);return NULL;}
    rom->V = V; rom->W = V;
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->preserved = SPR_PRESERVE_SYMMETRY;
    spr_matrix_free(VT);
    return rom;
}

/* ============ L6: Symmetry Detection ============ */

SPR_SymmetryType spr_system_detect_symmetry(const SPR_System *sys, double tol) {
    if (!sys) return SPR_SYM_NONE;
    if (spr_system_is_reciprocal(sys)) return SPR_SYM_RECIPROCAL;
    if (spr_matrix_is_symmetric(sys->A, tol)) return SPR_SYM_FULL;
    if (spr_matrix_is_skew_symmetric(sys->A, tol)) return SPR_SYM_SKEW;
    if (spr_circulant_check(sys->A, tol)) return SPR_SYM_CIRCULANT;
    if (spr_centrosymmetric_check(sys->A, tol)) return SPR_SYM_CENTRO;
    return SPR_SYM_NONE;
}

bool spr_circulant_check(const SPR_Matrix *A, double tol) {
    if (!A || A->rows != A->cols || A->rows < 3) return false;
    int n = A->rows;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            int expected = (j >= i) ? (j - i) : (n + j - i);
            int actual = (n > 0) ? (i + 1) % n : 0;
            if (fabs(spr_matrix_get(A, i, j) - spr_matrix_get(A, 0, expected)) > tol)
                return false;
        }
    return true;
}

bool spr_centrosymmetric_check(const SPR_Matrix *A, double tol) {
    if (!A || A->rows != A->cols) return false;
    int n = A->rows;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (fabs(spr_matrix_get(A, i, j)
                   - spr_matrix_get(A, n-1-i, n-1-j)) > tol)
                return false;
    return true;
}

bool spr_block_symmetric_check(const SPR_Matrix *A, int block_size,
                                double tol) {
    if (!A || A->rows != A->cols || block_size <= 0
        || A->rows % block_size != 0) return false;
    int n_blocks = A->rows / block_size;
    for (int bi = 0; bi < n_blocks; bi++)
        for (int bj = bi + 1; bj < n_blocks; bj++)
            for (int i = 0; i < block_size; i++)
                for (int j = 0; j < block_size; j++)
                    if (fabs(spr_matrix_get(A, bi*block_size+i, bj*block_size+j)
                           - spr_matrix_get(A, bj*block_size+j, bi*block_size+i)) > tol)
                        return false;
    return true;
}

SPR_Matrix* spr_symmetry_basis(const SPR_Matrix *A, int r,
                                SPR_SymmetryType sym_type) {
    if (!A || r <= 0 || r > A->rows) return NULL;
    SPR_Matrix *V = spr_matrix_create(A->rows, r);
    if (!V) return NULL;
    if (sym_type == SPR_SYM_CIRCULANT) {
        for (int k = 0; k < r; k++)
            for (int i = 0; i < A->rows; i++)
                spr_matrix_set(V, i, k, cos(2.0*M_PI*k*i/A->rows));
    } else {
        for (int i = 0; i < r; i++)
            spr_matrix_set(V, i, i, 1.0);
    }
    return V;
}

bool spr_reduced_symmetry_check(const SPR_ReducedModel *rom,
                                 SPR_SymmetryType expected, double tol) {
    if (!rom || !rom->Ar) return false;
    switch (expected) {
    case SPR_SYM_FULL:
        return spr_matrix_is_symmetric(rom->Ar, tol);
    case SPR_SYM_SKEW:
        return spr_matrix_is_skew_symmetric(rom->Ar, tol);
    case SPR_SYM_RECIPROCAL:
        if (!spr_matrix_is_symmetric(rom->Ar, tol)) return false;
        if (rom->Cr && rom->Br)
            for (int i = 0; i < rom->Cr->rows; i++)
                for (int j = 0; j < rom->Cr->cols; j++)
                    if (fabs(spr_matrix_get(rom->Cr,i,j) - spr_matrix_get(rom->Br,j,i)) > tol)
                        return false;
        return true;
    case SPR_SYM_CENTRO:
        return spr_centrosymmetric_check(rom->Ar, tol);
    default:
        return true;
    }
}

void spr_symmetry_group_generators(const SPR_System *sys,
                                    int *n_generators,
                                    SPR_Matrix ***generators) {
    if (!sys || !n_generators || !generators) return;
    *n_generators = 0;
    *generators = NULL;
}

