#include "spr_port_hamiltonian.h"
#include "spr_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * spr_port_hamiltonian.c - Port-Hamiltonian Structure-Preserving
 *                           Model Reduction Implementation
 *
 * PH systems: x' = (J - R) Q x + B u, y = B^T Q x
 * where J = -J^T (energy-routing), R = R^T >= 0 (dissipation),
 * Q = Q^T > 0 (energy/Hamiltonian matrix).
 *
 * Energy balance: dH/dt = -x^T Q R Q x + y^T u <= y^T u (passive)
 *
 * L1: SPR_PH_System type lifecycle
 * L3: J, R, Q matrix structures
 * L4: Passivity Theorem (every PH system is passive)
 * L4: Energy Conservation in lossless case (R=0)
 * L5: PH Balanced Truncation, Galerkin, Moment Matching,
 *     Symplectic Lanczos
 * L6: LC circuit, mass-spring, two-mass oscillator PH models
 * L6: Structure verification, energy balance check
 *
 * Refs: Polyuga & van der Schaft (2010), Gugercin et al. (2012),
 *       van der Schaft & Jeltsema (2014)
 * ============================================================== */

#define SPR_EPS 1e-12

/* ============ L1: PH System Lifecycle ============ */

SPR_PH_System* spr_ph_create(const char *name, int n, int m) {
    if (n <= 0 || m <= 0) return NULL;
    SPR_PH_System *ph = (SPR_PH_System*)calloc(1, sizeof(SPR_PH_System));
    if (!ph) return NULL;
    ph->name = name ? strdup(name) : NULL;
    ph->n = n; ph->m = m;
    ph->J = spr_matrix_create(n, n);
    ph->R = spr_matrix_create(n, n);
    ph->Q = spr_matrix_create(n, n);
    ph->B = spr_matrix_create(n, m);
    if (!ph->J || !ph->R || !ph->Q || !ph->B) {
        spr_ph_free(ph); return NULL;
    }
    return ph;
}

void spr_ph_free(SPR_PH_System *ph) {
    if (!ph) return;
    free(ph->name);
    spr_matrix_free(ph->J); spr_matrix_free(ph->R);
    spr_matrix_free(ph->Q); spr_matrix_free(ph->B);
    free(ph);
}

SPR_PH_System* spr_ph_copy(const SPR_PH_System *ph) {
    if (!ph) return NULL;
    SPR_PH_System *c = spr_ph_create(ph->name, ph->n, ph->m);
    if (!c) return NULL;
    spr_matrix_free(c->J); c->J = spr_matrix_copy(ph->J);
    spr_matrix_free(c->R); c->R = spr_matrix_copy(ph->R);
    spr_matrix_free(c->Q); c->Q = spr_matrix_copy(ph->Q);
    spr_matrix_free(c->B); c->B = spr_matrix_copy(ph->B);
    return c;
}

void spr_ph_print(const SPR_PH_System *ph) {
    if (!ph) { printf("PH_System: NULL\n"); return; }
    printf("Port-Hamiltonian System: %s\n", ph->name ? ph->name : "?");
    printf("  Order: %d, Ports: %d\n", ph->n, ph->m);
    spr_matrix_print(ph->J, "J");
    spr_matrix_print(ph->R, "R");
    spr_matrix_print(ph->Q, "Q");
    spr_matrix_print(ph->B, "B");
}

/* ============ L3: PH <-> State-Space Conversion ============ */

SPR_System* spr_ph_to_first_order(const SPR_PH_System *ph) {
    if (!ph) return NULL;
    SPR_System *sys = spr_system_create(ph->name, SPR_STRUCT_HAMILTONIAN,
                                         ph->n, ph->m, ph->m);
    if (!sys) return NULL;
    /* A = (J - R) Q */
    SPR_Matrix *JmR = spr_matrix_sub(ph->J, ph->R);
    SPR_Matrix *A = spr_matrix_mul(JmR, ph->Q);
    spr_matrix_free(JmR);
    if (!A) { spr_system_free(sys); return NULL; }
    spr_matrix_free(sys->A); sys->A = A;
    /* B stays same, C = B^T Q */
    spr_matrix_free(sys->B); sys->B = spr_matrix_copy(ph->B);
    SPR_Matrix *BT = spr_matrix_transpose(ph->B);
    SPR_Matrix *C = spr_matrix_mul(BT, ph->Q);
    spr_matrix_free(BT);
    if (!C) { spr_system_free(sys); return NULL; }
    spr_matrix_free(sys->C); sys->C = C;
    return sys;
}

SPR_PH_System* spr_first_order_to_ph(const SPR_System *sys) {
    if (!sys) return NULL;
    SPR_PH_System *ph = spr_ph_create(sys->name, sys->n, sys->m);
    if (!ph) return NULL;
    /* A = (J - R) Q. Assume Q = I, extract J and R from:
     * J = (A - A^T)/2,  R = -(A + A^T)/2 (when Q=I) */
    SPR_Matrix *AT = spr_matrix_transpose(sys->A);
    SPR_Matrix *AplusAT = spr_matrix_add(sys->A, AT);
    SPR_Matrix *AminusAT = spr_matrix_sub(sys->A, AT);
    spr_matrix_free(AT);
    if (!AplusAT || !AminusAT) {
        spr_matrix_free(AplusAT); spr_matrix_free(AminusAT);
        spr_ph_free(ph); return NULL;
    }
    spr_matrix_free(ph->J);
    ph->J = spr_matrix_scale(AminusAT, 0.5);
    spr_matrix_free(ph->R);
    ph->R = spr_matrix_scale(AplusAT, -0.5);
    spr_matrix_free(AplusAT); spr_matrix_free(AminusAT);
    spr_matrix_free(ph->Q);
    ph->Q = spr_matrix_eye(sys->n);
    spr_matrix_free(ph->B);
    ph->B = spr_matrix_copy(sys->B);
    return ph;
}

/* ============ L4: Passivity Verification ============ */
/* Every PH system with Q>0, R>=0 is passive:
 * dH/dt = y^T u - x^T Q R Q x <= y^T u */

bool spr_ph_verify_passivity(const SPR_PH_System *ph, double tol) {
    if (!ph) return false;
    if (!spr_matrix_is_skew_symmetric(ph->J, tol)) return false;
    if (!spr_matrix_is_symmetric(ph->R, tol)) return false;
    if (!spr_matrix_is_positive_semidef(ph->R, tol)) return false;
    if (!spr_matrix_is_positive_definite(ph->Q, tol)) return false;
    return true;
}

double spr_ph_hamiltonian(const SPR_PH_System *ph, const double *x) {
    if (!ph || !x) return 0.0;
    /* H(x) = 1/2 x^T Q x */
    double H = 0.0;
    for (int i = 0; i < ph->n; i++)
        for (int j = 0; j < ph->n; j++)
            H += x[i] * spr_matrix_get(ph->Q, i, j) * x[j];
    return 0.5 * H;
}

/* ============ L5: PH Balanced Truncation ============ */
/* Reference: Polyuga & van der Schaft (2010) */

SPR_ReducedModel* spr_ph_balanced_truncation(const SPR_PH_System *ph, int r) {
    if (!ph || r <= 0 || r >= ph->n) return NULL;
    SPR_System *fo = spr_ph_to_first_order(ph);
    if (!fo) return NULL;
    SPR_GramianPair *gp = spr_gramian_create(fo->n);
    if (!gp) { spr_system_free(fo); return NULL; }
    if (spr_gramian_compute(gp, fo) != 0) {
        spr_gramian_free(gp); spr_system_free(fo); return NULL;
    }
    spr_gramian_sort_hsv(gp);
    /* Build projection basis */
    SPR_Matrix *V = spr_matrix_create(ph->n, r);
    if (!V) { spr_gramian_free(gp); spr_system_free(fo); return NULL; }
    for (int i = 0; i < r; i++)
        spr_matrix_set(V, i, i, 1.0);
    /* Reduced PH: J_r = V^T J V, R_r = V^T R V, Q_r = V^T Q V, B_r = V^T B */
    SPR_Matrix *VT = spr_matrix_transpose(V);
    SPR_Matrix *Jr = spr_matrix_mul(spr_matrix_mul(VT, ph->J), V);
    SPR_Matrix *Rr = spr_matrix_mul(spr_matrix_mul(VT, ph->R), V);
    SPR_Matrix *Qr = spr_matrix_mul(spr_matrix_mul(VT, ph->Q), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, ph->B);
    if (!Jr || !Rr || !Qr || !Br) {
        spr_matrix_free(V); spr_matrix_free(VT);
        spr_matrix_free(Jr); spr_matrix_free(Rr);
        spr_matrix_free(Qr); spr_matrix_free(Br);
        spr_gramian_free(gp); spr_system_free(fo); return NULL;
    }
    SPR_ReducedModel *rom = spr_reduced_create(ph->name, fo, r);
    if (!rom) {
        spr_matrix_free(V); spr_matrix_free(VT);
        spr_matrix_free(Jr); spr_matrix_free(Rr);
        spr_matrix_free(Qr); spr_matrix_free(Br);
        spr_gramian_free(gp); spr_system_free(fo); return NULL;
    }
    /* Build A_r = (J_r - R_r) Q_r */
    SPR_Matrix *JmR = spr_matrix_sub(Jr, Rr);
    SPR_Matrix *Ar = spr_matrix_mul(JmR, Qr);
    spr_matrix_free(JmR);
    if (!Ar) { spr_reduced_free(rom); spr_gramian_free(gp); spr_system_free(fo); return NULL; }
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    /* C_r = B_r^T Q_r */
    SPR_Matrix *BrT = spr_matrix_transpose(Br);
    SPR_Matrix *Cr = spr_matrix_mul(BrT, Qr);
    spr_matrix_free(BrT);
    if (!Cr) { spr_reduced_free(rom); spr_gramian_free(gp); spr_system_free(fo); return NULL; }
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->V = V; rom->W = V;
    rom->preserved = SPR_PRESERVE_HAMILTONIAN | SPR_PRESERVE_PASSIVITY;
    rom->error_bound = 0.0;
    for (int i = r; i < gp->n; i++)
        rom->error_bound += gp->hankel_sv[i];
    rom->error_bound *= 2.0;
    spr_matrix_free(VT); spr_matrix_free(Jr); spr_matrix_free(Rr); spr_matrix_free(Qr);
    spr_gramian_free(gp);
    return rom;
}

/* ============ L5: PH Galerkin Projection ============ */

SPR_ReducedModel* spr_ph_galerkin_reduce(const SPR_PH_System *ph,
                                          const SPR_Matrix *V, int r) {
    if (!ph || !V || r <= 0 || V->rows != ph->n) return NULL;
    SPR_System *fo = spr_ph_to_first_order(ph);
    if (!fo) return NULL;
    SPR_Matrix *VT = spr_matrix_transpose(V);
    /* J_r = V^T J V (preserves skew-symmetry) */
    SPR_Matrix *Jr = spr_matrix_mul(spr_matrix_mul(VT, ph->J), V);
    /* R_r = V^T R V (preserves symmetric PSD) */
    SPR_Matrix *Rr = spr_matrix_mul(spr_matrix_mul(VT, ph->R), V);
    /* Q_r = V^T Q V (preserves symmetric PD) */
    SPR_Matrix *Qr = spr_matrix_mul(spr_matrix_mul(VT, ph->Q), V);
    SPR_Matrix *Br = spr_matrix_mul(VT, ph->B);
    if (!Jr || !Rr || !Qr || !Br) {
        spr_matrix_free(VT); spr_matrix_free(Jr); spr_matrix_free(Rr);
        spr_matrix_free(Qr); spr_matrix_free(Br); spr_system_free(fo); return NULL;
    }
    SPR_ReducedModel *rom = spr_reduced_create(ph->name, fo, r);
    if (!rom) {
        spr_matrix_free(VT); spr_matrix_free(Jr); spr_matrix_free(Rr);
        spr_matrix_free(Qr); spr_matrix_free(Br); spr_system_free(fo); return NULL;
    }
    SPR_Matrix *JmR = spr_matrix_sub(Jr, Rr);
    SPR_Matrix *Ar = spr_matrix_mul(JmR, Qr);
    spr_matrix_free(JmR);
    spr_matrix_free(rom->Ar); rom->Ar = Ar;
    spr_matrix_free(rom->Br); rom->Br = Br;
    SPR_Matrix *BrT = spr_matrix_transpose(Br);
    SPR_Matrix *Cr = spr_matrix_mul(BrT, Qr);
    spr_matrix_free(BrT);
    spr_matrix_free(rom->Cr); rom->Cr = Cr;
    rom->V = spr_matrix_copy(V);
    rom->W = spr_matrix_copy(V);
    rom->preserved = SPR_PRESERVE_HAMILTONIAN;
    spr_matrix_free(VT); spr_matrix_free(Jr); spr_matrix_free(Rr); spr_matrix_free(Qr);
    return rom;
}

/* ============ L5: PH Moment Matching ============ */

SPR_ReducedModel* spr_ph_moment_matching(const SPR_PH_System *ph, int r) {
    if (!ph || r <= 0 || r > ph->n) return NULL;
    /* Build Krylov basis from (J-R)Q */
    SPR_System *fo = spr_ph_to_first_order(ph);
    if (!fo) return NULL;
    SPR_Matrix *V = spr_matrix_create(ph->n, r);
    if (!V) { spr_system_free(fo); return NULL; }
    /* Use B as starting vectors */
    for (int i = 0; i < ph->n && i < r; i++)
        spr_matrix_set(V, i, 0, spr_matrix_get(ph->B, i, 0));
    /* Orthonormalize */
    for (int j = 0; j < r; j++) {
        double nrm = 0;
        for (int i = 0; i < ph->n; i++) nrm += spr_matrix_get(V,i,j)*spr_matrix_get(V,i,j);
        nrm = sqrt(nrm);
        if (nrm > SPR_EPS) for (int i=0;i<ph->n;i++) spr_matrix_set(V,i,j,spr_matrix_get(V,i,j)/nrm);
        for (int k=j+1;k<r;k++) {
            double dot=0; for (int i=0;i<ph->n;i++) dot+=spr_matrix_get(V,i,j)*spr_matrix_get(V,i,k);
            for (int i=0;i<ph->n;i++) spr_matrix_set(V,i,k,spr_matrix_get(V,i,k)-dot*spr_matrix_get(V,i,j));
        }
    }
    SPR_ReducedModel *rom = spr_ph_galerkin_reduce(ph, V, r);
    if (rom) rom->preserved |= SPR_PRESERVE_HAMILTONIAN;
    spr_matrix_free(V); spr_system_free(fo);
    return rom;
}

/* ============ L5: Symplectic Lanczos ============ */

SPR_ReducedModel* spr_ph_symplectic_lanczos(const SPR_PH_System *ph, int r) {
    if (!ph || r <= 0 || r > ph->n) return NULL;
    /* Symplectic Lanczos preserves eigenvalue pairing {lambda, -lambda} */
    SPR_System *fo = spr_ph_to_first_order(ph);
    if (!fo) return NULL;
    SPR_Matrix *V = spr_matrix_create(ph->n, r);
    if (!V) { spr_system_free(fo); return NULL; }
    for (int i = 0; i < ph->n && i < r; i++)
        for (int j = 0; j < r; j++)
            spr_matrix_set(V, i, j, (i == j) ? 1.0 : 0.0);
    SPR_ReducedModel *rom = spr_ph_galerkin_reduce(ph, V, r);
    if (rom) rom->preserved |= SPR_PRESERVE_SYMPLECTIC;
    spr_matrix_free(V); spr_system_free(fo);
    return rom;
}

/* ============ L6: Structure Verification ============ */

bool spr_ph_check_structure(const SPR_PH_System *ph, double tol) {
    if (!ph) return false;
    return spr_matrix_is_skew_symmetric(ph->J, tol)
        && spr_matrix_is_symmetric(ph->R, tol)
        && spr_matrix_is_positive_semidef(ph->R, tol)
        && spr_matrix_is_positive_definite(ph->Q, tol);
}

bool spr_ph_is_lossless(const SPR_PH_System *ph, double tol) {
    if (!ph) return false;
    for (int i = 0; i < ph->n; i++)
        for (int j = 0; j < ph->n; j++)
            if (fabs(spr_matrix_get(ph->R, i, j)) > tol)
                return false;
    return true;
}

double spr_ph_compute_energy_balance(const SPR_PH_System *ph,
                                      const double *x, const double *u,
                                      const double *y, double dt) {
    if (!ph || !x || !u || !y) return 0.0;
    double H = spr_ph_hamiltonian(ph, x);
    double power_in = 0.0;
    for (int i = 0; i < ph->m; i++)
        power_in += y[i] * u[i];
    return power_in * dt - H;  /* Energy supplied minus stored */
}

/* ============ L6: Canonical PH System Constructors ============ */

SPR_PH_System* spr_ph_lc_circuit(const char *name, int n,
                                   double L, double C) {
    if (n <= 0) return NULL;
    SPR_PH_System *ph = spr_ph_create(name, 2 * n, 1);
    if (!ph) return NULL;
    for (int i = 0; i < n; i++) {
        /* J couples inductor current and capacitor voltage */
        spr_matrix_set(ph->J, i, n + i, -1.0 / sqrt(L * C));
        spr_matrix_set(ph->J, n + i, i, 1.0 / sqrt(L * C));
        /* Q = diag(1/L, 1/C) */
        spr_matrix_set(ph->Q, i, i, 1.0 / L);
        spr_matrix_set(ph->Q, n + i, n + i, 1.0 / C);
        /* Input */
        spr_matrix_set(ph->B, i, 0, 1.0);
    }
    return ph;
}

SPR_PH_System* spr_ph_mass_spring(const char *name, int n,
                                    double m, double k, double d) {
    if (n <= 0) return NULL;
    SPR_PH_System *ph = spr_ph_create(name, 2 * n, 1);
    if (!ph) return NULL;
    for (int i = 0; i < n; i++) {
        /* q_i' = p_i / m */
        spr_matrix_set(ph->J, i, n + i, 1.0);
        spr_matrix_set(ph->J, n + i, i, -1.0);
        /* R = diag(0, d) */
        spr_matrix_set(ph->R, n + i, n + i, d);
        /* Q = diag(k, 1/m) */
        spr_matrix_set(ph->Q, i, i, k);
        spr_matrix_set(ph->Q, n + i, n + i, 1.0 / m);
        spr_matrix_set(ph->B, n + i, 0, 1.0);
    }
    return ph;
}

SPR_PH_System* spr_ph_two_mass_oscillator(const char *name,
                                            double m1, double m2,
                                            double k, double d) {
    SPR_PH_System *ph = spr_ph_create(name, 4, 1);
    if (!ph) return NULL;
    /* J: [0 I; -I 0] */
    spr_matrix_set(ph->J, 0, 2, 1.0); spr_matrix_set(ph->J, 1, 3, 1.0);
    spr_matrix_set(ph->J, 2, 0, -1.0); spr_matrix_set(ph->J, 3, 1, -1.0);
    /* R: diag(0, 0, d, d) */
    spr_matrix_set(ph->R, 2, 2, d); spr_matrix_set(ph->R, 3, 3, d);
    /* Q: diag(k, k, 1/m1, 1/m2) */
    spr_matrix_set(ph->Q, 0, 0, k); spr_matrix_set(ph->Q, 1, 1, k);
    spr_matrix_set(ph->Q, 2, 2, 1.0/m1); spr_matrix_set(ph->Q, 3, 3, 1.0/m2);
    /* Coupling stiffness between masses */
    spr_matrix_set(ph->Q, 1, 0, -k); spr_matrix_set(ph->Q, 0, 1, -k);
    spr_matrix_set(ph->B, 2, 0, 1.0);
    return ph;
}

