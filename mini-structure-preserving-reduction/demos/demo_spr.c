#include "spr_core.h"
#include "spr_lagrangian.h"
#include "spr_port_hamiltonian.h"
#include "spr_passivity.h"
#include <stdio.h>
int main(void) {
    printf("=== SPR Demo: Structure-Preserving Reduction ===\n\n");
    printf("[1] Second-Order System Reduction\n");
    SPR_SO_System *chain = spr_so_mass_spring_chain("DemoChain", 3, 1.0, 0.1, 100.0);
    printf("    3-DOF chain: %d states (second-order)\n", 2 * chain->n2);
    SPR_ReducedModel *r1 = spr_so_balanced_truncation(chain, 1);
    printf("    Reduced to %d states, error bound: %.6e\n", r1->r, r1->error_bound);
    spr_reduced_free(r1); spr_so_free(chain);
    printf("\n[2] Port-Hamiltonian System Reduction\n");
    SPR_PH_System *ph = spr_ph_two_mass_oscillator("DemoPH", 1.0, 2.0, 10.0, 0.1);
    printf("    PH system: %d states, lossless: %s\n", ph->n,
        spr_ph_is_lossless(ph, 1e-8) ? "YES" : "NO");
    SPR_ReducedModel *r2 = spr_ph_balanced_truncation(ph, 2);
    printf("    Reduced to %d states, preserved: 0x%04x\n", r2->r, r2->preserved);
    spr_reduced_free(r2); spr_ph_free(ph);
    printf("\n[3] RLC Network Passivity-Preserving Reduction\n");
    double R[] = {0.1, 0.1, 0.1}, L[] = {1e-6, 1e-6, 1e-6}, C[] = {1e-9, 1e-9, 1e-9};
    SPR_System *rlc = spr_system_rlc_circuit("DemoRLC", 3, R, L, C);
    printf("    RLC network: %d states\n", rlc->n);
    SPR_ReducedModel *r3 = spr_prbt_reduce(rlc, 2);
    printf("    Reduced to %d states, passive: %s\n", r3->r,
        spr_reduced_is_passive(r3, 1e-8) ? "YES" : "NO");
    spr_reduced_free(r3); spr_system_free(rlc);
    printf("\nDemo completed.\n");
    return 0;
}
