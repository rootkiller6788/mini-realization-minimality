#include "spr_core.h"
#include "spr_port_hamiltonian.h"
#include <stdio.h>
int main(void) {
    printf("=== Example 3: Port-Hamiltonian System Reduction ===
");
    SPR_PH_System *ph = spr_ph_two_mass_oscillator("2Mass", 1.0, 2.0, 10.0, 0.1);
    if (!ph) { printf("ERROR
"); return 1; }
    printf("Full-order: %d states, passive: %s
", ph->n,
        spr_ph_verify_passivity(ph, 1e-8) ? "YES" : "NO");
    SPR_ReducedModel *rom = spr_ph_balanced_truncation(ph, 2);
    if (!rom) { printf("ERROR: PH BT failed
"); spr_ph_free(ph); return 1; }
    printf("Reduced: %d states, preserved: 0x%04x
", rom->r, rom->preserved);
    spr_reduced_free(rom); spr_ph_free(ph);
    printf("Example 3 done.
");
    return 0;
}
