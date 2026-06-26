#include "spr_core.h"
#include "spr_passivity.h"
#include <stdio.h>
int main(void) {
    printf("=== Example 2: RLC Circuit Passive Reduction ===
");
    double R[]={0.1,0.1,0.1}, L[]={1e-6,1e-6,1e-6}, C[]={1e-9,1e-9,1e-9};
    SPR_System *rlc = spr_system_rlc_circuit("RLC", 3, R, L, C);
    if (!rlc) { printf("ERROR
"); return 1; }
    printf("Full-order: %d nodes, %d states
", 3, rlc->n);
    SPR_ReducedModel *rom = spr_prbt_reduce(rlc, 2);
    if (!rom) { printf("ERROR: PRBT failed
"); spr_system_free(rlc); return 1; }
    printf("Reduced: %d states, passive: %s
", rom->r,
        spr_reduced_is_passive(rom, 1e-8) ? "YES" : "NO");
    spr_reduced_free(rom); spr_system_free(rlc);
    printf("Example 2 done.
");
    return 0;
}
