#include "spr_core.h"
#include "spr_lagrangian.h"
#include <stdio.h>
int main(void) {
    printf("=== Example 1: Mass-Spring-Damper Chain Reduction ===
");
    SPR_SO_System *chain = spr_so_mass_spring_chain("Chain", 5, 1.0, 0.1, 100.0);
    if (!chain) { printf("ERROR
"); return 1; }
    printf("Full-order: %d DOF, %d states
", chain->n2, 2*chain->n2);
    double w[5]; spr_so_natural_frequencies(chain, w, 5);
    printf("Natural freq (1st): %.3f rad/s
", w[0]);
    SPR_ReducedModel *rom = spr_so_balanced_truncation(chain, 2);
    if (!rom) { printf("ERROR: reduction failed
"); spr_so_free(chain); return 1; }
    printf("Reduced: %d states, Hinf error bound: %.6e
", rom->r, rom->error_bound);
    spr_reduced_free(rom); spr_so_free(chain);
    printf("Example 1 done.
");
    return 0;
}
