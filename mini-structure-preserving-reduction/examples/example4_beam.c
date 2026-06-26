#include "spr_core.h"
#include "spr_lagrangian.h"
#include <stdio.h>
int main(void) {
    printf("=== Example 4: Euler-Bernoulli Beam (NASA/Boeing) ===
");
    SPR_SO_System *beam = spr_so_euler_bernoulli_beam("Beam", 10, 32.0, 5e7, 500.0);
    if (!beam) { printf("ERROR
"); return 1; }
    printf("Full-order: %d elements, %d states
", beam->n2, 2*beam->n2);
    double w[5]; spr_so_natural_frequencies(beam, w, 5);
    printf("Fundamental freq: %.4f rad/s (%.3f Hz)
", w[0], w[0]/(2*3.14159));
    SPR_ReducedModel *rom = spr_so_balanced_truncation(beam, 2);
    if (!rom) { printf("ERROR: reduction failed
"); spr_so_free(beam); return 1; }
    printf("Reduced: %d states, error bound: %.6e
", rom->r, rom->error_bound);
    spr_reduced_free(rom); spr_so_free(beam);
    printf("Example 4 done.
");
    return 0;
}
