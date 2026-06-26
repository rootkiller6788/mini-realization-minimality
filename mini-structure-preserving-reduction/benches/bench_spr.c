#include "spr_core.h"
#include "spr_projection.h"
#include <stdio.h>
#include <time.h>
int main(void) {
    printf("=== SPR Performance Benchmark ===\n");
    clock_t start = clock();
    SPR_System *sys = spr_system_create("bench", SPR_STRUCT_NONE, 6, 1, 1);
    for (int i = 0; i < 6; i++) spr_matrix_set(sys->A, i, i, -(i + 1));
    spr_matrix_set(sys->B, 0, 0, 1); spr_matrix_set(sys->C, 0, 0, 1);
    for (int iter = 0; iter < 1000; iter++) {
        SPR_ReducedModel *rom = spr_projection_balanced_truncation(sys, 3);
        spr_reduced_free(rom);
    }
    clock_t end = clock();
    double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
    printf("1000 BT reductions of 6->3 state system: %.3f s\n", elapsed);
    spr_system_free(sys);
    printf("Benchmark complete.\n");
    return 0;
}
