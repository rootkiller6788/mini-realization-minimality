#include "pod_core.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("==========================================\n");
    printf("  POD-Based Model Reduction — Overview\n");
    printf("==========================================\n\n");

    printf("POD (Proper Orthogonal Decomposition) extracts optimal\n");
    printf("low-dimensional bases from simulation data.\n\n");

    printf("Workflow:\n");
    printf("  1. Collect snapshots X = [x(t_1), ..., x(t_m)]\n");
    printf("  2. Compute SVD: X = U Σ V^T\n");
    printf("  3. Truncate: keep first k modes (k << n)\n");
    printf("  4. Project dynamics: A_r = Φ^T A Φ\n");
    printf("  5. Simulate ROM: da/dt = A_r a + B_r u  (O(k³) per step)\n\n");

    printf("Key properties:\n");
    printf("  - Optimality: Φ_k minimizes ‖X - Φ_k Φ_k^T X‖_F\n");
    printf("  - Error bound: σ_{k+1} (Eckart-Young-Mirsky)\n");
    printf("  - Energy capture: η_k = Σ_{i=1}^k σ_i² / Σ σ_i²\n\n");

    printf("Available tools:\n");
    printf("  - Method of Snapshots (Sirovich, 1987)\n");
    printf("  - DEIM (Chaturantabut & Sorensen, 2010)\n");
    printf("  - Quadratic Galerkin (Holmes et al., 1996)\n");
    printf("  - LSPG/Petrov-Galerkin (Carlberg et al., 2013)\n");
    printf("  - Q-DEIM via QR with column pivoting\n");
    printf("  - Gappy POD for data assimilation\n\n");

    printf("Run examples:\n");
    printf("  make demo\n\n");

    printf("==========================================\n");
    return 0;
}
