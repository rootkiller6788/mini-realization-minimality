# Course Tree — mini-model-order-reduction

## Prerequisite Knowledge Graph



## Internal Module Dependencies



## External Dependencies

- C11 standard library (stdlib, string, math, float, stdbool)
- No external libraries required
- No LAPACK/BLAS dependency (self-contained implementations)
- gcc or compatible C compiler

## Learn Path (Recommended Order)

1. Read mor_core.h for data structures and API overview
2. Study mor_core.c for matrix operations, Lyapunov solvers
3. Study mor_balanced.c for balanced truncation (most common method)
4. Study mor_modal.c for eigenvalue-based reduction
5. Study mor_pod.c for data-driven reduction
6. Study mor_krylov.c for moment-matching methods
7. Run tests/test_mor.c to see usage patterns
8. Examine examples/ for end-to-end problem solving
