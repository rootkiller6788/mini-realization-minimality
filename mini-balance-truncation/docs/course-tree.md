# Course Tree — mini-balance-truncation

## Prerequisites (dependencies)

```
Linear Algebra
  ├── Matrix operations (mul, inv, transpose)
  ├── Eigenvalue decomposition
  └── Singular value decomposition
        │
Control Theory Fundamentals
  ├── State-space representation (A,B,C,D)
  ├── Controllability and observability
  └── Stability (Lyapunov)
        │
Numerical Linear Algebra
  ├── QR algorithm (Francis)
  ├── Schur decomposition
  ├── Cholesky factorization
  └── Gauss elimination
        │
        ▼
  mini-balance-truncation
        │
        ├── L1: LTI system types and Gramian definitions
        ├── L2: Controllability/observability analysis
        ├── L3: Lyapunov equation solvers
        ├── L4: Moore balancing theorem
        ├── L5: Balanced truncation algorithms
        ├── L6: Benchmark problems
        ├── L7: System interconnection applications
        ├── L8: Frequency-weighted and cross-Gramian methods
        └── L9: Research frontiers (nonlinear, data-driven)
              │
              ▼
        Sibling modules:
        ├── mini-hankel-norm-approximation
        ├── mini-krylov-subspace-method
        ├── mini-pod-based-reduction
        ├── mini-interpolatory-reduction
        └── mini-structure-preserving-reduction
```

## Internal Dependency Graph

```
state_space.h ────► state_space.c
     │
     ▼
gramian.h ────► gramian.c
     │              │
     │              ▼
     │         lyapunov.h ────► lyapunov.c
     │
     ▼
hankel_svd.h ────► hankel_svd.c
     │
     ▼
balance_truncation.h ────► balance_truncation.c
     │
     ▼
error_bound.h ────► error_bound.c
     │
     ▼
model_reduction.h ────► model_reduction.c
```

## Research Frontiers (L9)

Future extensions:
- Nonlinear balanced truncation via empirical Gramians
- Data-driven balanced truncation (Loewner framework)
- Structure-preserving BT for second-order systems
- Parametric model order reduction (pMOR)
- Low-rank ADI for large-scale Lyapunov equations
- Tensor-structured balanced truncation
