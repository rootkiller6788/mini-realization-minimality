# Course Tree — mini-interpolatory-reduction

## Prerequisite Knowledge Dependencies

```
Linear Algebra (Matrix ops, SVD, QR)
    │
    ├── Linear Systems Theory (State-space, transfer functions)
    │       │
    │       ├── Model Order Reduction (MOR) overview
    │       │       │
    │       │       ├── Balanced Truncation (SVD-based)
    │       │       │
    │       │       └── ★ INTERPOLATORY REDUCTION (this module)
    │       │               │
    │       │               ├── Rational Interpolation Theory
    │       │               ├── Krylov Subspace Methods
    │       │               ├── Moment Matching Framework
    │       │               ├── IRKA (H₂-Optimal)
    │       │               └── Tangential Interpolation (MIMO)
    │       │
    │       └── Numerical Linear Algebra
    │               ├── Arnoldi Iteration
    │               ├── Lanczos Iteration
    │               ├── Rational Krylov
    │               └── Block Krylov Methods
    │
    └── Optimization (H₂ optimality, Wilson conditions)
```

## Internal Dependencies

```
interpolatory_reduction.h (core types)
    │
    ├── krylov_reduction.h (Arnoldi, Lanczos, rational Krylov)
    │
    ├── moment_matching.h (moment computation, Ho-Kalman)
    │
    ├── rational_interpolation.h (Lagrange, barycentric, Loewner)
    │
    ├── irka.h (IRKA, H₂ error, shift management)
    │       │
    │       └── depends on: krylov_reduction.h, interpolatory_reduction.h
    │
    └── tangential_interpolation.h (MIMO, bitangential)
            │
            └── depends on: irka.h, interpolatory_reduction.h
```

## What This Module Enables (Downstream)

- Structure-preserving MOR
- Nonlinear model reduction
- Parametric model order reduction (pMOR)
- Data-driven system identification
- Real-time control with reduced-order models
