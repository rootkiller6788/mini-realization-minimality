# Course Dependency Tree

## Prerequisites
```
Linear Algebra -> Numerical Linear Algebra -> State-Space Control
  -> KRYLOV SUBSPACE METHODS (this module)
    -> Arnoldi + Lanczos (core building blocks)
      -> GMRES, CG, MINRES (linear solvers)
      -> Eigenvalue computation (Ritz values)
      -> Model Order Reduction (moment matching)
    -> Rational Krylov
      -> IRKA (H2 optimal reduction)
      -> RKFIT (rational approximation)
    -> Lyapunov/Sylvester Solvers
      -> ADI + Krylov (low-rank Gramians)
      -> Balanced Truncation
    -> Applications
      -> Circuit simulation (VLSI)
      -> Structural dynamics
      -> Control design (aircraft, power grid)
```

## Post-dependencies
- H-infinity Control, MPC with ROMs
- Uncertainty quantification, Digital twins

## L9: Research Frontiers
- Randomized numerical linear algebra
- Tensor train decompositions
- Physics-informed ML + MOR
- Quantum algorithms for linear systems
