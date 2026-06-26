# Knowledge Graph - Krylov Subspace Methods

## L1: Definitions
- Krylov subspace, Arnoldi decomposition, Lanczos decomposition
- Hessenberg matrix, tridiagonal matrix, Ritz values
- Moment of transfer function, model reduction, Gram-Schmidt
- Grade of a vector w.r.t. matrix

## L2: Core Concepts
- Krylov subspace dimension, invariant subspace detection
- Projection methods (Galerkin vs Petrov-Galerkin)
- Rayleigh quotient, bi-orthogonality, moment matching
- Passivity and stability preservation

## L3: Mathematical Structures
- Matrix (column-major), Vector, Hessenberg, Tridiagonal structures
- Krylov basis, projection matrices, transfer function
- Sylvester/Lyapunov equation structures

## L4: Fundamental Theorems
- Arnoldi decomposition theorem (existence and uniqueness)
- Ritz convergence theorem (eigenvalues of H_k -> A)
- Lanczos tridiagonal theorem (symmetric H_k)
- Moment matching theorem (Krylov preserves moments)
- Saad optimality (Arnoldi minimizes residual)
- Pade approximation (Krylov = Pade)
- CG finite termination (<= n steps)
- GMRES monotonic convergence
- ADI linear convergence (Zolotarev rate)

## L5: Algorithms/Methods
- Arnoldi (MGS, DGKS reorthogonalization)
- Lanczos (symmetric, non-symmetric, semi-orthogonal)
- CG, MINRES, GMRES (linear solvers)
- Rational Arnoldi/Lanczos, Shift-and-invert Arnoldi
- Extended Krylov, RKFIT, Zolotarev shifts
- QR algorithm for Hessenberg eigenvalues
- Tridiagonal eigenvalue (bisection + inverse iteration)
- Model reduction: one-sided, two-sided, SPRIM
- Low-rank ADI, Krylov-Galerkin Lyapunov
- Discrete Lyapunov, Sylvester via block Krylov
- ADI optimal shift selection (Penzl)

## L6: Canonical Problems
- Model order reduction (moment matching)
- Large eigenvalue computation (Arnoldi/Lanczos)
- Large linear system solve (GMRES/CG/MINRES)
- Transfer function evaluation
- Gramian computation
- Hankel singular values

## L7: Applications
- Building structure (earthquake engineering)
- RC ladder circuit (VLSI interconnect)
- Flexible beam (NASA benchmark)
- Power grid stability (smart grid)
- PageRank (Krylov acceleration)
- Boeing 747 lateral stability
- Time-varying model reduction (adaptive)
- Monte Carlo Krylov (stochastic systems)

## L8: Advanced Topics
- Rational Krylov, Implicitly restarted Arnoldi (IRA)
- DGKS reorthogonalization, Look-ahead Lanczos
- Semi-orthogonal Lanczos, SPRIM, IRKA
- Time-varying systems, Stochastic Krylov
- Deflation techniques

## L9: Research Frontiers
- Randomized Krylov methods (sketching)
- Tensorized Krylov subspaces
- Nonlinear Krylov methods
- GPU-accelerated Krylov
- ML-enhanced shift selection