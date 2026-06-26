# Knowledge Graph — mini-balance-truncation

## L1: Definitions (Complete)
- LTI System (A, B, C, D)
- Controllability Gramian W_c
- Observability Gramian W_o
- Hankel Singular Values (HSV) sigma_i
- Balanced Realization
- Model Order Reduction
- Truncated System
- Hankel Operator
- Cross-Gramian
- Empirical Gramians
- Singular Perturbation Approximation

## L2: Core Concepts (Complete)
- State-space representation
- Controllability and observability
- Lyapunov stability theory
- Gramian balancing principle
- Energy interpretation of Gramians
- Relative error bounds
- Stability preservation in reduction
- Frequency-domain interpretation
- Time-domain error metrics
- Minimal realization theory

## L3: Mathematical Structures (Complete)
- LTI system matrices (n x n, n x m, p x n, p x m)
- Symmetric positive definite Gramian matrices
- Singular value decomposition (SVD)
- Schur decomposition
- Cholesky factorization
- Eigenvalue decomposition (QR algorithm, Jacobi method)
- Matrix exponential
- Hessenberg form
- QR algorithm with Francis double-shift
- Matrix rank via QR with column pivoting

## L4: Fundamental Laws (Complete)
- Lyapunov equation: A X + X A' + Q = 0
- Moore's balancing theorem (1981)
- Glover's H-infinity error bound (1984)
- Pernebo-Silverman stability preservation (1982)
- Hankel singular values as similarity invariants
- Error lower bound: sigma_{r+1} <= ||G - G_r||_inf
- H2 error bound (Gugercin & Antoulas, 2004)
- Stein equation: A X A' - X + Q = 0
- Kalman controllability rank condition
- Kalman observability rank condition

## L5: Algorithms/Methods (Complete)
- Bartels-Stewart Lyapunov solver
- Hammarling's Cholesky factor method
- Square-root balanced truncation (Laub et al.)
- Direct Gramian-based balanced truncation
- Hankel SVD computation
- SVD via eigenvalue decomposition of A'A
- Jacobi eigenvalue for symmetric matrices
- Matrix sign function method
- ADI iteration (Alternating Direction Implicit)
- Penzl's ADI shift selection heuristic
- Modal truncation
- Krylov subspace moment matching
- POD-based reduction

## L6: Canonical Problems (Complete)
- Heat equation (1D PDE discretization)
- CD player mechanism (SLICOT benchmark)
- Building vibration model (LA hospital benchmark)
- Random stable system generation

## L7: Applications (Complete)
- Structural vibration reduction
- Mechanical system model reduction
- Building seismic response modeling
- Thermal system reduction
- System interconnection analysis (series, parallel, feedback)

## L8: Advanced Topics (Partial)
- Frequency-weighted balanced truncation (Enns, 1984) — implemented
- Time-limited balanced truncation — stub
- Cross-Gramian method for SISO — implemented
- Empirical Gramians (Lall, Marsden, Glavaski 2002) — stub
- Singular perturbation approximation — implemented
- DC gain matching — implemented

## L9: Research Frontiers (Partial)
- Nonlinear balanced truncation — documented
- Data-driven balanced truncation — documented
- Low-rank ADI for large-scale systems — stub
- Implicitly restarted Arnoldi for HSVs — stub
