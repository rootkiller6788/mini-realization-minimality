# Knowledge Graph — mini-model-order-reduction

## L1: Definitions (Complete)
- LTISystem: Continuous-time LTI state-space (A,B,C,D)
- DTLTISystem: Discrete-time LTI system
- ControllabilityGramian: P from Lyapunov eqn A P + P A^T + B B^T = 0
- ObservabilityGramian: Q from A^T Q + Q A + C^T C = 0
- HankelSingularValues: sigma_i = sqrt(lambda_i(PQ))
- MORMethod: Enumeration of 10 reduction method families
- ReductionResult: Post-reduction diagnostics
- SnapshotMatrix: POD data matrix
- PODBasis: Proper Orthogonal Decomposition modes
- KrylovBasis: Orthonormal basis for Krylov subspace
- EigenDecomposition: Real Schur form eigenvalues
- BalancedRealization: State-space with equal diagonal Gramians
- PadeApproximant: Rational transfer function approximation
- ErrorSystem: G_e(s) = G(s) - G_r(s)

## L2: Core Concepts (Complete)
- Transfer function evaluation G(s) = C(sI-A)^{-1}B + D
- H-infinity norm via frequency sweep
- H-2 norm via Gramian trace
- Asymptotic stability (Hurwitz property)
- Controllability rank condition
- Observability rank condition
- McMillan degree = rank of Hankel matrix
- Frequency response over grid
- Markov parameters H_k = C A^k B
- Impulse response y(t) = C e^{At} B
- Step response via numerical integration
- Controllability/observability matrices

## L3: Math Structures (Complete)
- State-space matrices in row-major storage
- Gramian matrices (symmetric positive semidefinite)
- Hankel operator (input-output mapping)
- Cholesky decomposition L L^T
- QR decomposition (Householder reflectors)
- Singular Value Decomposition (Golub-Reinsch)
- Symmetric eigenvalue decomposition (Jacobi)
- Real Schur decomposition (QR iteration)
- LU factorization with partial pivoting
- Matrix exponential via Taylor series
- Kronecker product for Lyapunov solver

## L4: Fundamental Laws (Complete)
- Bartels-Stewart algorithm: O(n^3) Lyapunov solver
- Lyapunov unique solvability: lambda_i(A) + lambda_j(A) != 0
- Discrete-time Lyapunov: lambda_i(A) * lambda_j(A) != 1
- Enns-Glover H-inf error bound: ||G - G_r||_inf <= 2 sum tail HSVs
- H-2 error bound: ||G - G_r||_2 <= sqrt(2 sum tail sigma_i^2)
- HSV similarity invariance under state transformation
- Moment matching: 2k moments via k Krylov steps
- Stability preservation with HSV gap condition
- DC gain preservation under singular perturbation
- Schmidt-Eckart-Young-Mirsky POD optimality
- Cross Gramian: |lambda_i(X)| = sigma_i for SISO

## L5: Algorithms/Methods (Complete)
- Balanced Truncation (Moore 1981)
- Square-Root Balanced Truncation (Laub et al. 1987)
- Balanced Residualization / Singular Perturbation
- Balancing-Free Square-Root method (Varga-Anderson 2001)
- Frequency-Weighted Balanced Truncation
- Block Arnoldi Process (Saad 1980)
- Block Lanczos Process (symmetric systems)
- Two-Sided Lanczos (non-symmetric)
- Rational Arnoldi with shift points
- IRKA: Iterative Rational Krylov Algorithm (Gugercin et al. 2008)
- Petrov-Galerkin projection framework
- POD via Direct SVD of snapshot matrix
- Method of Snapshots (Sirovich 1987)
- Balanced POD (Rowley 2005)
- POD-Galerkin model reduction
- POD rank selection by energy criterion
- Impulse response snapshot generation
- Frequency-domain snapshot generation
- Grassmann manifold interpolation
- Modal truncation with dominance ranking
- Dominant Pole Algorithm (simplified)
- Singular perturbation approximation
- Time-scale separation analysis
- Structure-preserving second-order reduction
- Composite reduction (modal + balanced)
- HSV-based order selection (energy/gap/absolute/decay)

## L6: Canonical Problems (Complete)
1. 1D Heat Equation — Balanced truncation of finite-difference model
2. Mass-Spring-Damper Chain — Modal truncation + second-order reduction
3. RLC Ladder Network — Krylov moment matching vs balanced truncation

## L7: Applications (Partial+)
1. Boeing 747 flutter suppression model reduction (aeroelasticity)
2. VLSI interconnect parasitic extraction (RLC network reduction)
3. Building structural dynamics (FEM model reduction)

## L8: Advanced Topics (Partial)
1. Frequency-weighted balanced truncation (implemented)
2. Balanced POD for large-scale systems (implemented)
3. Time-scale separation analysis (implemented)
4. Structure-preserving reduction for second-order systems (implemented)
5. Time-varying system reduction (documented, not implemented)

## L9: Research Frontiers (Partial)
1. Data-driven MOR (Loewner framework, documented)
2. Parametric MOR (pMOR) with Grassmann interpolation (implemented)
3. Nonlinear MOR: TPWL, DEIM (stubs, not full implementation)
4. Machine learning for MOR (documented)
5. Randomized SVD for large-scale POD (documented)
