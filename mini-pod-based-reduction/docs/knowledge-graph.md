# POD-Based Model Reduction — Knowledge Graph

## L1: Definitions (Complete)
- PODMode — Single proper orthogonal mode
- PODBasis — Set of k orthonormal basis vectors
- Snapshot — One realization of system state
- SnapshotMatrix — Collection of m snapshots (n × m)
- SVDecomposition — Economy SVD result
- CorrelationMatrix — C = X^T X (method of snapshots)
- PODDecomposition — Complete POD result bundle
- LinearROM — Linear reduced-order model
- NonlinearROM — Nonlinear reduced-order model
- QuadraticROM — Precomputed quadratic tensor ROM
- NavierStokesROM — NS-specific reduced operators
- DEIMData — Discrete Empirical Interpolation data
- DEIMROM — DEIM-accelerated ROM
- PODOption — Configuration parameters
- PODTruncationCriterion — Energy-based mode selection
- PODSnapshotStrategy — Snapshot collection method
- PODNormalization — Data preprocessing
- PODROMType — ROM classification
- PODIntegrationMethod — Time integration
- Matrix, Vector — Dense linear algebra types

## L2: Core Concepts (Complete)
- Proper Orthogonal Decomposition (POD)
- Method of Snapshots (Sirovich, 1987)
- Galerkin projection for dynamical systems
- Energy-based mode truncation
- Offline/online decomposition
- Discrete Empirical Interpolation (DEIM)
- Snapshot collection strategies
- Reduced-order modeling (ROM)
- Orthonormal basis optimality
- Kolmogorov n-width

## L3: Mathematical Structures (Complete)
- Singular Value Decomposition (SVD)
- Correlation matrix C = X^T X
- Gram matrix G = X X^T
- Economy SVD for n ≫ m
- Quadratic tensor Q_r for Galerkin ROM
- Viscous operator L_{ij} = -(∇Φ_i, ∇Φ_j)
- Convective operator Q_{ijk} = (Φ_i, (Φ_j·∇)Φ_k)
- Skew-symmetry for energy conservation
- Matrix structures: row-major dense, symmetric
- Finite difference gradient approximation

## L4: Fundamental Laws (Complete)
- Eckart-Young-Mirsky Theorem (1936)
- POD optimality (energy maximization)
- Schmidt decomposition
- Error bound: ‖X - X_k‖_2 = σ_{k+1}
- DEIM error decomposition bound
- Galerkin orthogonality
- Kolmogorov n-width optimality
- Correlation matrix symmetry
- Gram matrix positive semidefiniteness

## L5: Algorithms/Methods (Complete)
- Method of Snapshots SVD
- Economy SVD (QR + Jacobi)
- Power iteration with deflation (eigendecomposition)
- QR decomposition (Householder reflections)
- QR with column pivoting (Q-DEIM)
- Greedy DEIM point selection
- Gram-Schmidt orthogonalization (CGS, MGS, MGS2)
- LU decomposition with partial pivoting
- Barycentric Lagrange ROM interpolation
- Adaptive snapshot collection
- Latin Hypercube Sampling (LHS)
- Gappy POD reconstruction
- Incremental POD basis update
- Petrov-Galerkin (LSPG) projection
- Box-Muller random normal generation

## L6: Canonical Problems (Complete)
- 1D Heat Equation ROM (parabolic PDE)
- Cylinder Wake ROM (Navier-Stokes type)
- Structural Dynamics ROM (nonlinear beam)
- Convection onset (Rayleigh-Benard analog)
- Brusselator chemical oscillator (structural basis)

## L7: Applications (Partial+)
- Fluid dynamics: vortex shedding POD
- Structural mechanics: nonlinear beam ROM
- Thermal systems: heat equation ROM
- HVAC/building energy modeling (thermal ROM)
- Wind turbine blade modeling (structural ROM)
- Turbulence modeling (coherent structures)

## L8: Advanced Topics (Partial+)
- DEIM for nonlinear ROM acceleration
- LSPG/Petrov-Galerkin stabilization
- Incremental/streaming POD
- Gappy POD for data assimilation
- Q-DEIM via QR pivoting
- Parametric ROM interpolation
- Balanced POD
- Nonlinear manifold ROM

## L9: Research Frontiers (Partial)
- Machine learning enhanced POD (autoencoder ROM)
- POD in digital twins
- POD for optimal control design
- Time-varying POD for non-stationary flows
- Hierarchical POD for multiscale systems
- POD with uncertainty quantification
