# Knowledge Graph - Structure-Preserving Model Reduction

## L1: Definitions (Complete)
- SPR_Matrix, SPR_Vector, SPR_SparseMatrix - matrix/vector types
- SPR_System - descriptor system (E,A,B,C,D)
- SPR_ReducedModel - reduced-order model with bases
- SPR_GramianPair - controllability/observability Gramians
- SPR_SO_System - second-order system (M,D,K,F)
- SPR_PH_System - port-Hamiltonian system (J,R,Q,B)
- SPR_StructureType - structure classification enum
- SPR_SymmetryType - symmetry classification enum
- Structure preservation bitmask flags
- SPR_ProjectionType - projection method types

## L2: Core Concepts (Complete)
- Structure-preserving reduction
- Galerkin vs Petrov-Galerkin projection
- Stability preservation
- Passivity preservation
- Symmetry preservation
- Second-order form preservation
- Hamiltonian structure preservation
- Energy balance of PH systems
- Hankel singular values and balanced realization
- Error bound for balanced truncation

## L3: Mathematical Structures (Complete)
- Row-major flat matrix representation
- Cholesky decomposition (A = L L^T)
- QR decomposition (modified Gram-Schmidt)
- SVD via Jacobi eigenvalue algorithm
- Sylvester equation solver (Kronecker formulation)
- Lyapunov equation via Sylvester
- Eigenvalue computation (quadratic/cubic formulas)
- Eigenvalue extremes via power iteration
- Controllability/observability Gramians

## L4: Fundamental Theorems (Complete)
1. Symmetry preservation under Galerkin projection
2. Positive definiteness preservation
3. Second-order form preservation
4. Stability preservation for SO systems
5. Passivity of port-Hamiltonian systems (dH/dt <= y^T u)
6. Balanced truncation error bound (||G-Gr||_inf <= 2 sum sigma)
7. Passivity preservation of PRBT
8. Energy conservation in lossless PH systems (R=0)

## L5: Algorithms/Methods (Complete)
- Structure-preserving Galerkin projection
- SO balanced truncation (SOBT)
- Second-order Arnoldi (SOAR)
- SO POD reduction
- PH balanced truncation
- PH Galerkin projection
- PH moment matching
- Symplectic Lanczos
- Positive-real balanced truncation (PRBT)
- Passivity-preserving IRKA
- Passivity-preserving POD
- Bounded-real balanced truncation (BRBT)
- Symmetry-preserving balanced truncation
- Symmetric Lanczos
- Reciprocial system reduction
- Circulant structure reduction
- Standard balanced truncation
- Arnoldi projection
- Two-sided Lanczos
- IRKA (Iterative Rational Krylov)
- POD projection
- Modal truncation

## L6: Canonical Problems (Complete)
- Mass-spring-damper chain (ISO vibration standard)
- Euler-Bernoulli beam (NASA/Boeing structural)
- 3-DOF building seismic model
- RLC circuit network
- LC circuit (PH formulation)
- Mass-spring (PH formulation)
- Two-mass oscillator (PH formulation)
- Gramian computation and HSV analysis
- Passivity margin computation
- KYP feasibility check

## L7: Applications (Complete)
- Boeing 747 wing flutter analysis
- Tesla Model S suspension reduction
- NASA spacecraft flexible structure
- ISO 2631 building seismic response
- GPS satellite attitude control (PH)
- RLC circuit network passive reduction
- MEMS gyroscope vibration testing

## L8: Advanced Topics (Complete)
- Time-varying structure preservation
- Stochastic structure-preserving reduction
- Lyapunov-based error estimation
- Monte Carlo uncertainty quantification
- Adaptive POD with sliding window
- Symplectic integrator concepts

## L9: Research Frontiers (Partial - documented)
- Data-driven structure-preserving MOR (Koopman/DMD)
- Hamiltonian neural networks for MOR
- Quantum algorithms for Lyapunov equation
- Certification of reduced models (DO-178C)
- Physics-informed neural networks for ROM
