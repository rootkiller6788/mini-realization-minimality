# Course Dependency Tree: POD-Based Model Reduction

## Prerequisites

```
Linear Algebra (SVD, eigen, QR)
    └── Numerical Linear Algebra (Householder, Jacobi, power iteration)
            └── POD Core (method of snapshots, basis extraction)
                    ├── Snapshot Collection (uniform, impulse, LHS, adaptive)
                    │       └── Parametric ROM (LPV, interpolation)
                    ├── Linear ROM (Galerkin projection, simulation, error)
                    │       └── Balanced POD (future)
                    ├── Galerkin ROM (quadratic tensors, NS operators)
                    │       ├── LSPG (Petrov-Galerkin stabilization)
                    │       └── DEIM (nonlinear term approximation)
                    │               └── Q-DEIM (QR-pivoted alternative)
                    └── Advanced Topics
                            ├── Incremental POD (basis update)
                            ├── Gappy POD (data assimilation)
                            └── Parametric Interpolation (barycentric)
```

## Dependency Graph

### Tier 0: Mathematical Foundations
- Linear algebra: matrix multiply, vector operations
- Random number generation
- Memory management

### Tier 1: Matrix Decompositions
- SVD (method of snapshots, economy, truncated)
- Eigendecomposition (power iteration + deflation)
- QR decomposition (Householder, with pivoting)
- LU decomposition (with partial pivoting)
- Gram-Schmidt (CGS, MGS, MGS2)

### Tier 2: POD Core
- Snapshot matrix management
- Correlation/Gram matrix
- POD basis extraction
- Energy truncation criteria
- Orthonormality verification

### Tier 3: Snapshot Collection
- Uniform time sampling
- Impulse response
- Step response
- Random parameter sampling
- Latin Hypercube Sampling
- White noise excitation
- Adaptive sampling
- Preprocessing (mean-center, normalize)

### Tier 4: ROM Construction
- Linear Galerkin ROM (continuous/discrete)
- Bilinear ROM
- LPV ROM
- Quadratic Galerkin ROM
- Navier-Stokes ROM
- Petrov-Galerkin ROM
- DEIM-accelerated ROM

### Tier 5: ROM Analysis
- Time simulation (Euler, RK4)
- Frequency response (Bode)
- Error analysis (H∞, time-domain)
- Stability analysis
- Residual computation

### Tier 6: Advanced Methods
- Incremental POD
- Gappy POD reconstruction
- Parametric ROM interpolation
- Q-DEIM point selection
- LSPG step
- ROM export/import

## Course Mappings

### MIT Path
6.241J (state-space) → 18.085 (SVD) → 2.097J (POD for PDEs) → 16.323 (ROM for control)

### Stanford Path
AA214 (numerical methods) → AA218 (CFD/POD) → AA203 (optimal control) → ROM

### ETH Path
227-0216 (system ID) → 227-0220 (model reduction) → DEIM → parametric ROM

## L9 Research Frontiers (Pre-dependencies)

```
Current Module (POD-ROM)
    └── ML-POD hybrid ROM
            ├── Autoencoder-based nonlinear manifold ROM
            ├── Neural ODE + POD ROM
            └── Gaussian Process ROM for uncertainty quantification
    └── Control-Oriented ROM
            ├── Balanced POD
            ├── LQG-balanced ROM
            └── H∞-optimal ROM
    └── Multi-Query ROM
            ├── Digital twin POD
            ├── Parametric MOR with POD
            └── Real-time POD update
```
