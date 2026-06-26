# Course Alignment: POD-Based Model Reduction

## MIT

| Course | Topic | Implementation |
|--------|-------|----------------|
| 6.241J Dynamic Systems & Control | State-space, stability, ROM | pod_linear_rom_create, pod_rom_is_stable |
| 16.323 Principles of Optimal Control | Model reduction for control | LinearROM, NonlinearROM structures |
| 6.832 Underactuated Robotics | Dimensionality reduction | POD basis, energy truncation |
| 2.097J Numerical Methods for PDEs | SVD, model reduction | pod_svd_economy, power iteration |
| 18.085 Computational Science & Eng | SVD, PCA | Method of snapshots, correlation matrix |

## Stanford

| Course | Topic | Implementation |
|--------|-------|----------------|
| AA203 Optimal Control | System reduction | QuadraticROM, Galerkin projection |
| AA214 Numerical Methods | SVD, QR, eigenvalues | pod_svd_method_of_snapshots |
| AA218 Introduction to CFD | POD for fluid dynamics | pod_ns_convective_operator |
| CME 302 Numerical Linear Algebra | Matrix decompositions | LU, QR, eigendecomposition |
| EE263 Introduction to Linear Systems | State-space, ROM | LinearROM simulation |

## Berkeley

| Course | Topic | Implementation |
|--------|-------|----------------|
| EE221A Linear Systems | System theory, realization | LinearROM, stability analysis |
| EE222 Nonlinear Systems | Nonlinear model reduction | DEIM, QuadraticROM |
| ME 280A Introduction to FEM | Reduced basis methods | POD-Galerkin for PDEs |
| Math 228A Numerical PDEs | Spectral methods | Kolmogorov n-width |

## CMU

| Course | Topic | Implementation |
|--------|-------|----------------|
| 18-771 Linear Systems | System structure | rom_h2_error, rom_hinf_error |
| 24-677 Nonlinear Control | Reduced-order nonlinear | pod_nonlinear_rom_create |
| 24-654 Systems Thinking | Model abstraction | POD truncation criteria |

## Princeton

| Course | Topic | Implementation |
|--------|-------|----------------|
| MAE 546 Optimal Control | Reduced-order control | ROM interpolation |
| APC 524 Software Engineering | Scientific computing | Matrix/vector utilities |

## Caltech

| Course | Topic | Implementation |
|--------|-------|----------------|
| CDS110 Intro to Control | System reduction | LinearROM |
| CDS140 Nonlinear Dynamics | POD for NS equations | NavierStokesROM |
| ACM 106 Numerical Methods | SVD | pod_svd_economy |

## Cambridge

| Course | Topic | Implementation |
|--------|-------|----------------|
| 4F3 Nonlinear Control | Model reduction | DEIM ROM |
| 4F2 Robust Control | System approximation | ROM error bounds |
| Part II Numerical Analysis | Matrix computations | QR, eigendecomposition |

## Oxford

| Course | Topic | Implementation |
|--------|-------|----------------|
| C20 Adaptive Control | Data-driven modeling | Incremental POD |
| B4 Predictive Control | Reduced-order MPC | ROM simulation |
| Scientific Computing | SVD, PCA | Method of snapshots |

## ETH

| Course | Topic | Implementation |
|--------|-------|----------------|
| 227-0220 Model Reduction | POD, DEIM, MOR | All POD/DEIM/ROM code |
| 227-0216 System Identification | Data-driven modeling | Snapshot strategies |
| 263-5000 Computational Science | SVD, numerical LA | pod_utility.c |
