# Course Tree: Minimal Realization

## Prerequisites
```
Linear Algebra (matrix ops, rank, eigenvalues)
  └─> Differential Equations (state-space, IVP)
      └─> Signals & Systems (transfer functions, Laplace)
          └─> Control Theory I (basic feedback)
              └─> Minimal Realization Theory
                  ├─> Kalman Decomposition
                  ├─> Ho-Kalman Algorithm
                  ├─> Balanced Truncation
                  ├─> Optimal Control Theory
                  ├─> Robust Control (H∞)
                  └─> System Identification
```

## Downstream Dependencies
```
Minimal Realization
  ├─> Model Order Reduction (MOR)
  │   ├─> Balanced POD
  │   ├─> Moment Matching (Krylov)
  │   └─> IRKA (H2-optimal MOR)
  ├─> System Identification
  │   ├─> Subspace Methods (N4SID, MOESP)
  │   └─> Prediction Error Methods
  ├─> Robust Control
  │   ├─> H∞ controller synthesis
  │   └─> μ-synthesis
  ├─> Model Predictive Control
  │   └─> Reduced-order MPC
  └─> Fault Detection & Isolation
      └─> Residual generation
```

## L9 Research Frontiers Dependent on This Module
- Data-driven model reduction (DMD, DMDc)
- Koopman operator theory for nonlinear systems
- Deep learning for system identification (neural state-space models)
- Quantum control system realization
- Large-scale power grid model reduction
