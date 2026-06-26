# Gap Report - Structure-Preserving Model Reduction

## Implementation Gaps
1. L9 Research Frontiers: Data-driven and ML-based MOR documented but
   not implemented (requires external ML libraries)
2. Large-scale systems: Current implementation targets small-to-medium
   systems (n <= 10 for direct solvers); iterative methods needed for
   large-scale

## Documentation Gaps
- All 5 required docs present
- Knowledge graph covers all nine layers

## Known Limitations
1. strdup() used for name allocation (heap issue on some platforms)
2. Sylvester solver limited to n <= 10 (Kronecker method)
3. Gramian computation approximates HSVs for n > 5
4. PH balanced truncation uses standard Gramians (not PH-specific)
