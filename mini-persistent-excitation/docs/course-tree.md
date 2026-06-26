# Course Tree — Persistent Excitation

## Prerequisites
```
Linear Algebra (eigenvalues, matrix decompositions)
    └── Dynamical Systems (stability, Lyapunov theory)
        └── System Identification (least squares, RLS)
            └── Adaptive Control (MRAC, STR)
                └── PERSISTENT EXCITATION ← this module
```

## What Depends on This Module
```
Persistent Excitation
    ├── Robust Adaptive Control (σ-modification, e-modification)
    ├── Concurrent Learning (data-driven adaptive control)
    ├── Iterative Learning Control (ILC convergence)
    ├── Adaptive MPC (PE for recursive feasibility)
    └── Reinforcement Learning (exploration ≈ PE)
```

## Internal Dependency Graph
```
pe_core.h (L1-L3: types, structs, matrix ops)
    ├── pe_signal.h (L5: signal generation)
    │   └── pe_signal.c
    ├── pe_detection.h (L5: PE verification)
    │   └── pe_detection.c
    ├── pe_convergence.h (L4: theorems)
    │   └── pe_convergence.c
    ├── pe_estimation.h (L5-L6: RLS, LMS, ARX, FIR)
    │   └── pe_estimation.c
    └── pe_advanced.h (L8: nonlinear, stochastic, distributed)
        └── pe_advanced.c
```
