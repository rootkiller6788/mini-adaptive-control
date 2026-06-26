# Course Tree — mini-mrac-design

## Prerequisites (What You Need Before This Module)

```
Linear Algebra (matrices, eigenvalues, Cholesky)
    └── State-space models, Lyapunov equations

Differential Equations (ODEs, stability)
    └── Forward Euler integration, system dynamics

Control Theory Fundamentals (PID, LQR, pole placement)
    └── Feedback structure, tracking problem

Optimization Theory (gradient descent, least squares)
    └── MIT rule, RLS, composite adaptation

Real Analysis (uniform continuity, convergence)
    └── Barbalat's lemma, asymptotic analysis
```

## Dependency Tree (Within This Module)

```
L1: Definitions (structs, enums, API)
├── L2: Core Concepts (model following, certainty equivalence)
│   ├── L3: Math Structures (state-space, error models, filters)
│   │   ├── L4: Fundamental Laws (Lyapunov, Barbalat, KYP, PE)
│   │   │   ├── L5: Algorithms (MIT, Lyapunov MRAC, Gradient, RLS, Composite)
│   │   │   │   ├── L6: Canonical Problems (1st/2nd order tracking, robust comparison)
│   │   │   │   │   ├── L7: Applications (aerospace, robotics, process control)
│   │   │   │   │   └── L8: Advanced Topics (sigma, e-mod, deadzone, projection, normalization)
│   │   │   │   │       └── L9: Research Frontiers (L1 adaptive, data-driven, multi-agent)
```

## File Dependency Graph

```
include/mrac_core.h              (base types, used by all)
  ├── include/mrac_adaptation_laws.h  (L5 algorithm declarations)
  │   └── src/mrac_adaptation_laws.c
  ├── include/mrac_reference_model.h  (L1/L3 reference model)
  │   └── src/mrac_reference_model.c  (needs mrac_error_model.h)
  ├── include/mrac_lyapunov.h         (L4 stability theory)
  │   └── src/mrac_lyapunov.c
  ├── include/mrac_error_model.h      (L3 error models)
  │   └── src/mrac_error_model.c
  └── include/mrac_robust.h           (L8 robust modifications)
      └── src/mrac_robust.c

src/mrac_core.c                  (core implementation, used by all tests/examples)
  └── includes: core.h, adaptation_laws.h, robust.h
```

## Recommended Learning Path

1. **Start**: `include/mrac_core.h` — understand the type system
2. **Core**: `src/mrac_core.c` — system lifecycle, Hurwitz check, matching conditions
3. **Theory**: `src/mrac_lyapunov.c` — stability proofs, Barbalat, KYP, PE
4. **Algorithms**: `src/mrac_adaptation_laws.c` — MIT through composite adaptation
5. **Models**: `src/mrac_reference_model.c` — reference model construction and analysis
6. **Errors**: `src/mrac_error_model.c` — error models and state filters
7. **Robustness**: `src/mrac_robust.c` — robust modification strategies
8. **Examples**: `examples/example_first_order.c` → `example_second_order.c` → `example_robust_mrac.c`

## Cross-References to Other mini-modules

| This Module Depends On | Nature of Dependency |
|------------------------|---------------------|
| Linear algebra (BLAS operations) | Matrix-vector multiply, Cholesky, Gaussian elimination |
| ODE solvers (Forward Euler) | State-space integration |
| Optimization (gradient descent) | MIT rule, normalized gradient |
| Statistics (least squares) | RLS, covariance updates |

| Modules That Depend On This | Nature of Dependency |
|-----------------------------|---------------------|
| mini-l1-adaptive-control | Extension to L1 architecture |
| mini-nonlinear-adaptive | Extension to nonlinear plants |
| mini-multi-agent-adaptive | Distributed MRAC coordination |
