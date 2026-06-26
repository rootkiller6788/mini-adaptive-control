# Course Tree -- mini-discrete-adaptive

## Prerequisites
- Linear Algebra (matrices, eigenvalues)
- Discrete-Time Signals & Systems (z-transform, q^(-1) algebra)
- State-Space Theory (controllability, observability)
- Polynomial Methods (Diophantine equation)
- Estimation Theory (RLS, Kalman filter)
- Stability Theory (Lyapunov, Jury test)

## Internal Dependency Graph
```
dac_core (types, state-space, polynomials, buffers)
  |
  +-- dac_rls (RLS, ELS, RIV, gradient, Kalman, PE analysis)
  |     |
  |     +-- dac_str (Diophantine, pole placement, MVC, GMV, GPC)
  |
  +-- dac_mrac (reference model, MIT rule, SPR-Lyapunov, indirect MRAC)
```

## Learning Path
1. dac_core: Types, state-space, polynomial operations
2. dac_rls: Parameter estimation fundamentals
3. dac_mrac: Model reference adaptive control
4. dac_str: Self-tuning regulators and predictive control