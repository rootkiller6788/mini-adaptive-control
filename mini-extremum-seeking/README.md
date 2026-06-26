# mini-extremum-seeking

**Extremum Seeking Control — Model-free Real-time Optimization**

Implements the full spectrum of extremum seeking (ES) algorithms: classical perturbation-based ES (Krstic & Wang, 2000), Newton ES with Hessian estimation (Moase, Manzie, Nesic, 2007), sliding mode ES with finite-time convergence (Yu & Ozguner, 2002), multi-variable ES via frequency-division multiplexing (Ariyur & Krstic, 2002), and discrete-time ES for digital implementation.

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (5 applications: solar MPPT, bioreactor, combustion, formation flight, ABS)
- L8: Partial (3/5 advanced topics: chattering reduction, stochastic ES, time-varying tracking)
- L9: Partial (documented, not implemented)

**Total Score: 15/18**

## Nine-Layer Knowledge Coverage

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | Complete | 10 core definitions: ES modes, perturbation types, demodulation, convergence states, algorithm variants, cost functions |
| **L2** | Core Concepts | Complete | 10 concepts: time-scale separation, averaging theory, gradient descent, frequency multiplexing, Nyquist condition, finite-time convergence, chattering reduction |
| **L3** | Math Structures | Complete | 9 structures: LP/HP filters, perturbation generators, Hessian estimator, sliding surface, Monod kinetics, Pacejka friction, PV characteristic |
| **L4** | Fundamental Laws | Complete | 6 theorems: Krstic-Wang stability, averaging theorem, Newton ES semi-global stability, multi-variable convergence, finite-time convergence, time-scale separation |
| **L5** | Algorithms/Methods | Complete | 7 algorithms: classical ES, Newton ES, sliding mode ES, multi-variable ES, discrete ES, gradient estimation (3 methods), Hessian regularization |
| **L6** | Canonical Problems | Complete | 6 problems: quadratic, quartic, bimodal, Rosenbrock, combustion, ABS slip |
| **L7** | Applications | Complete | 5 applications: solar MPPT, bioreactor, combustion instability, formation flight, ABS |
| **L8** | Advanced Topics | Partial | 3/5: chattering reduction, stochastic perturbation, time-varying tracking |
| **L9** | Research Frontiers | Partial | 4 topics documented: distributed ES, safe ES, quantum ES, learning-based ES |

## Core Definitions

- **Extremum Seeking**: Model-free real-time optimization via sinusoidal perturbation and demodulation-based gradient estimation
- **Perturbation Signal** (Dither): Sinusoidal excitation a*sin(omega*t) injected into the parameter estimate
- **Demodulation**: Multiplication of high-pass filtered cost with dither sinusoid to extract gradient information
- **Time-Scale Separation**: omega_h < omega < omega_l, k << omega ensures stable convergence
- **Averaging Theory**: For sufficiently fast dither, the average dynamics approximate gradient descent with rate k*a^2*J''/2

## Core Theorems

| Theorem | Formula | Reference |
|---------|---------|-----------|
| Krstic-Wang Stability | d/dt theta_hat_avg = -k*a^2/2 * J'(theta_hat_avg) | Krstic & Wang (2000) |
| Averaging Drift Rate | drift = -k * a^2/2 * grad | Averaging Theorem |
| Newton ES Convergence | theta_hat_dot = -k * H^{-1} * grad_est | Moase et al. (2007) |
| Sliding Mode Reaching | t_reach <= |s(0)|/K | Filippov Solutions |
| Multi-variable Convergence | Independent frequencies ensure independent gradient estimates | Ariyur & Krstic (2002) |
| Time-Scale Separation | omega_h < omega < omega_l, k << omega | Krstic (2000) |

## Core Algorithms

1. **Classical ES** — Perturbation + HP filter + demodulation + integration
2. **Newton ES** — Gradient + Hessian estimation for curvature-independent convergence
3. **Sliding Mode ES** — Switching control drives to sliding surface s = dJ/dtheta = 0
4. **Multi-variable ES** — Frequency-division multiplexing for multi-parameter optimization
5. **Discrete-time ES** — Forward Euler/Tustin discretized ES for digital control
6. **Gradient Estimation** — Central finite difference via perturbation signal
7. **Hessian Regularization** — H_reg = H + lambda*I for positive definiteness

## Canonical Problems

- Quadratic minimum: J = (theta - theta*)^2
- Quartic (flat-bottomed): J = (theta - theta*)^4
- Bi-modal Gaussian: J = 1 - sum(exp(-(theta-mu_i)^2/sigma))
- Rosenbrock (2D): J = (1-x)^2 + 100*(y-x^2)^2
- Combustion instability: J = A*|phi - phi_crit| + base
- ABS slip optimization: J = -mu(lambda) with Pacejka model

## Nine-School Course Mapping

| School | Related Course | ES Topics |
|--------|---------------|-----------|
| **MIT** | 2.151/6.241 Nonlinear Control | Averaging, sliding mode |
| **Stanford** | ENGR 209A Nonlinear Systems | ES as adaptive control |
| **Berkeley** | ME 237 Nonlinear Systems | Krstic-Wang ES, time-scale separation |
| **UCSB** | Krstic Research Group | Newton ES, multi-variable ES, stochastic ES |
| **ETH Zurich** | 227-0528 Power System Dynamics | MPPT for PV systems |
| **TU Delft** | SC42095 Nonlinear Control | Model-free optimization |
| **Melbourne** | Nesic Research Group | Discrete-time ES, unifying framework |

## Quick Start

```bash
make          # Build all object files
make test     # Run all tests
make examples # Run all examples
make check    # Line count + filler/stub scan
make clean    # Remove build artifacts
```

## File Structure

```
mini-extremum-seeking/
├── Makefile
├── README.md                       # This file
├── include/
│   ├── extremum_seeking.h          # Core types, structs, filter/perturb APIs
│   ├── classical_es.h              # Classical ES configuration & analysis
│   ├── newton_es.h                 # Newton ES with Hessian estimation
│   ├── sliding_mode_es.h           # Sliding mode ES with chattering reduction
│   ├── multivariable_es.h          # Multi-variable ES via frequency multiplexing
│   └── discrete_es.h               # Discrete-time ES and application cost functions
├── src/
│   ├── extremum_seeking.c          # Filters, perturbation, controller lifecycle
│   ├── classical_es.c              # Classical ES: gradient/curvature/residual estimation
│   ├── newton_es.c                 # Newton ES: Hessian estimation, Newton step
│   ├── sliding_mode_es.c           # Sliding mode ES: saturation, reaching time
│   ├── multivariable_es.c          # Multi-variable ES: frequency validation
│   ├── discrete_es.c               # Discrete-time ES algorithm
│   ├── es_application.c            # Benchmark + application cost functions
│   └── es_theorems.lean            # Lean 4 formalization of core theorems
├── tests/
│   ├── test_core.c                 # Filter, perturbation, controller tests
│   ├── test_classical.c            # Averaging, gradient, convergence tests
│   ├── test_newton.c               # Hessian estimation, Newton direction tests
│   ├── test_sliding_mode.c         # Saturation, reaching time, SM-ES tests
│   ├── test_multivariable.c        # Frequency check, gradient norm tests
│   └── test_discrete.c             # Discrete ES + application cost tests
├── examples/
│   ├── example_classical_quadratic.c   # Classical ES finding quadratic minimum
│   ├── example_newton_vs_classical.c   # Newton vs Classical on quartic cost
│   ├── example_sliding_mode_abs.c      # SM-ES for ABS slip optimization
│   ├── example_multivariable_rosenbrock.c # MV-ES on Rosenbrock function
│   └── example_solar_mppt.c            # Solar MPPT across irradiance profile
├── docs/
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
├── demos/
└── benches/
```

## References

- Krstic, M., & Wang, H. H. (2000). Stability of extremum seeking feedback. *Automatica*, 36(4).
- Ariyur, K. B., & Krstic, M. (2003). *Real-time Optimization by Extremum-seeking Control*. Wiley.
- Moase, W. H., Manzie, C., & Nesic, D. (2007). Newton extremum seeking. *Automatica*.
- Yu, H., & Ozguner, U. (2002). Extremum-seeking control via sliding mode. *CDC*.
- Ghaffari, A., Krstic, M., & Nesic, D. (2012). Multivariable Newton-based extremum seeking. *Automatica*, 48(8).
- Tan, Y., et al. (2010). Extremum seeking from 1922 to 2010. *CCDC*.
