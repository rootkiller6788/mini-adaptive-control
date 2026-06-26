# mini-self-tuning-regulator

**Self-Tuning Regulator (STR)** — Complete implementation of Astrom & Wittenmark adaptive control theory.

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Complete (5 applications)
- **L8**: Complete (8 advanced topics)
- **L9**: Partial (documented, 2/5 topics with implementation)

## Overview

A Self-Tuning Regulator automatically adjusts controller parameters online using Recursive Least Squares (RLS) estimation. Two paradigms are implemented:

1. **Indirect STR**: Estimate plant parameters → Design controller (certainty equivalence)
2. **Direct STR**: Estimate controller parameters directly (bypassing plant model)

## Core Definitions (L1)

| Type | Description |
|------|-------------|
| `STRPolynomial` | Discrete-time polynomial with Horner evaluation |
| `STRARMAXModel` | ARMAX plant model (A, B, C, delay) |
| `STRParameterEstimator` | RLS estimator with covariance matrix P |
| `STRController` | R-S-T controller structure |
| `STRSelfTuningRegulator` | Complete STR system |
| `STRPerformance` | ISE/IAE/ITAE/ISU metrics |
| `STRDiophantine` | Diophantine equation solution |
| `STRGMVController` | GMV controller data |

## Core Theorems (L4)

1. **Astrom-Wittenmark (1973)** — Minimum Variance STR: min E{y²(t+d)}
2. **Clarke-Gawthrop (1975, 1979)** — Generalized MV: min E{[Py-R·yr]² + [Q'u]²}
3. **Elliott (1982)** — Direct pole-placement STR
4. **Bierman (1977)** — UD-factorized RLS for numerical stability
5. **Fortescue et al. (1981)** — Variable forgetting factor
6. **Peterson-Narendra (1982)** — Dead zone for robust estimation
7. **Certainty Equivalence** — Separation of estimation and control

## Core Algorithms (L5)

| Algorithm | File | Description |
|-----------|------|-------------|
| RLS Update | str_rls.c | K = P·φ/(λ+φ'Pφ), θ += K·e, P ← (I-Kφ')P/λ |
| UD-RLS | str_rls.c | Bierman's UD factorization for covariance |
| Information RLS | str_rls.c | R(t) = λR(t-1) + φφ^T |
| Multiple Model RLS | str_rls.c | Bayesian combination of estimators |
| Extended LS | str_rls.c | For colored noise (ARMAX C polynomial) |
| MV Control | str_minvar.c | u = -G/(BF)·y via C=AF+z⁻ᵈG |
| GMV Control | str_gmv.c | u = (R·yr - G·y)/H via P·C=AF+z⁻ᵈG |
| Pole-Placement | str_pole_place.c | A·R+B·S=Am·Ao via Sylvester matrix |
| Direct MV | str_direct.c | Implicit MV without plant model |
| MUSMAR | str_direct.c | Multi-step predictive regulator |

## Canonical Problems (L6)

1. Output variance minimization (MV)
2. Reference tracking (GMV, pole-placement)
3. Disturbance rejection (load disturbance)
4. Non-minimum phase control
5. Stochastic regulation (colored noise)

## File Structure

```
mini-self-tuning-regulator/
├── Makefile                 # make test runs all tests
├── README.md                # This file
├── include/                 # 8 header files
│   ├── str_core.h           # Core data structures and API
│   ├── str_rls.h            # RLS algorithm variants
│   ├── str_minvar.h         # Minimum variance controller
│   ├── str_gmv.h            # Generalized minimum variance
│   ├── str_pole_place.h     # Pole-placement design
│   ├── str_direct.h         # Direct STR
│   ├── str_indirect.h       # Indirect STR
│   └── str_analysis.h       # Stability/robustness analysis
├── src/                     # 8 implementation files
│   ├── str_core.c           # Polynomials, ARMAX, estimator, STR system
│   ├── str_rls.c            # RLS variants, UD, ELS, multiple models
│   ├── str_minvar.c         # MV design, simulation, diophantine
│   ├── str_gmv.c            # GMV design, weights, closed-loop analysis
│   ├── str_pole_place.c     # Pole-placement, anti-windup, sensitivity
│   ├── str_direct.c         # Direct STR, MUSMAR, comparison
│   ├── str_indirect.c       # Indirect STR, supervision, model validation
│   └── str_analysis.c       # Lyapunov, frequency, passivity, Kalman
├── tests/
│   └── test_str.c           # Comprehensive test suite (30+ tests)
├── examples/
│   ├── example1_minvar.c    # Minimum variance STR
│   ├── example2_gmv.c       # Generalized MV STR
│   ├── example3_poleplace.c # Pole-placement STR
│   └── example4_compare.c   # Direct vs Indirect comparison
├── demos/
│   └── demo_adaptive.c      # Adaptive vs fixed-gain demo
├── benches/
│   └── bench_str.c          # Performance benchmarks
└── docs/
    ├── knowledge-graph.md   # L1-L9 knowledge map
    ├── coverage-report.md   # Coverage assessment
    ├── gap-report.md        # Remaining gaps
    ├── course-alignment.md  # Nine-school course mapping
    └── course-tree.md       # Prerequisite dependency tree
```

## Building and Testing

```bash
make all          # Compile all object files
make test         # Run all tests
make examples     # Run all examples
make bench        # Run benchmarks
make check        # Build and run all
```

## Performance Metrics

- **ISE**: Integral of Squared Error — penalizes large errors
- **IAE**: Integral of Absolute Error — robust metric
- **ITAE**: Integral of Time-weighted Absolute Error — penalizes late errors
- **ISU**: Integral of Squared Control — penalizes control effort

## Design Methods

| Method | Cost Function | Use Case |
|--------|---------------|----------|
| 0 — MV | E{y²(t+d)} | Minimum phase, regulation |
| 1 — Pole-Place | A·R+B·S=Am·Ao | General, tracking |
| 2 — GMV | E{[Py-R·yr]²+[Q'u]²} | Flexible weighting |
| 3 — Deadbeat | All poles at origin | Fastest response |

## References

- Astrom, K.J. & Wittenmark, B. (1973). *On self-tuning regulators*. Automatica, 9(2), 185-199.
- Astrom, K.J. & Wittenmark, B. (2013). *Adaptive Control* (2nd ed.). Dover.
- Clarke, D.W. & Gawthrop, P.J. (1975). Self-tuning controller. *Proc. IEE*, 122(9), 929-934.
- Clarke, D.W. & Gawthrop, P.J. (1979). Self-tuning control. *Proc. IEE*, 126(6), 633-640.
- Ljung, L. (1999). *System Identification: Theory for the User* (2nd ed.). Prentice Hall.
- Elliott, H. (1982). Direct adaptive pole placement. *IEEE TAC*, 27(3), 720-722.
- Bierman, G.J. (1977). *Factorization Methods for Discrete Sequential Estimation*. Academic Press.
- Wellstead, P.E. et al. (1979). Pole assignment self-tuning regulator. *Proc. IEE*, 126(8), 781-787.
