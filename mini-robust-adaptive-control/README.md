# Mini Robust Adaptive Control

Robust redesign of model reference adaptive control (MRAC) to guarantee boundedness
of all closed-loop signals in the presence of unmodeled dynamics, bounded disturbances,
and measurement noise.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (3 applications)
- **L8**: Complete (5 advanced topics)
- **L9**: Partial (documented, not implemented)

## Core Definitions (L1)

| Term | Definition |
|------|-----------|
| Robust Adaptive Control | Adaptive control with guaranteed boundedness despite uncertainties |
| Sigma-modification | Damping term -sigma*Gamma*theta in adaptive law |
| E-modification | Error-scaled damping -nu*|e1|*Gamma*theta |
| Switching-sigma | Threshold-based sigma activation |
| Dead-zone | Adaptation stops when |e1| < d0 |
| Parameter Projection | Constraint-enforcing parameter update |
| Normalization | Bounding regressor via phi/m |
| Leakage | Drives parameters toward nominal values |
| Bursting | Intermittent large oscillations in adaptive systems |

## Core Theorems (L4)

### Ioannou-Kokotovic Sigma-Modification Theorem (1983)
With sigma > 0, the adaptive law
```
dθ/dt = -σ·Γ·θ + Γ·φ·e₁
```
guarantees all signals are globally uniformly ultimately bounded.

### Narendra-Annaswamy E-Modification Theorem (1987)
Replacing σ with ν·|e₁| in the damping term:
```
dθ/dt = -ν·|e₁|·Γ·θ + Γ·φ·e₁
```
reduces steady-state error while maintaining boundedness.

### Praly Normalization Theorem (1983)
With normalization signal m² = 1 + n_s², the normalized regressor φ/m
satisfies ‖φ/m‖ ≤ 1, and the normalized adaptive law with dead-zone
guarantees boundedness of all signals.

### Krstic Projection Properties (1995)
The projection operator Proj{τ} satisfies:
1. θ(t) ∈ Θ for all t ≥ 0
2. θ̃ᵀ · (Proj{τ} - τ) ≤ 0  (Lyapunov-compatible)
3. ‖Proj{τ}‖ ≤ ‖τ‖

### Morse Hysteresis Switching Lemma (1996)
With hysteresis constant h > 0, the number of switches is finite.

## Core Algorithms (L5)

| Algorithm | Function | Description |
|-----------|----------|-------------|
| Sigma-mod | rac_sigma_modification() | Fixed damping term |
| E-mod | rac_e_modification() | Error-proportional damping |
| Switching-sigma | rac_switching_sigma_modification() | Threshold-activated damping |
| Dead-zone | rac_deadzone_modification() | Adaptation freeze near equilibrium |
| Normalized gradient | rac_normalized_gradient_update() | Bounded regressor update |
| Leakage | rac_leakage_modification() | Drift toward nominal parameters |
| Bounded-gain forgetting | rac_bounded_gain_forgetting() | Covariance regularization |
| Composite sigma+e | rac_composite_sigma_e_modification() | Combined damping strategies |
| Hypercube projection | rac_projection_hypercube() | Box-constrained parameter update |
| Dynamic normalization | rac_normalizer_update() | Signal bounding with forgetting |
| Hysteresis switching | rac_switched_select() | Chattering-free model selection |
| Bursting detection | rac_bursting_detect() | Anderson (1985) criterion |

## Canonical Problems (L6)

1. **Rohrs Counterexample**: Standard MRAC destabilized by unmodeled high-frequency dynamics
2. **Bursting Phenomenon**: Periodic instability from lack of PE + uncertainties
3. **Parameter Drift**: Random walk of estimates under noise (solved by sigma-mod)
4. **Chattering in Switching**: Fast oscillation between controllers (solved by hysteresis)
5. **Covariance Wind-up**: Unbounded growth or collapse of P(t) (solved by bounded-gain forgetting)
6. **Reference Tracking with Uncertainties**: Demonstrated in example1_sigma_mod.c

## Building and Testing

```bash
make clean && make test     # Build library and run 65 tests
make examples               # Build example programs
make demo                   # Run all examples
```

## File Structure

```
mini-robust-adaptive-control/
├── Makefile
├── README.md
├── include/
│   ├── rac_core.h                    # Core types, controller, vector/matrix API
│   ├── rac_normalization.h           # Dynamic normalizer API
│   ├── rac_projection.h              # Parameter projection API
│   ├── rac_robust_modification.h     # Robust modification algorithms API
│   └── rac_switched.h               # Switched multiple-model control API
├── src/
│   ├── rac_core_part1.c              # Controller lifecycle, simulation, I/O
│   ├── rac_core_part2.c              # Plant/ref model, state-space, signals, PE
│   ├── rac_normalization.c           # Normalizer implementation
│   ├── rac_projection.c              # Projection operator implementation
│   ├── rac_robust_modification.c     # All five robust modifications
│   └── rac_switched.c               # Hysteresis/dwell-time switching
├── tests/
│   └── test_rac.c                    # 65 assert-based tests (L1-L8)
├── examples/
│   ├── example1_sigma_mod.c          # Sigma-mod with unmodeled dynamics
│   ├── example2_comparison.c         # Five-strategy comparison
│   └── example3_switched.c           # Multiple-model switching demo
└── docs/
    ├── knowledge-graph.md            # L1-L9 knowledge coverage table
    ├── coverage-report.md            # Per-level COMPLETE/PARTIAL/MISSING
    ├── gap-report.md                 # Missing items + priority
    ├── course-alignment.md           # Nine-university curriculum mapping
    └── course-tree.md                # Prerequisite dependency tree
```

## Nine-University Curriculum Alignment

| University | Course | Key Topics |
|------------|--------|------------|
| MIT | 6.241/6.832 | Adaptive control, Lyapunov stability, projection |
| Stanford | AA203 | Composite adaptation, optimal learning control |
| Berkeley | ME237 | Robust redesign of MRAC |
| CMU | 24-776 | Nonlinear & adaptive control, backstepping |
| Princeton | MAE546 | Robustness, dead-zone, normalization |
| Caltech | CDS270 | Praly normalization, advanced robustness |
| Cambridge | 4F2 | Ioannou-Kokotovic theorem, sigma-mod |
| Oxford | B16 | Narendra-Annaswamy e-modification |
| ETH | 227-0216 | Multiple models, switched control |

## Key References

1. Ioannou, P. & Sun, J. (1996). *Robust Adaptive Control*. Prentice Hall.
2. Narendra, K.S. & Annaswamy, A.M. (1989). *Stable Adaptive Systems*. Prentice Hall.
3. Tao, G. (2003). *Adaptive Control Design and Analysis*. Wiley.
4. Krstic, M., Kanellakopoulos, I. & Kokotovic, P. (1995). *Nonlinear and Adaptive Control Design*. Wiley.
5. Astrom, K.J. & Wittenmark, B. (2013). *Adaptive Control*, 2nd Ed. Dover.
6. Slotine, J.J.E. & Li, W. (1991). *Applied Nonlinear Control*. Prentice Hall.
7. Hovakimyan, N. & Cao, C. (2010). *L1 Adaptive Control Theory*. SIAM.
8. Morse, A.S. (1996). Supervisory Control of Families of Linear Set-Point Controllers. *IEEE TAC*, 41(9), 1413-1431.
9. Anderson, B.D.O. (1985). Adaptive Systems, Lack of Persistency of Excitation and Bursting Phenomena. *Automatica*, 21(3), 247-258.
10. Ioannou, P. & Kokotovic, P. (1983). *Adaptive Systems with Reduced Models*. Springer.
