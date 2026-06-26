# Mini Adaptive Control

A collection of **from-scratch, zero-dependency C implementations** of adaptive control theory, spanning from classical self-tuning regulators to modern robust and extremum-seeking methods. Each module maps to MIT, Stanford, UCSB, and other top-tier university courses on adaptive control, bridging theory and practice by translating textbook equations and stability proofs into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-discrete-adaptive](mini-discrete-adaptive/) | ARMAX models, RLS estimation, certainty equivalence, direct/indirect discrete-time adaptive control, pole placement | MIT 6.231, Stanford AA 203 |
| [mini-extremum-seeking](mini-extremum-seeking/) | Model-free real-time optimization, perturbation-based ES, Newton-based ES, discrete-time ES, multivariable ES | UCSB ME 269, MIT 6.832 |
| [mini-gain-scheduling](mini-gain-scheduling/) | LPV systems, operating-point linearization, local controller design, scheduling variable interpolation | MIT 6.241J, Stanford AA 203 |
| [mini-mrac-design](mini-mrac-design/) | MIT rule, Lyapunov-based adaptation, error models, reference model design, SPR/KYP lemma, Barbalat's lemma | MIT 6.231, UCSB ECE 271A |
| [mini-multivariable-adaptive](mini-multivariable-adaptive/) | MIMO MRAC, MIMO STR, input-output decoupling, MIMO parameter estimation, decentralized adaptive control | ETH 227-0216, Stanford AA 203 |
| [mini-persistent-excitation](mini-persistent-excitation/) | PE condition analysis, convergence guarantees, PE detection and monitoring, nonlinear/time-varying/stochastic PE | MIT 6.231, Stanford AA 203 |
| [mini-robust-adaptive-control](mini-robust-adaptive-control/) | σ-modification, e-modification, parameter projection, dead-zone, normalization, switched multi-model adaptation | UCSB ECE 271A, MIT 6.231 |
| [mini-self-tuning-regulator](mini-self-tuning-regulator/) | Indirect/direct STR, Diophantine equation solver, pole placement design, GMV control, recursive least squares | MIT 6.231, Stanford AA 203 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`, `docs/`
- **Theory-to-code mapping** — every module includes `docs/` with textbook references, theorem alignment, and knowledge hierarchy (L1–L9)
- **Practical demos** — solar MPPT, bioreactor optimization, unmanned vehicle flight envelope protection, robotics adaptive motion control, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-discrete-adaptive
make all    # build everything
make test   # run tests
```

To build and test all sub-modules from the top-level directory:

```bash
make test           # run all sub-module tests
make integration    # build cross-module integration demos
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-adaptive-control/
├── .gitignore                          # Build artifacts, IDE files, OS files
├── Makefile                            # Top-level build orchestration
├── integration/                        # Cross-module integration demos
├── mini-discrete-adaptive/             # Discrete-time adaptive control (ARMAX, RLS, STR)
├── mini-extremum-seeking/              # Model-free extremum seeking control (perturbation, Newton, multivariable)
├── mini-gain-scheduling/               # Gain scheduling via LPV and operating-point interpolation
├── mini-mrac-design/                   # Model reference adaptive control (MIT rule, Lyapunov, SPR)
├── mini-multivariable-adaptive/        # Multivariable/MIMO adaptive control (MRAC, STR, decoupling)
├── mini-persistent-excitation/         # Persistent excitation condition analysis and detection
├── mini-robust-adaptive-control/       # Robust modifications (σ, e, projection, dead-zone, switching)
└── mini-self-tuning-regulator/         # Self-tuning regulator (indirect, direct, Diophantine, GMV)
```

## License

MIT
