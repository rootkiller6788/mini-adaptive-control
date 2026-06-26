# mini-discrete-adaptive -- Discrete-Time Adaptive Control

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (3 applications: MRAC simulation, STR pole placement, GPC)
- L8: Partial (2/5 advanced topics: Lyapunov stability, bursting detection)
- L9: Partial (documented, not implemented)

---

## Nine-Level Knowledge Coverage

### L1 -- Definitions (Complete)
- Adaptive control strategy types (STR direct/indirect, MRAC gradient/SPR-Lyapunov, GPC, LQG, Dual)
- Parameter estimation algorithms (RLS, ELS, RIV, Gradient, Kalman, Projection)
- Robustness modifications (sigma, epsilon, dead zone, projection, leakage, switching-sigma)
- Persistence of excitation levels
- Discrete-time stability classification
- Adaptive controller state machine

### L2 -- Core Concepts (Complete)
- Certainty Equivalence Principle
- Self-Tuning Regulator cycle (Estimate -> Design -> Apply)
- Model Reference Adaptive Control (MIT rule, SPR-Lyapunov)
- Persistence of Excitation (PE)
- Minimum phase requirement for MVC/MRAC
- Recursive identification (RLS with forgetting)
- Diophantine equation for pole placement

### L3 -- Mathematical Structures (Complete)
- DACStateSpace: discrete-time state-space (A, B, C matrices)
- DACPolynomial / DACTransferFunction: q^{-1} polynomial algebra
- DACParameterEstimate: RLS covariance matrix + parameter vector
- DACReferenceModel: 2nd-order reference model via Tustin discretization
- DACDiophantineResult: R, S, T, A_o polynomials from Diophantine solution
- DACGPConfig: GPC horizon parameters + dynamic matrix G
- DACRingBuffer: circular buffer for I/O history
- DACRegressionVector: ARX/ARMAX regressor construction

### L4 -- Fundamental Theorems (Complete)
- **Narendra-Annaswamy Stability Theorem**: For MRAC with gradient adaptation, if plant is minimum phase, order bound known, sign of HF gain known, and reference is PE, then all signals bounded and e(k) -> 0.
- **Goodwin-Ramadge-Caines Convergence Theorem**: Under PE + minimum phase + bounded disturbances + sigma-mod, STR achieves BIBO stability.
- **Anderson-Johnson PE Theorem**: Exponential convergence of adaptive algorithms under PE.
- **Jury Stability Test**: Discrete-time polynomial root location.
- **Lyapunov Stability for MRAC**: V(k) = e^T P e + (theta_hat - theta*)^T Gamma^{-1} (theta_hat - theta*) with SPR condition ensures Delta V <= 0.

### L5 -- Algorithms/Methods (Complete)
1. RLS with exponential forgetting
2. U-D factorized RLS (Bierman, 1977)
3. Extended Least Squares (ELS) for ARMAX
4. Recursive Instrumental Variables (RIV)
5. Stochastic gradient (LMS-type) update
6. Projection algorithm (Goodwin et al., 1980)
7. Kalman filter parameter estimation
8. MIT rule (gradient MRAC)
9. SPR-Lyapunov MRAC update
10. Diophantine equation solver (Sylvester matrix)
11. Pole placement STR design
12. Minimum variance control (Astrom, 1970)
13. Generalized Minimum Variance (Clarke & Gawthrop, 1975)
14. Generalized Predictive Control (Clarke, Mohtadi & Tuffs, 1987)
15. One-step-ahead controller
16. Variable forgetting factor (Fortescue et al., 1981)
17. Directional forgetting (Kulhavy, 1987)
18. PE condition number analysis
19. GPC Cholesky-based optimal control

### L6 -- Canonical Problems (Complete)
- Pole placement for 2nd-order plant (examples/example_str.c)
- MRAC tracking of unknown plant (examples/example_mrac.c)
- GPC multi-step predictive control (examples/example_gpc.c)

### L7 -- Applications (Complete)
- **MRAC Simulation**: Closed-loop adaptive tracking (example_mrac.c)
- **Self-Tuning Regulator**: Indirect adaptive control cycle (example_str.c)
- **Generalized Predictive Control**: Multi-step receding horizon (example_gpc.c)

### L8 -- Advanced Topics (Partial, 2/5)
- [x] Lyapunov stability analysis for MRAC (dac_lyapunov_discrete)
- [x] Bursting detection (dac_str_detect_bursting)
- [ ] Stochastic adaptive control
- [ ] Dual control
- [ ] Multi-model adaptive control

### L9 -- Research Frontiers (Partial, documented)
- Meta-adaptation (supervisor for performance monitoring)
- Time-varying parameter tracking (variable forgetting)
- Robust adaptive control (sigma/epsilon/deadzone modifications)

---

## Core Theorems

1. **Narendra-Lin (1980)**: Discrete MRAC with SPR-Lyapunov ensures global stability.
2. **Astrom-Wittenmark (1973)**: Self-tuning regulator with minimum variance achieves optimal output regulation.
3. **Clarke et al. (1987)**: GPC with CARIMA model provides stable predictive control.
4. **Goodwin-Ramadge-Caines (1980)**: Projection algorithm ensures bounded signals.
5. **Ioannou-Kokotovic (1983)**: Sigma-modification ensures robust stability.

---

## Core Algorithms

1. **RLS Update**: K = P phi / (lambda + phi^T P phi), theta += K (y - phi^T theta)
2. **MIT Rule**: theta(k+1) = theta(k) - gamma e(k) d_e/d_theta
3. **Diophantine Solver**: Sylvester matrix + Gaussian elimination
4. **GPC Optimal Control**: Delta u = (G^T G + lambda I)^{-1} G^T (w - f) via Cholesky
5. **Jury Stability Test**: Iterative polynomial reduction for discrete-time stability

---

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 6.241 Dynamic Systems & Control | MRAC, Lyapunov stability |
| Stanford | EE363 Linear Dynamical Systems | State-space, Kalman filtering |
| Berkeley | ME237 Advanced Control | Adaptive control, STR |
| CMU | 24-771 Linear Control Systems | Pole placement, Diophantine |
| Princeton | MAE546 Adaptive Control | MRAC, robustness modifications |
| Caltech | CDS110b Adaptive Control | RLS, PE analysis |
| Cambridge | 4F2 Adaptive Control | MVC, GMV, GPC |
| Oxford | B16 Adaptive Control | STR design cycle |
| ETH | 227-0216 Adaptive Control | Discrete-time stability theory |

---

## Compilation

```bash
make          # Build library + test + examples
make test     # Run 17 tests
make examples # Build all 3 examples
./build/example_mrac  # Run MRAC example
./build/example_str   # Run STR example
./build/example_gpc   # Run GPC example
```

---

## References

1. Astrom, K.J. & Wittenmark, B. (1995). Adaptive Control (2nd ed.). Addison-Wesley.
2. Goodwin, G.C. & Sin, K.S. (1984). Adaptive Filtering, Prediction and Control. Prentice-Hall.
3. Narendra, K.S. & Annaswamy, A.M. (1989). Stable Adaptive Systems. Prentice-Hall.
4. Ioannou, P.A. & Sun, J. (1996). Robust Adaptive Control. Prentice-Hall.
5. Landau, I.D., Lozano, R. & M'Saad, M. (1998). Adaptive Control. Springer.
6. Ljung, L. (1999). System Identification: Theory for the User (2nd ed.). Prentice-Hall.
7. Clarke, D.W., Mohtadi, C. & Tuffs, P.S. (1987). Generalized predictive control. Automatica, 23(2), 137-160.
8. Bierman, G.J. (1977). Factorization Methods for Discrete Sequential Estimation. Academic Press.
