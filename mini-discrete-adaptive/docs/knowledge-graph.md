# Knowledge Graph -- mini-discrete-adaptive

## L1: Definitions
- DACStrategy: STR_DIRECT, STR_INDIRECT, MRAC_GRADIENT, MRAC_SPR_LYAPUNOV, GPC, LQG_ADAPTIVE, DUAL_CONTROL
- DACEstimatorType: RLS, RLS_FORGET, ELS, RIV, GRADIENT, KALMAN, PROJECTION, NORMALIZED_GRAD
- DACRobustMod: NONE, SIGMA, EPSILON, DEADZONE, PROJECTION, LEAKAGE, SWITCHING_SIGMA
- DACPersistExcitation: NONE, WEAK, MODERATE, STRONG
- DACStability: STABLE, MARGINAL, UNSTABLE, NONMINIMUM_PHASE, STOCHASTIC
- DACAdaptiveState: INIT, TUNING, CONVERGED, BURSTING, DETUNED

## L2: Core Concepts
- Certainty Equivalence Principle
- STR Cycle: Estimate -> Design -> Apply
- MRAC: Model Reference objective y(k) -> y_m(k)
- Persistence of Excitation
- Minimum Phase requirement for MVC/MRAC
- Diophantine equation: A*R + q^(-d)*B*S = A_c

## L3: Mathematical Structures
- State-space: x(k+1) = A x(k) + B u(k)
- Polynomial algebra in q^(-1)
- ARMAX and CARIMA models
- Sylvester matrix for Diophantine
- Cholesky for GPC optimization
- Jury stability test
- SPR condition: Re[H(e^(jw))] > 0
- Lyapunov function for MRAC

## L4: Fundamental Theorems
- Narendra-Annaswamy MRAC Stability (1989)
- Goodwin-Ramadge-Caines STR Convergence (1980)
- Anderson-Johnson PE Exponential Convergence (1982)
- Jury Stability Test for discrete polynomials
- Lyapunov MRAC: Delta V <= 0 under SPR
- Fortescue Variable Forgetting (1981)

## L5: Algorithms (19 total)
1. Standard RLS with forgetting
2. U-D factorized RLS (Bierman)
3. ELS for ARMAX models
4. RIV estimation
5. Stochastic gradient update
6. Projection algorithm
7. Kalman filter estimation
8. MIT Rule gradient adaptation
9. SPR-Lyapunov update
10. Diophantine solver (Sylvester + Gaussian)
11. Pole placement STR design
12. Minimum variance controller
13. Generalized Minimum Variance
14. GPC via Cholesky factorization
15. One-step-ahead controller
16. Variable forgetting factor
17. Directional forgetting
18. PE condition number
19. Bursting detection

## L6: Canonical Problems
1. Pole placement for 2nd-order plant
2. MRAC gradient-based tracking
3. GPC multi-step predictive control

## L7: Applications
1. MRAC closed-loop simulation
2. Self-tuning regulator
3. GPC receding horizon control

## L8: Advanced Topics (2/5)
- [x] Lyapunov stability analysis
- [x] Bursting detection (Anderson 1985)
- [ ] Stochastic LQG-adaptive
- [ ] Dual control
- [ ] Multi-model adaptive

## L9: Research Frontiers
- Meta-adaptation via supervisor
- Time-varying parameter tracking
- Robust adaptive framework