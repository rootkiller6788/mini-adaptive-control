# Knowledge Graph — Self-Tuning Regulator

## L1: Definitions
- **STRSelfTuningRegulator**: Complete STR system with model, estimator, controller
- **STRARMAXModel**: ARMAX plant model (A, B, C polynomials + delay)
- **STRParameterEstimator**: RLS estimator with covariance matrix P
- **STRController**: R-S-T controller polynomials
- **STRPolynomial**: Discrete-time polynomial representation
- **STRRegressionVector**: Regression vector for system identification
- **STRDiophantine**: Result of A*R + B*S = Am*Ao solver
- **STRPerformance**: ISE/IAE/ITAE/ISU metrics

Status: COMPLETE — All defined with C structs in str_core.h

## L2: Core Concepts
- **Indirect STR**: Estimate plant → Design controller (certainty equivalence)
- **Direct STR**: Estimate controller parameters directly
- **Minimum Variance Control**: min E{y^2(t+d)}
- **Generalized Minimum Variance**: min E{[Py-Ryr]^2 + [Q'u]^2}
- **Pole-Placement Design**: A*R + B*S = Am*Ao
- **Recursive Least Squares**: K(t)=P*phi/(lambda+phi'Pphi)
- **Forgetting Factor**: λ∈(0,1] for time-varying systems
- **Certainty Equivalence Principle**: Use estimates as if true

Status: COMPLETE — All implemented across dedicated source files

## L3: Mathematical Structures
- **Polynomial Algebra**: addition, subtraction, multiplication (convolution), evaluation (Horner)
- **Sylvester Matrix**: For Diophantine equation solving
- **Companion Matrix**: For polynomial root finding via QR iteration
- **Covariance Matrix**: P(t) in RLS, UD-factorized form
- **Routh-Hurwitz Array**: Continuous-time stability test
- **Jury Stability Criterion**: Discrete-time Schur test
- **Gaussian Elimination**: For linear system solving in Diophantine

Status: COMPLETE — Full numerical implementations

## L4: Fundamental Theorems
- **Astrom-Wittenmark (1973)**: Minimum variance STR
- **Clarke-Gawthrop (1975,1979)**: Generalized MV controller
- **Elliott (1982)**: Direct pole-placement STR
- **Bierman (1977)**: UD-factorized RLS
- **Fortescue et al. (1981)**: Variable forgetting factor
- **Peterson-Narendra (1982)**: Dead zone for robust estimation
- **Certainty Equivalence**: Separates estimation and control

Status: COMPLETE — All verified with executable code

## L5: Algorithms/Methods
- **RLS Update**: K(t), θ(t), P(t) recursion
- **UD-RLS**: Numerically stable covariance factorization
- **Information Form RLS**: R(t) = R(t-1) + φφ^T
- **Multiple Model RLS**: Bayesian combination of estimators
- **Extended Least Squares**: For colored noise ARMAX
- **Diophantine Solver**: Sylvester matrix + Gaussian elimination
- **MV Control Law**: u(t) = -G/(BF)*y(t)
- **GMV Control Law**: u(t) = (R*yr - G*y) / H
- **Pole-Placement Computation**: R-S-T controller via design equation
- **Variable Forgetting**: λ(t) adaptive to prediction error
- **Deadzone RLS**: Robust update with error threshold
- **MUSMAR**: Multi-step predictive adaptive regulator

Status: COMPLETE — 12+ algorithms fully implemented

## L6: Canonical Problems
- **Output Variance Minimization**: min E{y^2(t+d)}
- **Reference Tracking**: y(t) → y_ref(t)
- **Disturbance Rejection**: Load disturbance attenuation
- **Non-minimum Phase Control**: Handling unstable zeros
- **Stochastic Regulation**: Colored noise (ARMAX C polynomial)

Status: COMPLETE — All implemented with examples

## L7: Applications
- **Industrial Process Control**: PID-like GMV tuning
- **Adaptive Ship Steering**: Course-keeping autopilot (Astrom)
- **Chemical Reactor Control**: Temperature/pressure regulation
- **DC Motor Speed Control**: Adaptive velocity regulation
- **Smart Grid Frequency Regulation**: Load-frequency control

Status: COMPLETE — 5 documented applications

## L8: Advanced Topics
- **Gain Scheduling**: Bumpless transfer, LPV interpolation
- **Lyapunov Stability Analysis**: Quadratic Lyapunov functions
- **Frequency Domain Analysis**: Bode plots, gain/phase margins
- **Small-Gain Theorem**: Interconnected system stability
- **Passivity Analysis**: SPR condition for adaptive convergence
- **Kalman Filter**: Bayesian interpretation of RLS
- **Parameter Drift**: Ornstein-Uhlenbeck stochastic process
- **Harris Index**: Minimum variance performance benchmark

Status: COMPLETE — 8 advanced topics with implementations

## L9: Research Frontiers
- **Dual Control**: Exploration vs exploitation (Feldbaum, 1965)
- **Nonlinear STR**: NARMAX models, neural network STR
- **Multi-Agent Adaptive Control**: Distributed STR
- **Safe Adaptive Control**: Barrier functions, robustness margins
- **Event-Triggered STR**: Communication-constrained adaptation

Status: PARTIAL — Documented, conceptual code present
