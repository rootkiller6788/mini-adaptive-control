# Knowledge Graph — mini-multivariable-adaptive

## L1: Definitions
- MIMO state-space model (dx/dt=Ax+Bu, y=Cx+Du)
- Transfer function matrix G(s)=[G_ij(s)]
- Relative Gain Array (RGA)
- Niederlinski Index (NI)
- Persistence of Excitation (PE)
- Strictly Positive Real (SPR) condition
- Matching condition (MIMO MRAC)
- Interactor matrix
- Certainty Equivalence Principle
- Adaptive control strategies: Direct MRAC, Indirect MRAC, STR Explicit, STR Implicit, APPC, L1-Adaptive

## L2: Core Concepts
- Multivariable coupling and interaction
- Controllability (Kalman rank condition)
- Observability (Kalman rank condition)
- Diagonal dominance (Gershgorin)
- Decoupling (steady-state, simplified, inverted, dynamic)
- Parameter convergence (PE condition)
- Robustness to unmodeled dynamics
- Normalizing signal
- Model validation (AIC, BIC)

## L3: Mathematical Structures
- Matrix algebra (multiply, add, subtract, transpose)
- LU decomposition with partial pivoting
- Gauss-Jordan matrix inversion
- Determinant computation
- Condition number estimation
- Vector norms (Euclidean, Frobenius)
- Eigenvalue computation (QR algorithm)
- Lyapunov equation solver (Kronecker + iterative)
- Gramian computation (controllability, observability)

## L4: Fundamental Laws
- Kalman controllability theorem (rank([B AB ... A^{n-1}B]) == n)
- Kalman observability theorem (rank([C; CA; ...; CA^{n-1}]) == n)
- Lyapunov stability theorem (A Hurwitz => stable)
- Niederlinski theorem (NI < 0 => decentralized integral control unstable)
- Morse-Pait condition (high-frequency gain nonsingular with known sign)
- Bristol RGA properties (row/col sum = 1)
- SPR condition (Re[G(jw)] > 0 for all w)
- Certainty equivalence principle

## L5: Algorithms/Methods
- QR eigenvalue algorithm (Hessenberg + Francis double-shift QR)
- LU decomposition (Crout/Doolittle with partial pivoting)
- Steady-state decoupling design
- Simplified decoupling design
- Dynamic decoupling via interactor
- Inverted decoupling (feedback structure)
- RLS parameter estimation
- RLS with UD factorization (Bierman, 1977)
- Directional forgetting (Kulhavy, 1987)
- Gradient (MIT rule) estimation
- Normalized gradient estimation
- Parameter projection estimation
- Minimum variance control (STR)
- Generalized minimum variance (GMV) control
- Pole placement design (STR)
- Generalized Predictive Control (GPC)
- Diophantine equation solver
- State-feedback MRAC update
- Balanced truncation model reduction
- Gramian computation (truncated infinite sum)

## L6: Canonical Problems
- MIMO controllability test
- MIMO observability test
- RGA-based loop pairing
- Decoupling index computation
- Niederlinski stability analysis
- Gershgorin diagonal dominance
- SPR verification
- Minimum variance control design
- Model validation (residual analysis)

## L7: Applications
- Industrial process control decoupling
- Multivariable self-tuning regulation
- Boeing 747 lateral control (documented)
- Chemical process MIMO control (documented)

## L8: Advanced Topics
- Robust modifications (sigma, e, epsilon, deadzone, projection, switching-sigma)
- Normalizing signal for robust adaptation
- Morse-Pait high-frequency gain condition
- Balanced realization and truncation
- GPC receding horizon optimization
- Interactor matrix theory
- Augmented error model (Monopoli)

## L9: Research Frontiers
- L1-adaptive control (documented)
- Meta-complexity in adaptive control (documented)
- Directional forgetting in RLS
- Switching adaptive control strategies
