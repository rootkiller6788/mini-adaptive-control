# Course Alignment — mini-mrac-design

## Nine-School Curriculum Mapping

### MIT (Massachusetts Institute of Technology)

**6.245 Multivariable Control Systems** — Lecture 18: Adaptive Control
- MIT Rule derivation: Covered by `mrac_mit_sensitivity` + `mrac_mit_update_*`
- Lyapunov-based MRAC: Covered by `mrac_lyapunov_update_state`
- Barbalat convergence: Covered by `mrac_check_barbalat`

**16.30 Estimation and Control** — Adaptive Control Module
- Recursive least squares: Covered by `mrac_rls_update`
- Parameter convergence: Covered by `mrac_check_pe`

### Stanford University

**AA271A Adaptive Control** — Gradient and LS Methods
- Normalized gradient: Covered by `mrac_gradient_update_normalized`
- RLS with forgetting: Covered by `mrac_rls_update`
- Composite adaptation: Covered by `mrac_composite_update`

**ENGR205 Introduction to Control Design**
- Reference model design: Covered by Butterworth/Bessel/ITAE constructors
- KYP lemma: Covered by `mrac_kyp_check_spr` + `mrac_kyp_construct_p`

### UC Berkeley

**ME232 Advanced Control Systems** — Adaptive Control Module
- Robust modifications: Covered by all `mrac_robust_*` functions
- Dead-zone analysis: Covered by `mrac_robust_deadzone_update`
- Projection algorithm: Covered by `mrac_robust_projection_*`

### CMU (Carnegie Mellon University)

**24-774 Adaptive Control** — Full Semester Course
- Sigma-modification: Covered by `mrac_robust_sigma_update`
- E-modification: Covered by `mrac_robust_e_update`
- Matching conditions: Covered by `mrac_check_matching_conditions`

### Princeton University

**MAE 546 Adaptive and Learning Control**
- Composite adaptation: Covered by `mrac_composite_update`
- RLS with forgetting factor: Covered by `mrac_rls_update`
- SPR analysis: Covered by `mrac_ref_is_spr` + `mrac_kyp_check_spr`

### Caltech

**CDS110 Introduction to Control** — Lyapunov Stability
- Quadratic Lyapunov functions: Covered by `mrac_lyapunov_eval`
- Lyapunov derivative: Covered by `mrac_lyapunov_derivative`
- Cholesky PD test: Covered by `mrac_is_positive_definite`

**CDS240 Nonlinear Control** — Barbalat and Convergence
- Barbalat's lemma: Covered by `mrac_check_barbalat`
- Convergence classification: Covered by `mrac_barblat_convergence`

### University of Cambridge

**Part II Control Theory / 4F2 Adaptive Control**
- Reference model specification: Covered by ref model constructors
- Butterworth/Bessel/ITAE filters: Covered with analytical implementations
- Step response analysis: Covered by `mrac_ref_step_response`

### University of Oxford

**B16 Adaptive Control** — Output Feedback MRAC
- State filter design: Covered by `mrac_design_state_filter`
- Output-feedback regressor: Covered by `mrac_filter_step`
- Augmented error: Covered by `mrac_error_auxiliary_signal`

### ETH Zurich

**227-0216 Adaptive Control / 263-4650 Advanced Topics in Control**
- Robust adaptive control: Covered by all robust strategies
- Parameter projection: Covered by `mrac_robust_projection_*`
- Normalization: Covered by `mrac_normalization_update`
