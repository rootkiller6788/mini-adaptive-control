# Knowledge Graph — mini-mrac-design

## L1: Definitions (Complete)

| Definition | C Implementation | Description |
|-----------|-----------------|-------------|
| MRAC System | `mrac_system_t` | Aggregated adaptive control structure |
| Reference Model | `mrac_ref_model_t` | Desired stable LTI dynamics: dx_m/dt = A_m x_m + B_m r |
| Plant Model | `mrac_plant_t` | Unknown physical system: dx_p/dt = A_p x_p + B_p u |
| Control Law | `mrac_control_law_t` | Adaptive feedback: u = -K_hat x_p + L_hat r |
| Tracking Error | `mrac_error_t` | e(t) = x_p(t) - x_m(t), with L2 and L-inf norms |
| Adaptation Gains | `mrac_adaptation_gains_t` | Gamma matrix, scalar gamma, diagonal flag |
| System Order | `mrac_system_order_t` | (n_states, n_inputs, n_outputs) dimension descriptor |
| Linear Error Model | `mrac_linear_error_model_t` | e = H(s)[theta_tilde' * omega] standard form |
| Augmented Error | `mrac_augmented_error_t` | e_a = theta_tilde' * phi_aug (Monopoli, 1974) |
| Solver Config | `mrac_config_t` | Adaptation type, robust type, dt, gains, bounds |

## L2: Core Concepts (Complete)

| Concept | Implementation | Knowledge Point |
|---------|---------------|-----------------|
| Model Following | `mrac_ref_step` + `mrac_plant_step` | Plant tracks reference model behavior |
| Certainty Equivalence | `mrac_system_step` | Use parameter estimates as if true |
| Matching Conditions | `mrac_check_matching_conditions` | A_m = A_p - B_p K*, B_m = B_p L* |
| SPR Property | `mrac_kyp_check_spr` / `mrac_ref_is_spr` | Re[H(jw)] > 0 for output-feedback MRAC |
| Sensitivity Function | `mrac_mit_sensitivity` / `mrac_error_sensitivity_freq` | de/d(theta) for gradient-based adaptation |
| Adaptation Type Selection | `mrac_adaptation_type_t` enum | MIT, Lyapunov, Gradient, RLS, Composite, LQG |
| Robust Strategy | `mrac_robust_type_t` enum | None, Sigma, E-mod, Deadzone, Projection, Norm, Hybrid |
| Convergence Class | `mrac_convergence_t` enum | Asymptotic, Exponential, Bounded, Unknown |
| Parameter Identifiability | `mrac_check_pe` | PE = exponential parameter convergence |
| Matching Gain Computation | `mrac_compute_matching_gains` | B_p^{-1}(A_p - A_m), B_p^{-1} B_m |

## L3: Mathematical Structures (Complete)

| Structure | Implementation | Mathematical Form |
|-----------|---------------|-------------------|
| State-Space Model | A_m, B_m, C_m matrices | dx/dt = A x + B u, y = C x |
| Lyapunov Matrix | P matrix from A'P+PA=-Q | V(x) = x'Px, V_dot = -x'Qx |
| Linear Error Model | `mrac_linear_error_model_t` | e_1 = H(s)[theta_tilde' * omega] |
| Augmented Error Structure | `mrac_augmented_error_t` | e_a = theta_tilde' * phi_aug |
| State Filter | Lambda, l matrices | d(omega)/dt = Lambda*omega + l*signal |
| Sensitivity Function | H(jw) evaluation | H(s) = C_m(sI-A_m)^{-1}B_m |
| Controllable Canonical Form | 2nd order reference models | A = [0 1; -w_n^2 -2*z*w_n] |
| Observable Canonical Form | State filter design | A = companion with binomial coefficients |
| Error Norms | L2 norm, L-inf norm | ||e||_2, ||e||_inf |
| Regression Vector | omega = [x_p; r] | Stacked state and reference |

## L4: Fundamental Laws (Complete)

| Theorem/Law | Implementation | Statement |
|-------------|---------------|-----------|
| Lyapunov Stability | `mrac_lyapunov_eval` + `mrac_lyapunov_derivative` | V(x)>0, V_dot(x)<=0 => stable |
| Lyapunov Equation | `mrac_lyapunov_solve_p` + `mrac_kyp_construct_p` | A'P + PA = -Q |
| Lyapunov Triple Verification | `mrac_verify_lyapunov_triple` | P>0, Q>0, ||A'P+PA+Q||<tol |
| Barbalat's Lemma | `mrac_check_barbalat` | V_dot->0 => e->0 (even with V_dot<=0) |
| Barbalat Convergence | `mrac_barblat_convergence` | Automated convergence classification |
| KYP Lemma (SPR) | `mrac_kyp_check_spr` | SPR <=> P>0: A'P+PA<0, PB=C' |
| Hurwitz Stability | `mrac_check_hurwitz` | All eigenvalues Re<0 <=> P>0 from Lyapunov eq |
| Matching Conditions | `mrac_check_matching_conditions` | Erzberger (1968): structural condition for MRAC |
| Persistency of Excitation | `mrac_check_pe` | Morgan & Narendra (1977): PE <=> exponential convergence |
| Positive Definiteness | `mrac_is_positive_definite` | Cholesky: P>0 iff P=LL' with L_ii>0 |

## L5: Algorithms/Methods (Complete)

| Algorithm | Implementation | Complexity |
|-----------|---------------|------------|
| MIT Rule (scalar) | `mrac_mit_update_scalar` | O(1) |
| MIT Rule (vector) | `mrac_mit_update_vector` | O(n_params) |
| MIT Sensitivity Filter | `mrac_mit_sensitivity` | O(1) |
| Lyapunov State-Feedback MRAC | `mrac_lyapunov_update_state` | O(n*m + n^2) |
| Lyapunov SPR MRAC | `mrac_lyapunov_update_spr` | O(n_params) |
| Normalized Gradient Descent | `mrac_gradient_update_normalized` | O(n_params) |
| Recursive Least Squares | `mrac_rls_update` | O(n_params^2) |
| Composite Adaptation | `mrac_composite_update` | O(n_params) |
| Lyapunov Equation Solver | `mrac_lyapunov_solve_p` | O(n^3) |
| Gaussian Elimination | `solve_linear_system` (internal) | O(n^3) |
| Cholesky Decomposition | `cholesky_decompose` / `lv_cholesky` | O(n^3/6) |
| Power Iteration (eigenvalue) | `lv_min_eigenvalue` | O(n^2 * iter) |
| Reference Model Optimization | `mrac_ref_optimal_bandwidth` | O(1) |
| State Filter Step | `mrac_filter_step` | O(n_f^2) |

## L6: Canonical Problems (Complete)

| Problem | Example | Verification |
|---------|---------|-------------|
| 1st-Order Square-Wave Tracking | `example_first_order.c` | Tracking error -> 0, gains converge |
| 2nd-Order Butterworth Step | `example_second_order.c` | Rise time ~0.38s at 5 rad/s |
| Robust MRAC Comparison | `example_robust_mrac.c` | Sigma vs E-mod vs Dead-zone |
| Matching Gain Computation | `test_matching_gains` test | K*, L* match analytically |
| Hurwitz Stability Verification | `test_hurwitz_*` tests | 1st/2nd order stability check |
| Step Response Analysis | `mrac_ref_step_response` | DC gain = 1, overshoot matches zeta |
| Bode Magnitude Response | `mrac_ref_bode_magnitude` | -3dB bandwidth verification |
| SPR Verification | `test_kyp_spr` test | 1st order SPR conditions hold |

## L7: Applications (Complete)

| Application | Knowledge Point | Implementation |
|-------------|----------------|---------------|
| Aerospace Adaptive Autopilot | Apollo MIT rule heritage | `mrac_mit_sensitivity` (1950s MIT Instrumentation Lab) |
| X-15 Adaptive Flight Control | First practical MRAC | Sigma-modification prevents drift at high dynamic pressure |
| Robotics Adaptive Control | Unknown payload/inertia | Lyapunov MRAC for trajectory tracking |
| Process Control | Time-varying plant parameters | RLS with forgetting factor for slow drift |
| Automotive Engine Control | Varying operating conditions | Normalized gradient for wide signal ranges |
| Power Electronics | Unknown load impedance | SPR Lyapunov for output feedback |

## L8: Advanced Topics (Complete)

| Topic | Implementation | Theorem/Reference |
|-------|---------------|-------------------|
| Sigma-Modification | `mrac_robust_sigma_update` | Ioannou & Kokotovic (1983) |
| Sigma-Mod (full Gamma) | `mrac_robust_sigma_update_full` | Matrix-valued leakage |
| E-Modification | `mrac_robust_e_update` | Narendra & Annaswamy (1987) |
| Dead-Zone | `mrac_robust_deadzone_update` | Peterson & Narendra (1982) |
| Box Projection | `mrac_robust_projection_update` | Astrom & Wittenmark (2013), Sec 5.9 |
| Norm Projection | `mrac_robust_projection_norm` | Hypersphere constraint |
| Dynamic Normalization | `mrac_normalization_update` | Ioannou & Sun (1996), Sec 4.4 |
| Regressor Normalization | `mrac_normalize_regressor` | phi/m^2 bounded => signals bounded |
| Hybrid Sigma+E | `mrac_robust_hybrid_update` | Combined constant + error-dependent leakage |
| Robust Dispatcher | `mrac_robust_apply` | Runtime strategy switching |

## L9: Research Frontiers (Partial)

| Topic | Status | Description |
|-------|--------|-------------|
| L1 Adaptive Control | Documented | Guaranteed transient via low-pass filtering (Hovakimyan & Cao, 2010) |
| Data-Driven MRAC | Documented | Gaussian process / neural network adaptation |
| Multi-Agent MRAC | Documented | Distributed formation control with local adaptation |
| Safe Adaptive Control | Documented | Barrier functions + projection for constraint satisfaction |
| Event-Triggered MRAC | Documented | Adaptation only when error exceeds threshold |
| Meta-Learning for MRAC | Documented | Learn-to-adapt across related tasks |
| Quantum Adaptive Control | Documented | MRAC for quantum system stabilization |
