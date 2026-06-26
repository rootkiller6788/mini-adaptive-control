# Knowledge Graph — Persistent Excitation

## L1: Definitions
| # | Concept | Definition | Code Artifact |
|---|---------|-----------|---------------|
| 1 | Persistent Excitation (PE) | A signal φ(t) is PE if ∃α>0,T₀>0: ∫_t^{t+T₀} φ(τ)φ(τ)^T dτ ≥ αI | `pe_condition_t` in pe_core.h |
| 2 | Information Matrix | R(t) = ∫_0^t φ(τ)φ(τ)^T dτ | `pe_information_matrix_t` in pe_core.h |
| 3 | Regression Vector | φ(t) ∈ R^p: vector of measured signals | `pe_regressor_t` in pe_core.h |
| 4 | PE Level (α) | Minimum eigenvalue lower bound | `pe_condition_t.alpha` |
| 5 | PE Window (T₀) | Time/sample window length | `pe_condition_t.T0` |
| 6 | Excitation Order | Number of modes excited (=dimension PE guarantees) | `pe_signal_spec_t.excitation_order` |

## L2: Core Concepts
| # | Concept | Description | Code |
|---|---------|-------------|------|
| 1 | Continuous vs Discrete PE | Integral form vs. summation form | `pe_time_domain_t` |
| 2 | PE Necessity | Exponential convergence ⇒ PE (Morgan & Narendra 1977) | `pe_verify_necessity()` |
| 3 | PE Sufficiency | PE ⇒ Exponential convergence (Anderson 1977) | `pe_verify_sufficiency()` |
| 4 | Forgetting Factor | λ∈(0,1]: discounts old data | `pe_detect_recursive()` |
| 5 | Covariance Decay | tr(P(k))→0 iff PE holds | `pe_rls_verify_covariance_decay()` |
| 6 | Joint PE | Cooperative excitation across agents | `pe_distributed_joint_check()` |

## L3: Mathematical Structures
| # | Structure | Description | Code |
|---|-----------|-------------|------|
| 1 | Symmetric PSD Matrix | R = R^T ≥ 0 | `pe_information_matrix_t.data` |
| 2 | Eigenvalue Decomposition | R = VΛV^T, λ₁≥...≥λ_p≥0 | `pe_symmetric_eigenvalues_full()` |
| 3 | Rank-1 Update | R += φφ^T | `pe_information_matrix_update_rank1()` |
| 4 | Power Iteration | v_{k+1}=Av_k/‖Av_k‖ | `pe_symmetric_power_iteration()` |
| 5 | LU Decomposition | A = LU for det computation | `pe_matrix_determinant()` |
| 6 | Condition Number | κ = λ_max/λ_min | `pe_condition_number()` |

## L4: Fundamental Laws
| # | Theorem | Statement | Code |
|---|---------|-----------|------|
| 1 | Anderson (1977) | PE ⇒ exponential stability of adaptive error dynamics | `pe_verify_sufficiency()` |
| 2 | Morgan-Narendra (1977) | Exponential convergence ⇒ PE is necessary | `pe_verify_necessity()` |
| 3 | Boyd-Sastry (1986) | m sinusoids ⇒ PE order 2m (cont.) or 2m+1 (disc.) | `pe_signal_min_sinusoids_for_order()` |
| 4 | Lyapunov Convergence | V(θ̃)=θ̃^TΓ⁻¹θ̃, V̇=-2e²≤0 | `pe_lyapunov_function()` |
| 5 | Exponential Rate Bound | β_min = α·λ_min(Γ) ≤ β ≤ α·λ_max(Γ) = β_max | `pe_exponential_rate_bounds()` |

## L5: Algorithms/Methods
| # | Algorithm | Description | Code |
|---|-----------|-------------|------|
| 1 | Eigenvalue PE Detection | λ_min(R) ≥ α test | `pe_detect_eigenvalue_method()` |
| 2 | Condition Number PE Detection | κ(R) ≤ κ_threshold | `pe_detect_condition_number()` |
| 3 | Recursive PE Detection | R_k = λR_{k-1} + φ_kφ_k^T | `pe_detect_recursive()` |
| 4 | Determinant Ratio PE Detection | det(R)/tr(R)^p > δ | `pe_detect_determinant_ratio()` |
| 5 | Sliding Window PE Detection | Fixed N, add/subtract outer products | `pe_detect_sliding_window()` |
| 6 | Spectral Line Detection | DFT-based frequency counting | `pe_detect_spectral_lines()` |
| 7 | Information Growth Detection | d/dt λ_min(R(t)) ≥ γ | `pe_detect_information_growth()` |
| 8 | Sum-of-Sinusoids Design | u(t)=ΣA_i sin(ω_it+φ_i) | `pe_signal_sinusoidal_sum()` |
| 9 | PRBS Generation | LFSR with primitive polynomial | `pe_signal_prbs_generate()` |
| 10 | Chirp Generation | Linear frequency sweep | `pe_signal_chirp_generate()` |
| 11 | Multisine (Schroeder) | Phase-optimized multisine | `pe_signal_multisine_generate()` |
| 12 | RLS with PE | P(t)→0 iff PE | `pe_rls_update_pe()` |
| 13 | LMS with PE | μ affects convergence rate | `pe_lms_update_pe()` |

## L6: Canonical Problems
| # | Problem | Description | Code |
|---|---------|-------------|------|
| 1 | ARX System Identification | A(q)y(t)=B(q)u(t-nk)+e(t) | `pe_arx_build_regressor()` |
| 2 | FIR Identification | y(t)=Σb_i u(t-i) | `pe_fir_check_pe()` |
| 3 | Gradient Adaptive Law | θ̇=-Γφe | `pe_gradient_step()` |

## L7: Applications
| # | Application | Domain | Reference |
|---|-------------|--------|-----------|
| 1 | Adaptive Flight Control | Aerospace (Boeing, NASA, F-35) | Dydek et al. (2010) |
| 2 | Engine Control | Automotive (Toyota, Tesla) | Åström & Wittenmark |
| 3 | Smart Grid Estimation | Power systems | Zhao et al. (2019) |

## L8: Advanced Topics
| # | Topic | Description | Code |
|---|-------|-------------|------|
| 1 | Nonlinear PE | Local PE via linearization | `pe_nonlinear_local_check()` |
| 2 | Time-Varying PE | PE with drifting parameters | `pe_time_varying_pe_check()` |
| 3 | Stochastic PE | PE in expectation | `pe_stochastic_pe_test()` |
| 4 | Distributed PE | Multi-agent cooperative excitation | `pe_distributed_joint_check()` |
| 5 | Bayesian PE | Prior precision as virtual excitation | `pe_bayesian_prior_information()` |

## L9: Research Frontiers
| # | Topic | Status |
|---|-------|--------|
| 1 | Finite-time PE | Documented, not implemented |
| 2 | Data-driven PE verification | Documented, not implemented |
| 3 | PE in reinforcement learning | Documented, not implemented |
