# Knowledge Graph — mini-gain-scheduling

## L1: Definitions
| Entry | Type | File |
|-------|------|------|
| gs_gain_schedule_t | struct | gain_schedule.h |
| gs_operating_point_t | struct | gain_schedule.h |
| gs_schedule_result_t | struct | gain_schedule.h |
| gs_grid_config_t | struct | gain_schedule.h |
| gs_interp_method_t | enum | gain_schedule.h |
| gs_sched_var_type_t | enum | gain_schedule.h |
| lpv_system_t | struct+union | lpv_system.h |
| lpv_affine_t | struct | lpv_system.h |
| lpv_polytopic_t | struct | lpv_system.h |
| lpv_grid_t | struct | lpv_system.h |
| nonlinear_system_t | struct | linearization.h |
| linearization_result_t | struct | linearization.h |
| local_controller_t | struct | controller_design.h |
| controller_family_t | struct | controller_design.h |
| frozen_stability_t | struct | stability.h |
| lyapunov_result_t | struct | stability.h |
| quadratic_stability_t | struct | stability.h |

## L2: Core Concepts
| Concept | Implementation |
|---------|---------------|
| Divide-and-conquer decomposition | gs_init, gs_add_operating_point |
| Grid-based linearization | operating point grid construction |
| Runtime scheduling (theta -> K) | gs_schedule |
| Control law: u = u_eq - K(x-x_eq) | gs_compute_control |
| LPV evaluation: S(theta) = S0 + sum theta_i*S_i | lpv_evaluate |
| Bumpless transfer | ss_schedule_with_bumpless |
| Parameter-dependent system | lpv_affine_init, lpv_polytopic_init |

## L3: Mathematical Structures
| Structure | Implementation |
|-----------|---------------|
| Jacobian matrix (finite diff) | jacobian_state, jacobian_input |
| Equilibrium condition f(x,u)=0 | find_equilibrium_newton |
| LPV affine structure | lpv_affine_t (A0 + sum theta_i*A_i) |
| LPV polytopic structure | lpv_polytopic_t (convex hull of vertices) |
| Matrix exponential | mat_expm_scaling_squaring |
| Schur decomposition | mat_schur_decomp |
| QR eigenvalue algorithm | mat_qr_eigenvalues |

## L4: Fundamental Theorems
| Theorem | Verification | Source |
|---------|-------------|--------|
| Frozen-time stability (Shamma-Athans 1990) | gs_validate, check_frozen_stability | stability.c |
| Lyapunov equation: A^T P + PA = -Q | solve_lyapunov_continuous | stability.c |
| Quadratic stability (Becker-Packard 1994) | check_quadratic_stability_lpv | stability.c |
| Separation principle (Kalman 1960) | design_lqg | controller_design.c |
| Shamma-Athans rate bound | compute_rate_bound | stability.c |
| Small-gain theorem | check_small_gain_lpv | stability.c |

## L5: Algorithms/Methods
| Algorithm | Implementation |
|-----------|---------------|
| LQR via ARE (Schur method, Laub 1979) | design_lqr |
| Pole placement (Ackermann) | design_pole_placement |
| Luenberger observer (dual PP) | design_observer |
| LQG (separation principle) | design_lqg |
| Nearest-neighbor interpolation | interp_nearest |
| Linear interpolation (IDW) | interp_linear |
| PCHIP interpolation | interp_pchip |
| Lagrange polynomial interpolation | interp_polynomial |
| Cubic spline interpolation | interp_spline |
| Newton method with line search | find_equilibrium_newton |
| Equilibrium manifold tracing | trace_equilibrium_manifold |
| RK4 integration for LPV | lpv_sim_rk4 |
| Grid-to-affine conversion | lpv_grid_to_affine |
| Affine-to-polytopic conversion | lpv_affine_to_polytopic |
| Cholesky/LU/QR factorizations | matrix_utils.c |
| Matrix exponential (Padé) | mat_expm_scaling_squaring |
| Algebraic Riccati equation | mat_are_schur |

## L6: Canonical Problems
| Problem | Example |
|---------|---------|
| Inverted pendulum gain scheduling | ex1_basic_schedule.c |
| LPV spring-mass-damper analysis | ex2_lpv_sim.c |
| Stability margin computation | ex3_stability.c |

## L7: Applications
| Application | Location |
|-------------|----------|
| Aerospace control (bumpless transfer) | scheduling_strategy.c |
| Nonlinear plant linearization | linearization.c |
| Optimal control with observer | controller_design.c (LQG) |

## L8: Advanced Topics
| Topic | Implementation |
|-------|---------------|
| Parameter-dependent Lyapunov | compute_parameter_dependent_lyapunov |
| Gap metric (Vinnicombe 2001) | compute_gap_metric |
| Small-gain theorem for LPV | check_small_gain_lpv |
| Velocity-based linearization | velocity_linearize |
| Automatic grid generation | ss_grid_automatic |

## L9: Research Frontiers
- LPV control synthesis via LMIs (documented, not implemented)
- Data-driven gain scheduling (future)
- Stochastic scheduling for uncertain parameters (future)
