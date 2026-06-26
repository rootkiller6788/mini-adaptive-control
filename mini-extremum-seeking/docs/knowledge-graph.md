# Knowledge Graph — Mini Extremum Seeking

## L1: Definitions
| Term | Definition | Code Artifact |
|------|-----------|---------------|
| Extremum Seeking (ES) | Model-free real-time optimization via perturbation-based gradient estimation | es_controller_t in extremum_seeking.h |
| Perturbation/Dither Signal | Sinusoidal excitation injected to probe the cost function | es_perturbation_t |
| Demodulation | Product of high-pass filtered cost with dither sinusoid | es_step() demod step |
| Gradient Estimation | Average demodulated signal is proportional to true gradient | es_classical_gradient_estimate() |
| Hessian Estimation | Second-derivative estimate via dual-frequency demodulation | es_hessian_estimator_t |
| Sliding Surface | s = dJ/dtheta = 0 defines the extremum | es_sliding_mode_controller_t.sliding_surface |
| Newton Direction | -H^{-1} * grad_est for curvature-independent convergence | es_newton_direction() |
| Multi-variable ES | Parameter vector optimization via frequency multiplexing | es_multivariable_controller_t |
| Discrete-time ES | Sampled-data ES for digital microcontrollers | es_discrete_controller_t |
| Cost Function | Scalar J(theta) to be minimized/maximized | es_cost_function_t |

## L2: Core Concepts
| Concept | Description | Implementation |
|---------|-------------|----------------|
| Time-Scale Separation | omega_h < omega < omega_l, k << omega | es_verify_timescale_separation() |
| Averaging Theory | Fast dither averages to gradient descent dynamics | es_averaging_drift_rate() |
| Gradient Ascent/Descent | theta_hat_dot = +/- k * grad_est | es_step() integrator |
| Frequency-Domain Multiplexing | Distinct frequencies enable per-dimension gradient estimates | es_multivariable_check_frequencies() |
| Low-Pass Filtering | Noise rejection on demodulated signal | es_lowpass_filter_t |
| High-Pass Filtering | DC removal to isolate gradient-related oscillation | es_highpass_filter_t |
| Nyquist Condition | omega < pi/Ts for discrete-time ES | es_discrete_config_init() |
| Finite-Time Convergence | Sliding mode reaches extremum in bounded time | es_sm_reaching_time() |
| Chattering Reduction | Boundary layer smoothing of switching control | es_sm_saturation() |
| Curvature Compensation | Newton ES normalizes gradient by local Hessian | es_hessian_estimator_update() |

## L3: Mathematical Structures
| Structure | Math Representation | Code Type |
|-----------|-------------------|-----------|
| Continuous-time ES dynamics | ODE with 3 time scales | es_controller_t |
| Perturbation waveforms | sin, square, triangle, Gaussian noise | es_perturb_type_t |
| Low-pass filter | H(s) = omega_l/(s + omega_l) | es_lowpass_filter_t |
| High-pass filter | H(s) = s/(s + omega_h) | es_highpass_filter_t |
| Hessian matrix (scalar) | H = J''(theta_hat) | es_hessian_estimator_t |
| Sliding surface | s : R -> R, s=0 at extremum | es_sliding_mode_controller_t |
| Monod kinetics | mu(D) = mu_max*D/(K_s+D) | es_cost_bioreactor() |
| Pacejka-like friction | mu(lambda) = mu_max*lambda/(c1*lambda^2+c2*lambda+c3) | es_cost_abs_slip() |
| PV characteristic | I(V) = I_max - alpha*exp(beta*V) | es_cost_solar_mppt() |

## L4: Fundamental Theorems
| Theorem | Statement | Verification |
|---------|-----------|-------------|
| Krstic-Wang Stability (2000) | Classical ES achieves local exponential stability | Tests validate convergence on quadratic |
| Averaging Theorem | Fast dither averages to gradient descent with rate k*a^2*J''/2 | es_averaging_drift_rate() |
| Semi-global Stability (Newton ES) | Newton ES achieves semi-global practical asymptotic stability | 	est_newton.c |
| Multi-variable Convergence (Ariyur-Krstic 2002) | Independent frequencies ensure independent gradient estimates | 	est_multivariable.c |
| Finite-time Convergence (SM-ES) | Sliding mode reaches extremum in t <= |s(0)|/K | es_sm_reaching_time() |
| Time-Scale Separation | Stable ES requires omega_h << omega << omega_l | es_verify_timescale_separation() |

## L5: Algorithms/Methods
| Algorithm | Description | Reference |
|-----------|-------------|-----------|
| Classical ES | Perturbation + HP filter + demodulation + integration | Krstic & Wang (2000) |
| Newton ES | Gradient + Hessian estimation for curvature-independent convergence | Moase, Manzie, Nesic (2007) |
| Sliding Mode ES | Switching control drives to sliding surface s=0 | Yu & Ozguner (2002) |
| Multi-variable ES | Frequency-division multiplexing for multi-parameter optimization | Ariyur & Krstic (2002) |
| Discrete-time ES | Forward Euler/Tustin discretized ES for digital control | Nesic et al. (2010) |
| Gradient Estimation | Central finite difference via perturbation signal | es_sm_gradient_estimate() |
| Hessian Regularization | H_reg = H + lambda*I for positive definiteness | es_hessian_regularize() |

## L6: Canonical Problems
| Problem | Cost Function | Optimum |
|---------|--------------|---------|
| Quadratic Minimum | J = (theta - theta_opt)^2 | theta = theta_opt |
| Quartic (flat-bottomed) | J = (theta - theta_opt)^4 | theta = theta_opt |
| Bi-modal Gaussian | J = 1 - sum(exp(-(theta-mu_i)^2/sigma)) | Two local minima |
| Rosenbrock (2D) | J = (1-x)^2 + 100*(y-x^2)^2 | (x,y) = (1,1) |
| Combustion Instability | J = A*|phi - phi_crit| + base | phi = phi_crit |
| ABS Slip Optimization | J = -mu(lambda) with Pacejka model | lambda at peak mu |

## L7: Applications
| Application | Domain | Cost Function | Reference |
|-------------|--------|--------------|-----------|
| Solar MPPT | Renewable energy | -P(V) with PV I-V model | Brunton et al. (2010) |
| Bioreactor Optimization | Biochemical engineering | -productivity(D) with Monod kinetics | Wang, Krstic, Bastin (1999) |
| Combustion Instability Control | Aerospace propulsion | Pressure amplitude vs. equivalence ratio | Banaszuk et al. (2004) |
| Formation Flight | Aerospace | Fuel efficiency vs. wingtip spacing | Binetti et al. (2003) |
| ABS Slip Control | Automotive | -friction(slip_ratio) | Drakunov et al. (1995) |

## L8: Advanced Topics
| Topic | Description | Status |
|-------|-------------|--------|
| Chattering Reduction | Boundary layer / higher-order sliding mode | Implemented in es_sm_saturation() |
| Stochastic ES | Gaussian perturbation for global exploration | Framework in ES_PERTURB_STOCHASTIC |
| Time-varying Optimum Tracking | ES with slowly varying cost landscape | Implicit in multi-segment MPPT example |

## L9: Research Frontiers
| Topic | Description | Status |
|-------|-------------|--------|
| Distributed ES | Multi-agent cooperative extremum seeking | Documented, not implemented |
| Safe ES | Barrier-function-constrained extremum seeking | Documented only |
| Quantum ES | Extremum seeking with quantum optimization | Documented only |
| Learning-based ES | Neural network-enhanced perturbation design | Documented only |
