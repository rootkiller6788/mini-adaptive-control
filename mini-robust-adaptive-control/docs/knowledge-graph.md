# Knowledge Graph: Robust Adaptive Control

## L1: Definitions — Complete

| ID | Term | Definition | Source |
|----|------|-----------|--------|
| 1.1 | Robust Adaptive Control | Adaptive control with guaranteed boundedness despite unmodeled dynamics | Ioannou & Sun (1996) |
| 1.2 | Parameter Drift | Unbounded growth of parameter estimates due to disturbances | Rohrs et al. (1985) |
| 1.3 | Bursting Phenomenon | Intermittent large oscillations in adaptive systems | Anderson (1985) |
| 1.4 | Unmodeled Dynamics | High-frequency plant dynamics not captured in the nominal model | Ioannou & Kokotovic (1983) |
| 1.5 | Robust Stability Margin | Quantified tolerance to uncertainties that preserves stability | Tao (2003) |
| 1.6 | Persistence of Excitation (PE) | Condition ensuring parameter convergence | Anderson (1977) |
| 1.7 | Normalized Adaptive Law | Adaptation using bounded regressor phi/m | Praly (1983) |
| 1.8 | Projection Operator | Constraint-enforcing parameter update mechanism | Krstic et al. (1995) |

## L2: Core Concepts — Complete

| ID | Concept | Implementation |
|----|---------|---------------|
| 2.1 | Sigma-modification | rac_sigma_modification() - damping term -sigma*Gamma*theta |
| 2.2 | E-modification | rac_e_modification() - error-scaled damping |
| 2.3 | Switching-sigma | rac_switching_sigma_modification() - thresholded damping |
| 2.4 | Dead-zone modification | rac_deadzone_modification() - stops adaptation near zero error |
| 2.5 | Leakage | rac_leakage_modification() - drives toward nominal parameters |
| 2.6 | Normalization | RACNormalizer - bounds regressor signal |
| 2.7 | Parameter projection | rac_projection_hypercube/hypersphere/smooth_convex |
| 2.8 | Multiple-model switching | RACSwitchedController - hysteresis + dwell-time |
| 2.9 | Bounded-gain forgetting | rac_bounded_gain_forgetting() - covariance regularization |
| 2.10 | Composite modification | rac_composite_sigma_e_modification() |

## L3: Mathematical Structures — Complete

| ID | Structure | C Type |
|----|-----------|--------|
| 3.1 | System state vector | RACVector (dense double vector) |
| 3.2 | State-space matrices | RACMatrix (row-major double matrix) |
| 3.3 | State-space quadruple | RACStateSpace {A,B,C,Am,Bm} |
| 3.4 | Transfer function | RACPlantModel {num,den,poles,zeros} |
| 3.5 | Reference model | RACReferenceModel {wn,zeta,Tr,Ts,Mp,BW} |
| 3.6 | Adaptive controller | RACController {theta,P,Kx,Kr,stability,...} |
| 3.7 | Projection constraint set | RACProjectionSet {type,bounds,S,grad_S} |
| 3.8 | Normalization state | RACNormalizer {m,alpha,n_s} |
| 3.9 | Switched controller bank | RACSwitchedController {candidates,hysteresis,dwell} |
| 3.10 | PE covariance estimator | RACPersistenceExcitation {phi_buffer,covariance,min_eig} |

## L4: Fundamental Laws — Complete

| ID | Theorem | Statement |
|----|---------|-----------|
| 4.1 | Ioannou-Kokotovic Sigma-mod Theorem | With sigma>0, all signals are globally uniformly ultimately bounded |
| 4.2 | Narendra-Annaswamy E-mod Theorem | |e1|-scaled damping reduces steady-state error vs sigma-mod |
| 4.3 | Praly Normalization Theorem | phi/m is bounded; normalized law with dead-zone guarantees boundedness |
| 4.4 | Kreisselmeier Forgetting Bound | Recursive m^2 with alpha provides computable signal bound |
| 4.5 | Projection Properties (Krstic) | theta in Theta; tilde{theta}^T(Proj{tau}-tau)<=0; ||Proj{tau}||<=||tau|| |
| 4.6 | Hysteresis Switching Lemma (Morse) | With h>0, number of switches is finite |
| 4.7 | Dwell-Time Theorem (Narendra) | With T_d>0, closed-loop is stable if each candidate stabilizes |
| 4.8 | Anderson Bursting Theorem | Lack of PE + unmodeled dynamics -> intermittent instability |
| 4.9 | Rohrs Counterexample | Standard MRAC can go unstable with unmodeled high-frequency dynamics |
| 4.10 | Peterson-Narendra Dead-zone | |e1|<=d0 stops adaptation; error converges to d0-neighborhood |

## L5: Algorithms/Methods — Complete

| ID | Algorithm | Function |
|----|-----------|----------|
| 5.1 | Sigma-modification update | rac_sigma_modification() |
| 5.2 | E-modification update | rac_e_modification() |
| 5.3 | Switching-sigma update | rac_switching_sigma_modification() |
| 5.4 | Dead-zone adaptation | rac_deadzone_modification() |
| 5.5 | Normalized gradient update | rac_normalized_gradient_update() |
| 5.6 | Leakage-modification update | rac_leakage_modification() |
| 5.7 | Bounded-gain forgetting | rac_bounded_gain_forgetting() |
| 5.8 | Composite sigma+e update | rac_composite_sigma_e_modification() |
| 5.9 | Hypercube projection | rac_projection_hypercube() |
| 5.10 | Hypersphere projection | rac_projection_hypersphere() |
| 5.11 | Smooth convex projection | rac_projection_smooth_convex() |
| 5.12 | Dynamic normalization | rac_normalizer_update/step() |
| 5.13 | Hysteresis switching logic | rac_switched_select() |
| 5.14 | Bayesian model update | rac_switched_bayesian_update() |
| 5.15 | Soft blending | rac_switched_soft_blend() |
| 5.16 | Bursting detection | rac_bursting_detect() |
| 5.17 | PE detection (covariance eigenvalue) | rac_pe_update() |
| 5.18 | State-space controllability test | rac_statespace_is_controllable() |

## L6: Canonical Problems — Complete

| ID | Problem | Example |
|----|---------|---------|
| 6.1 | Rohrs Counterexample | Unmodeled high-freq dynamics destabilize MRAC |
| 6.2 | Bursting phenomenon | Periodic instability due to lack of PE |
| 6.3 | Parameter drift under noise | Random walk of estimates without robust modification |
| 6.4 | Chattering in switching control | Solved by hysteresis (Morse 1996) |
| 6.5 | Covariance blow-up/wind-up | Solved by bounded-gain forgetting |
| 6.6 | Reference tracking with uncertainties | Demo: example1_sigma_mod.c |

## L7: Applications — Complete (3 examples)

| ID | Application | File |
|----|-------------|------|
| 7.1 | Robust tracking with unmodeled dynamics | examples/example1_sigma_mod.c |
| 7.2 | Strategy comparison under identical conditions | examples/example2_comparison.c |
| 7.3 | Switched multiple-model adaptive control | examples/example3_switched.c |

## L8: Advanced Topics — Complete

| ID | Topic | Implementation |
|----|-------|---------------|
| 8.1 | Hysteresis switching (Morse 1996) | rac_switched_select() - hysteresis logic |
| 8.2 | Dwell-time switching (Narendra 1997) | rac_switched.c - dwell time enforcement |
| 8.3 | Bayesian multiple-model fusion | rac_switched_bayesian_update() |
| 8.4 | L1 adaptive control (preliminary) | Adaptation law type RAC_LAW_L1_ADAPTIVE defined |
| 8.5 | Composite adaptation | rac_composite_sigma_e_modification() |

## L9: Research Frontiers — Partial

| ID | Topic | Status |
|----|-------|--------|
| 9.1 | Data-driven robust adaptive control | Documented, not implemented |
| 9.2 | Safe adaptive control with barrier functions | Documented, not implemented |
| 9.3 | Meta-learning for adaptation gain tuning | Documented, not implemented |
