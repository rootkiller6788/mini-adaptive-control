# Course Tree — mini-gain-scheduling

## Prerequisites
```
Linear Algebra (matrices, eigenvalues, SVD)
    ↓
Linear Systems Theory (state-space, controllability, observability)
    ↓
Classical Control (PID, root locus, frequency response)
    ↓
Modern Control (LQR, pole placement, observer design)
    ↓
┌──────────────────────────────────────────────┐
│         mini-gain-scheduling                  │
│  (this module — 14. mini-adaptive-control)    │
└──────────────────────────────────────────────┘
    ↓
Nonlinear Control (feedback linearization, backstepping)
    ↓
Robust Control (H-infinity, mu-synthesis)
    ↓
Adaptive Control (MRAC, self-tuning regulators)
```

## Within-Module Dependencies
```
matrix_utils.c (numerical linear algebra)
    ↓
┌───────────────┬──────────────────┬──────────────────┐
│ lpv_system.c  │ linearization.c  │ controller_design.c│
│ (LPV models)  │ (Jacobian, eq.)  │ (LQR, observer)    │
└───────┬───────┴────────┬─────────┴────────┬─────────┘
        ↓                ↓                  ↓
   gain_schedule.c (core scheduling pipeline)
        ↓
   stability.c (stability theorems)
        ↓
   scheduling_strategy.c (bumpless, hysteresis)
```

## External Dependencies
- None (self-contained C library, requires only math.h)
- Can be linked with any nonlinear plant simulation
- Compatible with embedded systems (no dynamic allocation)
