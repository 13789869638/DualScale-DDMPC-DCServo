# Dual-Scale Data-Driven Predictive Control for Actuator-Saturated Servomotors With Uncertain Parameters

This repository contains the complete, self-contained MATLAB simulation models and source code to reproduce all theoretical verifications, numerical tables (Tables I--III), and figures (Figs. 2--5) in the manuscript submitted to the *ASME Journal of Dynamic Systems, Measurement, and Control (J-DSMC)*.

## Highlights of the Reproducible Implementation
- **Zero Third-Party Dependencies**: Runs in standard **MATLAB (R2020b or newer)** using only the **Optimization Toolbox** (`linprog`, `quadprog`, `fmincon`). Neither MPT3 nor the Control System Toolbox is required.
- **Exact Theoretical-Code Alignment**:
  - Offline LP grid verification confirms that the ZOH polytopic approximation error bound $\bar{w}_{\mathrm{expm}}$ strictly overbounds the 8-vertex LPV polytopic discretization error across $\Theta_{\mathrm{phys}} \times \tilde{\mathbb{X}} \times \tilde{\mathbb{U}}$.
  - Exact maximal polyhedral LPV-RCI synthesis includes the exact Pontryagin tightening $h - |H|\bar{w}_{\mathrm{expm}}$ and verifies invariance at every extreme polytope vertex.
  - Online short-horizon QP enforces all-horizon multi-vertex safe input constraints $\tilde{u}_{i|k} \in \mathbb{U}_{\mathrm{safe}}(\tilde{x}_{i|k})$ ($i=0,\dots,N-1$), ensuring unconditional robust recursive feasibility and shifted-sequence invariance.
  - Slow-scale adaptation implements trapezoidal integration and covariance-bounded RLS with parameter projection in the $P_{m,k}^{-1}$-norm onto the convex parameter trapezoid $\mathcal{P}_{\mathrm{mech}}$, coupled with discrete Kleinman--Hewer policy iteration.
- **Strictly Fair Controller Comparison**: All benchmark controllers share identical physical motor dynamics, identical stage weights $(Q, R)$, identical hard physical constraints, and identical solver tolerances.

## Repository Structure
```text
DualScale_DDMPC_DCServo_JDSMC/
├── run_all.m                          % One-click master script reproducing all verifications, tables & figures
├── config/
│   └── motor_params.m                 % Nominal parameters, physical limits, LPV box, w_err, MPC & RLS settings
├── offline/
│   ├── disc_servo_model.m             % Exact ZOH discretization (A, B, E)
│   ├── verify_lpv_residual.m          % LP grid verification of worst-case ZOH polytopic approximation error bound
│   ├── compute_lpv_rci.m              % Exact 8-vertex LPV+w_err maximal RCI synthesis & vertex verification
│   ├── compute_lqr_ellipsoid.m        % Exact LQR invariant ellipsoid & minimal feasible horizon N_min search
│   ├── prune_poly_dual.m              % Exact dual-polarity convex-hull + LP redundancy removal
│   ├── poly_volume_vertices.m         % Exact 3D polytope vertex enumeration and volume computation
│   └── is_poly_subset.m               % Exact LP-based polytope containment check
├── online/
│   ├── safe_u0_interval.m             % Analytical 1-step LPV+w_err robust safe input interval [u_lo, u_hi]
│   ├── project_p_mech_metric.m        % Exact analytical P_m^{-1}-metric projection onto 2D trapezoid P_mech
│   ├── solve_dare_kleinman.m          % Certified Kleinman-Hewer policy iteration for DARE updates
│   ├── solve_mpc_qp.m                 % Strictly convex all-horizon safe QP construction & quadprog solver
│   ├── solve_ellipsoidal_mpc.m        % Exact QCQP formulation (fmincon) for conventional ellipsoidal MPC
│   └── adaptive_rls_update.m          % Event-triggered EMA monitor + conditional-forgetting metric-projected RLS
├── sim/
│   ├── run_nominal_drift_benchmark.m  % Scenario 1: Step tracking + abrupt drift/load jump + warm-started timing
│   └── run_noisy_mc_stress.m          % Scenario 2: 10-trial Monte Carlo noisy compound stress test
├── utils/
│   └── plot_all_figures.m             % Publication-quality plotting and export (Figs. 2-5)
└── results/                           % Generated .pdf/.png figures and reproducibility_summary.mat
```

## Quick Start
1. Open MATLAB (tested on MATLAB R2023a with Optimization Toolbox).
2. Set the current working directory to `DualScale_DDMPC_DCServo_JDSMC/`.
3. Execute:
   ```matlab
   run_all
   ```
4. Console verification summaries and Tables I--II are printed directly in the Command Window, and all figures plus `results/reproducibility_summary.mat` are exported into `results/`.
