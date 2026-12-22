function cfg = motor_params()
% MOTOR_PARAMS Centralized configuration for the constrained DC servomotor
% benchmark, LPV uncertainty box, ZOH polytopic approximation error bound,
% shared MPC weights, and unified conditional-forgetting projected RLS.

    %% 1. Nominal Physical Parameters (Industrial 16V / 6A PM DC Servomotor)
    cfg.J_m = 0.012;     % Nominal rotor + load inertia (kg*m^2)
    cfg.B_m = 0.08;      % Viscous friction coefficient (N*m*s/rad)
    cfg.K_t = 0.80;      % Torque constant (N*m/A)
    cfg.K_b = 0.80;      % Back-EMF constant (V*s/rad)
    cfg.R_a = 1.60;      % Nominal armature resistance (Ohm)
    cfg.L_a = 0.024;     % Armature inductance (H)
    cfg.T_s = 0.01;      % Sampling interval (10 ms)

    %% 2. Reference Command and Nominal Load Torque
    cfg.theta_ref = 0.80; % Target angular position (rad)
    cfg.T_L0      = 0.40; % Nominal constant load torque (N*m)

    %% 3. Hard Physical Constraints (Physical Coordinates)
    % State: x_tilde = [theta (rad); omega (rad/s); i_a (A)]
    cfg.x_tilde_max = [ 1.05;  5.5;  6.0];
    cfg.x_tilde_min = [-0.15; -5.5; -6.0];
    cfg.u_tilde_max =  16.0;  % Actuator voltage saturation limit (V)
    cfg.u_tilde_min = -16.0;

    cfg.Hx_phys = [ eye(3); -eye(3)];
    cfg.hx_phys = [ cfg.x_tilde_max; -cfg.x_tilde_min];

    %% 4. Parametric Uncertainty Box Theta_phys & ZOH Approximation Error
    cfg.Ra_bounds = [0.85 * cfg.R_a, 1.50 * cfg.R_a];   % [1.36, 2.40] Ohm
    cfg.J_bounds  = [0.80 * cfg.J_m, 1.40 * cfg.J_m];   % [0.0096, 0.0168] kg*m^2
    cfg.TL_bounds = [0.00, 0.80];                       % [0.00, 0.80] N*m

    % Componentwise ZOH polytopic approximation error overbound w_bar_err
    % (verified in verify_lpv_residual.m to include >20% margin over exact grid max)
    cfg.w_err = [1.1e-4; 0.021; 0.030];

    %% 5. Shared Stage Cost Weights (IDENTICAL Across All Controllers)
    cfg.Q = diag([180.0, 2.6, 0.85]);
    cfg.R = 0.04;

    %% 6. MPC Horizons and Hewer Riccati Iteration
    cfg.N_short   = 2;     % Proposed short prediction horizon
    cfg.N_long    = 15;    % Long-horizon benchmark
    cfg.n_pi      = 4;     % Hewer discrete Riccati iterations

    %% 7. Unified Event-Triggered Conditional-Forgetting Projected RLS Parameters
    cfg.lam_rls      = 0.88;                 % Nominal forgetting factor (both loops)
    cfg.P_rls_e0     = 280.0;                % Initial electrical RLS covariance
    cfg.P_rls_m0     = diag([850.0, 850.0]); % Initial mechanical RLS covariance
    cfg.cov_cap_e    = 800.0;                % Conditional-forgetting ceiling (electrical)
    cfg.cov_cap_m    = 5000.0;               % Conditional-forgetting trace ceiling (mechanical)
    cfg.ema_beta     = 0.50;                 % EMA smoothing factor for residual monitor
    cfg.delta_trig   = 0.045;                % Event-trigger activation threshold
    cfg.delta_lock   = 0.45 * cfg.delta_trig;% Hysteresis lock-in residual threshold
    cfg.eps_param    = 1.5e-3;               % Relative parameter convergence tolerance
    cfg.settle_steps = 3;                    % Consecutive converged steps to lock Flag=1

    %% 8. Scenario 1: Step Tracking + Abrupt Drift & Load Jump
    cfg.N_sim_s1     = 120;         % 1.20 s total simulation
    cfg.k_drift_s1   = 45;          % Drift occurs at t = 0.45 s (step 45, 0-indexed)
    cfg.Ra_drift_s1  = 1.45 * cfg.R_a;  % +45% armature resistance drift (2.32 Ohm)
    cfg.J_drift_s1   = 1.30 * cfg.J_m;  % +30% effective inertia shift (0.0156 kg*m^2)
    cfg.TL_drift_s1  = 0.70;            % External load torque jump (0.40 -> 0.70 N*m)
    cfg.x0_tilde     = [0.0; 0.0; 0.0]; % Initial physical state at rest

    %% 9. Scenario 2: Compound Stress Test (50-Trial Monte Carlo)
    cfg.N_sim_s2     = 160;         % 1.60 s total simulation
    cfg.n_mc_trials  = 50;          % Independent Monte Carlo trials
    cfg.noise_std    = [0.001; 0.015; 0.020]; % [rad; rad/s; A] sensor Gaussian std
    cfg.timing_reps  = 5;           % Repeated closed-loop runs for timing statistics

    %% 9b. Offset-Free DOB-MPC Baseline Gain (Pannocchia & Rawlings, 2003)
    cfg.dob_gain     = 0.25;        % Discrete disturbance observer gain L_d = 0.25*I_3

    %% 10. Precompute Nominal Discrete Model and 8 Extreme LPV Vertices
    [cfg.A0, cfg.B0, cfg.E0] = disc_servo_model(cfg.J_m, cfg.B_m, cfg.K_t, cfg.K_b, cfg.R_a, cfg.L_a, cfg.T_s);
    cfg.d0 = cfg.E0 * cfg.T_L0;
    [cfg.x_e0, cfg.u_e0] = compute_equilibrium(cfg.theta_ref, cfg.R_a, cfg.K_t, cfg.T_L0);
    cfg.M_target = [eye(3) - cfg.A0, -cfg.B0; 1.0, 0.0, 0.0, 0.0];

    % Build 8 extreme LPV vertex models covering Theta_phys
    vertices = cell(8, 1);
    idx = 1;
    for r_i = 1:2
        for j_i = 1:2
            [Av, Bv, Ev] = disc_servo_model(cfg.J_bounds(j_i), cfg.B_m, cfg.K_t, cfg.K_b, ...
                                            cfg.Ra_bounds(r_i), cfg.L_a, cfg.T_s);
            for t_i = 1:2
                v.A = Av;
                v.B = Bv;
                v.d = Ev * cfg.TL_bounds(t_i);
                vertices{idx} = v;
                idx = idx + 1;
            end
        end
    end
    cfg.vertices = vertices;

    %% 11. Unified Solver Options (Strictly Shared Across All Solvers)
    cfg.qp_opts = optimoptions('quadprog', ...
        'Algorithm', 'interior-point-convex', ...
        'Display', 'off', ...
        'OptimalityTolerance', 1e-9, ...
        'ConstraintTolerance', 1e-9);
    cfg.lp_opts = optimoptions('linprog', 'Display', 'off');
    cfg.nlp_opts = optimoptions('fmincon', ...
        'Algorithm', 'sqp', ...
        'Display', 'off', ...
        'SpecifyObjectiveGradient', true, ...
        'SpecifyConstraintGradient', true, ...
        'OptimalityTolerance', 1e-8, ...
        'ConstraintTolerance', 1e-8, ...
        'MaxIterations', 300);
end

function [x_e, u_e] = compute_equilibrium(theta_ref, Ra_val, Kt_val, TL_val)
    i_e = TL_val / Kt_val;
    x_e = [theta_ref; 0.0; i_e];
    u_e = Ra_val * i_e;
end
