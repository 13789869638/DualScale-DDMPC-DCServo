function dob = offset_free_dob_update(dob, xm_k, u_k, xm_next, cfg)
% OFFSET_FREE_DOB_UPDATE Standard discrete-time disturbance-observer-based
% offset-free target recalculation (Pannocchia & Rawlings, 2003) for the
% nominal DC servomotor model (A0, B0, d0).
%
% Estimates a lumped additive state disturbance delta_hat capturing
% unmodeled parameter drift and external load torque variations, then
% solves the 4x4 steady-state target system for the offset-free equilibrium
% (xe_hat, ue_hat) keeping the nominal (A0, B0, P0) fixed.

    % One-step innovation against augmented nominal prediction
    x_pred = cfg.A0 * xm_k + cfg.B0 * u_k + cfg.d0 + dob.delta_hat;
    innov  = xm_next - x_pred;

    % Luenberger disturbance observer update
    dob.delta_hat = dob.delta_hat + cfg.dob_gain * innov;
    dob.d_hat     = cfg.d0 + dob.delta_hat;

    % Solve 4x4 steady-state target equation:
    %   (I - A0)*xe - B0*ue = d0 + delta_hat,   [1 0 0]*xe = theta_ref
    rhs = [dob.d_hat; cfg.theta_ref];
    sol = cfg.M_target \ rhs;

    % Clamp target equilibrium to admissible physical box for safety
    dob.xe_hat = min(max(sol(1:3), cfg.x_tilde_min), cfg.x_tilde_max);
    dob.ue_hat = min(max(sol(4),   cfg.u_tilde_min), cfg.u_tilde_max);
end
