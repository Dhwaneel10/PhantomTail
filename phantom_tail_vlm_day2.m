%% PHANTOM TAIL — DAY 2 (FINAL VERIFIED): TRIMMED MH 60 VLM + EXACT ZONES + VLM Cn_dy
clear; clc; close all;

%% 1. MASTER GEOMETRY & FLIGHT CONDITIONS
b      = 3.0;            % Wingspan [m]
cr     = 0.40;           % Root chord [m]
ct     = 0.20;           % Tip chord [m]
lambda = ct / cr;        % Taper ratio = 0.50
sweep  = 20.0;           % Quarter-chord sweep [deg]
xs     = 0.65;           % FishBAC morphing boundary (65% to 100% chord)
SM_tgt = 0.10;           % Static margin = 10% MAC

S        = 0.5*(cr + ct)*b;
AR       = b^2 / S;
MAC      = (2/3)*cr*(1 + lambda + lambda^2)/(1 + lambda);
sweep_LE = atand((0.5*b*tand(sweep) + 0.25*(cr - ct)) / (0.5*b));

rho    = 1.225;
mu_air = 1.7894e-5;
mass   = 6.5;
g      = 9.81;

V_cr   = 16.0;  q_cr   = 0.5*rho*V_cr^2;    CL_cr  = (mass*g) / (q_cr * S);
V_dash = 25.0;  q_dash = 0.5*rho*V_dash^2;  nz_max = 3.5;
CL_35g = (nz_max * mass * g) / (q_dash * S);

Re_cr   = rho * V_cr   * [cr, MAC, ct] / mu_air;
Re_dash = rho * V_dash * [cr, MAC, ct] / mu_air;

Ns        = 64;
xc_edge   = [0.00, 0.20, 0.42, xs, 0.77, 0.89, 1.00];
M_harm    = 15;
eta_knots = [0.00, 0.25, 0.48, 0.707, 0.88, 1.00];

%% 2. SOLVE BASELINE TRIMMED VLM MODEL
vlm  = build_vlm(Ns, xc_edge, b, cr, ct, sweep, xs, SM_tgt, MAC, S, rho, V_cr, q_cr, eta_knots);
x_NP = vlm.x_NP;  x_cg = vlm.x_cg;

L_cr_req     = q_cr * S * CL_cr;
Gam_ell_tgt  = sin(vlm.theta_m);    Gam_ell_tgt  = Gam_ell_tgt  * (L_cr_req / (rho * V_cr * sum(Gam_ell_tgt  .* vlm.dy)));
Gam_bell_tgt = sin(vlm.theta_m).^3; Gam_bell_tgt = Gam_bell_tgt * (L_cr_req / (rho * V_cr * sum(Gam_bell_tgt .* vlm.dy)));

x_ell_cr  = solve_kkt(vlm.S_gam, vlm.Gam0_s, Gam_ell_tgt,  vlm.R_mat, vlm.cL_vec, vlm.cM_vec, CL_cr - vlm.CL_0, -vlm.Cm_0);
x_bell_cr = solve_kkt(vlm.S_gam, vlm.Gam0_s, Gam_bell_tgt, vlm.R_mat, vlm.cL_vec, vlm.cM_vec, CL_cr - vlm.CL_0, -vlm.Cm_0);

z0_p = zeros(vlm.N, 1); z0_s = zeros(vlm.Ns, 1);
res_ell  = eval_case(x_ell_cr,  0, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
res_bell = eval_case(x_bell_cr, 0, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);

A1_ideal    = CL_cr / (pi * AR);
wT_bell_ana = -2 * V_cr * A1_ideal * (4*sin(vlm.theta_m).^2 - 2);
res_bell_27 = eval_case(x_bell_cr, 0, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, 27, rho, S, b, AR, MAC);
e_harm_diff = 100 * abs(res_bell.e - res_bell_27.e) / res_bell_27.e;

%% 3. MODE 3: TAILLESS TURN SWEEP & VLM-DERIVED ROLL-CANCELLED YAW MORPH (Cn_dy)
d_sweep = 1:1:10;
Cn_ell_inv  = zeros(size(d_sweep)); Cn_ell_tot  = zeros(size(d_sweep));
Cn_bell_inv = zeros(size(d_sweep)); Cn_bell_tot = zeros(size(d_sweep));

for j = 1:length(d_sweep)
    da = deg2rad(d_sweep(j));
    rE = eval_case(x_ell_cr,  da, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
    rB = eval_case(x_bell_cr, da, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
    Cn_ell_inv(j)  = rE.Cn_inv;  Cn_ell_tot(j)  = rE.Cn_tot;
    Cn_bell_inv(j) = rB.Cn_inv;  Cn_bell_tot(j) = rB.Cn_tot;
end

% Derive roll-cancelled (Cl_dy = 0) differential Zone-2/Zone-3 yaw morphing directly from VLM:
%   Right wing Zone 2 (inboard downwash) TE down (+1) + Right wing Zone 3 (outboard upwash) TE up (-r23)
%   -> Rolling moments cancel to exact zero while induced + viscous drag yaw adds constructively!
dy_test = deg2rad(4.0);
z2_p = sign(vlm.y_p) .* double(vlm.eta_p >= 0.45 & vlm.eta_p < 0.707);
z2_s = sign(vlm.yM)  .* double(vlm.eta_s >= 0.45 & vlm.eta_s < 0.707);
z3_p = -sign(vlm.y_p) .* max(0, (vlm.eta_p - 0.707) / (1.0 - 0.707));
z3_s = -sign(vlm.yM)  .* max(0, (vlm.eta_s - 0.707) / (1.0 - 0.707));

r_z2 = eval_case(x_bell_cr, 0, dy_test, z2_p, z2_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
r_z3 = eval_case(x_bell_cr, 0, dy_test, z3_p, z3_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
r_cancel = -r_z2.Cl_roll / r_z3.Cl_roll;   % Exact roll-cancellation ratio (Z3 / Z2)
norm_dy  = max(1.0, abs(r_cancel));        % Normalize so max deflection across Z2/Z3 = delta_y
zyaw_p   = (z2_p + r_cancel * z3_p) / norm_dy;
zyaw_s   = (z2_s + r_cancel * z3_s) / norm_dy;

rB_dy = eval_case(x_bell_cr, 0, dy_test, zyaw_p, zyaw_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
rB_dy_10 = eval_case(x_bell_cr, 0, deg2rad(10.0), zyaw_p, zyaw_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);

%% 4. EXTRACT LATERAL & LONGITUDINAL DERIVATIVES FOR SIMULINK
da_test = deg2rad(4.0);
phat_t  = 0.05;
qhat_t  = 0.02;
d_alp_t = deg2rad(1.0);

rE_da = eval_case(x_ell_cr,  da_test, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
rB_da = eval_case(x_bell_cr, da_test, 0, z0_p, z0_s, 0, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
rE_p  = eval_case(x_ell_cr,  0, 0, z0_p, z0_s, phat_t, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);
rB_p  = eval_case(x_bell_cr, 0, 0, z0_p, z0_s, phat_t, 0, V_cr, q_cr, vlm, M_harm, rho, S, b, AR, MAC);

aero.ell.Cl_da  = rE_da.Cl_roll / da_test;   aero.bell.Cl_da     = rB_da.Cl_roll / da_test;
aero.ell.Cn_da  = rE_da.Cn_tot  / da_test;   aero.bell.Cn_da     = rB_da.Cn_tot  / da_test;
aero.ell.Cn_da_inv = rE_da.Cn_inv / da_test; aero.bell.Cn_da_inv = rB_da.Cn_inv  / da_test;
aero.ell.Cl_p   = rE_p.Cl_roll  / phat_t;    aero.bell.Cl_p      = rB_p.Cl_roll  / phat_t;
aero.ell.Cn_p   = rE_p.Cn_tot   / phat_t;    aero.bell.Cn_p      = rB_p.Cn_tot   / phat_t;

% VLM-derived pure-yaw morphing derivatives (zero hardcoding!)
aero.bell.Cl_dy     = rB_dy.Cl_roll / dy_test;
aero.bell.Cn_dy     = rB_dy.Cn_tot  / dy_test;
aero.bell.Cn_dy_inv = rB_dy.Cn_inv  / dy_test;
aero.bell.Cn_dy_10  = rB_dy_10.Cn_tot / deg2rad(10.0);
aero.bell.r_cancel  = r_cancel;

%% 5. +3.5g DASH STRUCTURAL SIZING & COUPLED 2-DOF GLA DERIVATIVES
Gam_ell_35g  = Gam_ell_tgt  * (CL_35g / CL_cr);
Gam_bell_35g = Gam_bell_tgt * (CL_35g / CL_cr);
x_ell_35g    = solve_kkt(vlm.S_gam, vlm.Gam0_s, Gam_ell_35g,  vlm.R_mat, vlm.cL_vec, vlm.cM_vec, CL_35g - vlm.CL_0, -vlm.Cm_0);
x_bell_35g   = solve_kkt(vlm.S_gam, vlm.Gam0_s, Gam_bell_35g, vlm.R_mat, vlm.cL_vec, vlm.cM_vec, CL_35g - vlm.CL_0, -vlm.Cm_0);

res_ell_35g  = eval_case(x_ell_35g,  0, 0, z0_p, z0_s, 0, 0, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);
res_bell_35g = eval_case(x_bell_35g, 0, 0, z0_p, z0_s, 0, 0, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);

CL_1g_dash   = (mass * g) / (q_dash * S);
Gam_ell_1gd  = Gam_ell_tgt * (CL_1g_dash / CL_cr);
x_ell_1gd    = solve_kkt(vlm.S_gam, vlm.Gam0_s, Gam_ell_1gd, vlm.R_mat, vlm.cL_vec, vlm.cM_vec, CL_1g_dash - vlm.CL_0, -vlm.Cm_0);
rD_0         = eval_case(x_ell_1gd, 0, 0, z0_p, z0_s, 0, 0, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);

x_da_p = x_ell_1gd; x_da_p(1) = x_da_p(1) + d_alp_t;
rD_a   = eval_case(x_da_p,    0, 0, z0_p, z0_s, 0, 0,      V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);
rD_q   = eval_case(x_ell_1gd, 0, 0, z0_p, z0_s, 0, qhat_t, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);

% Optimal Pitch-Neutral GLA Morphing Mode (directly minimizes M_root subject to dCm = 0)
n_k    = length(eta_knots);
mR_cam = zeros(1, n_k);  cM_cam = zeros(1, n_k);
for j = 1:n_k
    x_u = x_ell_1gd; x_u(1 + j) = x_u(1 + j) + deg2rad(1.0);
    r_u = eval_case(x_u, 0, 0, z0_p, z0_s, 0, 0, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);
    mR_cam(j) = (r_u.M_root - rD_0.M_root) / deg2rad(1.0);
    cM_cam(j) = (r_u.Cm_cg  - rD_0.Cm_cg)  / deg2rad(1.0);
end
D2_gla    = diff(eye(n_k), 2);
R_gla     = eye(n_k) + 2.0*(D2_gla' * D2_gla);
sol_gla   = [R_gla, cM_cam'; cM_cam, 0] \ [-mR_cam'; 0];
d_gla_vec = sol_gla(1:n_k);
d_gla_vec = d_gla_vec * (deg2rad(10.0) / max(abs(d_gla_vec)));
x_gam_gla = x_ell_1gd; x_gam_gla(2:end) = x_gam_gla(2:end) + d_gla_vec;
rD_gam_gla = eval_case(x_gam_gla, 0, 0, z0_p, z0_s, 0, 0, V_dash, q_dash, vlm, M_harm, rho, S, b, AR, MAC);

aero.CL_cr   = CL_cr;   aero.V_cr = V_cr;     aero.V_dash = V_dash;
aero.S       = S;       aero.b = b;           aero.MAC = MAC;
aero.mass    = mass;    aero.x_NP = x_NP;     aero.x_cg = x_cg;
aero.Re_cr   = Re_cr;   aero.Re_dash = Re_dash;
aero.M_1g_ell = rD_0.M_root;

aero.lon.CL_a    = (rD_a.CL     - rD_0.CL)     / d_alp_t;
aero.lon.Cm_a    = (rD_a.Cm_cg  - rD_0.Cm_cg)  / d_alp_t;
aero.lon.Mroot_a = (rD_a.M_root - rD_0.M_root) / d_alp_t;
aero.lon.CL_q    = (rD_q.CL     - rD_0.CL)     / qhat_t;
aero.lon.Cm_q    = (rD_q.Cm_cg  - rD_0.Cm_cg)  / qhat_t;
aero.lon.Mroot_q = (rD_q.M_root - rD_0.M_root) / qhat_t; % Per nondim qhat = q*MAC/(2*V_dash)
aero.lon.Mroot_q_SI = aero.lon.Mroot_q * (MAC / (2*V_dash)); % Physical SI [N.m/(rad/s)]

aero.gla_trim.CL_gam      = rD_gam_gla.CL     - rD_0.CL;
aero.gla_trim.Cm_gam      = rD_gam_gla.Cm_cg  - rD_0.Cm_cg;
aero.gla_trim.Mroot_gam   = rD_gam_gla.M_root - rD_0.M_root;
aero.gla_trim.d_knots_deg = rad2deg(d_gla_vec);
aero.gla_trim.max_def_deg = max(abs(rad2deg(d_gla_vec)));

save('phantom_tail_aero.mat', 'aero');

%% 6. EXACT SPLIT-STRIP 3-ZONE INTEGRALS (ZERO BINNING ERROR) & CSV EXPORT
idxR  = find(vlm.yM > 0);
etaL  = 2 * vlm.yL(idxR) / b;
etaR  = 2 * vlm.yR(idxR) / b;
z_edges = [0.00, 0.45, 0.71, 1.00];
F_z_ell = zeros(1,3); F_z_bell = zeros(1,3);
for z = 1:3
    ov   = max(0, min(etaR, z_edges(z+1)) - max(etaL, z_edges(z)));
    frac = ov ./ (etaR - etaL);
    F_z_ell(z)  = sum(res_ell_35g.L_prime(idxR)  .* vlm.dy(idxR) .* frac);
    F_z_bell(z) = sum(res_bell_35g.L_prime(idxR) .* vlm.dy(idxR) .* frac);
end

% Area centroids of trapezoidal zones [0-0.45, 0.45-0.71, 0.71-1.00]
y_cent = [0.3230, 0.8639, 1.2733];
M_3z_ell  = sum(F_z_ell  .* y_cent);
M_3z_bell = sum(F_z_bell .* y_cent);

d_ell_s  = rad2deg(vlm.Phi_strip(idxR, :) * x_ell_35g(2:end));
d_bell_s = rad2deg(vlm.Phi_strip(idxR, :) * x_bell_35g(2:end));
V_ell_y  = flipud(cumsum(flipud(res_ell_35g.L_prime(idxR)  .* vlm.dy(idxR))));
V_bell_y = flipud(cumsum(flipud(res_bell_35g.L_prime(idxR) .* vlm.dy(idxR))));
M_ell_y  = zeros(size(idxR)); M_bell_y = zeros(size(idxR));
for k = 1:length(idxR)
    M_ell_y(k)  = sum((vlm.yM(idxR(k:end)) - vlm.yM(idxR(k))) .* res_ell_35g.L_prime(idxR(k:end))  .* vlm.dy(idxR(k:end)));
    M_bell_y(k) = sum((vlm.yM(idxR(k:end)) - vlm.yM(idxR(k))) .* res_bell_35g.L_prime(idxR(k:end)) .* vlm.dy(idxR(k:end)));
end

T_loads = table(vlm.yM(idxR), vlm.eta_s(idxR), vlm.c_strip(idxR), vlm.xle_s(idxR), ...
    res_ell_35g.L_prime(idxR), res_bell_35g.L_prime(idxR), ...
    V_ell_y, V_bell_y, M_ell_y, M_bell_y, d_ell_s, d_bell_s, ...
    'VariableNames', {'y_m','eta','chord_m','xle_m','Lprime_ell_Nm','Lprime_bell_Nm', ...
    'Shear_ell_N','Shear_bell_N','BM_ell_Nm','BM_bell_Nm','delta_ell_deg','delta_bell_deg'});
writetable(T_loads, 'phantom_tail_loads_3p5g.csv');

%% 7. PRINT VERIFIED REPORT
M_drop_35g = 100 * (1 - res_bell_35g.M_root / res_ell_35g.M_root);
fprintf('================ PHANTOM TAIL — DAY 2 (FINAL VERIFIED) ================\n');
fprintf('EXACT SPLIT-STRIP 3-ZONE +3.5g LOADS (Sum = %.2f N):\n', sum(F_z_ell));
fprintf('  Elliptical [Z1, Z2, Z3] = [%.2f, %.2f, %.2f] N  -> 3-Zone M_root = %.2f N.m (VLM %.2f)\n', ...
        F_z_ell, M_3z_ell, res_ell_35g.M_root);
fprintf('  Bell       [Z1, Z2, Z3] = [%.2f, %.2f, %.2f] N  -> 3-Zone M_root = %.2f N.m (VLM %.2f, -%.2f%%)\n', ...
        F_z_bell, M_3z_bell, res_bell_35g.M_root, 100*(1 - M_3z_bell/M_3z_ell));
fprintf('-----------------------------------------------------------------------\n');
fprintf('VLM-DERIVED ROLL-CANCELLED YAW MORPH CHANNEL (Zone-2 Downwash + Zone-3 Upwash):\n');
fprintf('  Roll-cancel ratio Z3/Z2 = %.3f | Verified Cl_dy = %+.6f /rad\n', r_cancel, aero.bell.Cl_dy);
fprintf('  At dy = 4 deg : Cn_dy = %+.5f /rad (Inviscid %+.5f /rad)\n', aero.bell.Cn_dy, aero.bell.Cn_dy_inv);
fprintf('  At dy = 10 deg: Cn_dy = %+.5f /rad (Nonlinear viscous boost at large deflection)\n', aero.bell.Cn_dy_10);
fprintf('-----------------------------------------------------------------------\n');
fprintf('PHYSICAL UNITS CHECK: Mroot_q = %+.2f N.m (per qhat) = %+.3f N.m/(rad/s)\n', ...
        aero.lon.Mroot_q, aero.lon.Mroot_q_SI);
fprintf('Saved: phantom_tail_aero.mat & phantom_tail_loads_3p5g.csv\n');
fprintf('=======================================================================\n');

%% ==================== LOCAL FUNCTIONS ====================
function vlm = build_vlm(Ns, xc_edge, b, cr, ct, sweep, xs, SM_tgt, MAC, S, rho, V_cr, q_cr, eta_knots)
    Nc = length(xc_edge) - 1;  N = Ns * Nc;
    theta_e = linspace(pi, 0, Ns+1)';
    theta_m = 0.5*(theta_e(1:end-1) + theta_e(2:end));
    y_edge  = (b/2) * cos(theta_e);
    yL = y_edge(1:end-1); yR = y_edge(2:end);
    yM = (b/2) * cos(theta_m); dy = yR - yL; eta_s = abs(2*yM / b);

    chord_fn = @(y) cr + (ct - cr) .* (2*abs(y)/b);
    xle_fn   = @(y) 0.25*cr + abs(y)*tand(sweep) - 0.25*chord_fn(y);
    c_strip  = chord_fn(yM);  xle_s = xle_fn(yM);

    A_pt = zeros(N,3); B_pt = zeros(N,3); P_pt = zeros(N,3);
    xc_c = zeros(N,1); eta_p = zeros(N,1); y_p = zeros(N,1);
    dy_p = zeros(N,1); xv_p  = zeros(N,1); xp_p = zeros(N,1);
    x_hinge_p = zeros(N,1); is_aft = false(N,1);

    idx = 0;
    for k = 1:Ns
        cL = chord_fn(yL(k)); xL = xle_fn(yL(k));
        cR = chord_fn(yR(k)); xR = xle_fn(yR(k));
        cM = c_strip(k);      xM = xle_s(k);
        for m = 1:Nc
            idx = idx + 1;
            dxc  = xc_edge(m+1) - xc_edge(m);
            xc_v = xc_edge(m) + 0.25*dxc;
            xc_p = xc_edge(m) + 0.75*dxc;
            A_pt(idx,:) = [xL + xc_v*cL, yL(k), 0];
            B_pt(idx,:) = [xR + xc_v*cR, yR(k), 0];
            P_pt(idx,:) = [xM + xc_p*cM, yM(k), 0];
            xc_c(idx)   = xc_p;  eta_p(idx) = eta_s(k);
            y_p(idx)    = yM(k); dy_p(idx)  = dy(k);
            xv_p(idx)   = 0.5*(A_pt(idx,1) + B_pt(idx,1));
            xp_p(idx)   = P_pt(idx,1);
            x_hinge_p(idx) = xM + xs*cM;
            is_aft(idx) = (xc_edge(m) >= xs - 1e-6);
        end
    end

    AIC = zeros(N, N);
    for i = 1:N
        V_ind    = horseshoe_vel(P_pt(i,:), A_pt, B_pt);
        AIC(i,:) = V_ind(:,3)';
    end
    [L_lu, U_lu, P_lu] = lu(AIC);
    solve_vlm = @(rhs) U_lu \ (L_lu \ (P_lu * rhs));

    a_mh = 0.132; b_mh = -0.030;
    dzdx_mh60    = a_mh + 2*(b_mh - 2*a_mh)*xc_c + 3*(a_mh - b_mh)*(xc_c.^2);
    fishbac_gain = 2.0 * max(0, (xc_c - xs) / (1 - xs));

    Gam_unit_a = solve_vlm(-V_cr * ones(N,1));
    dL_unit_a  = rho * V_cr * Gam_unit_a .* dy_p;
    x_NP       = sum(xv_p .* dL_unit_a) / sum(dL_unit_a);
    x_cg       = x_NP - SM_tgt * MAC;

    n_k = length(eta_knots);
    eta_full  = [-fliplr(eta_knots(2:end)), eta_knots];
    Phi_sym   = zeros(N, n_k); Phi_strip = zeros(Ns, n_k);
    y_norm_p  = 2 * y_p / b;   y_norm_s  = 2 * yM / b;
    for j = 1:n_k
        vals = zeros(size(eta_full));
        if j == 1, vals(eta_full == 0) = 1;
        else,      vals(abs(abs(eta_full) - eta_knots(j)) < 1e-9) = 1; end
        Phi_sym(:, j)   = interp1(eta_full, vals, y_norm_p, 'spline');
        Phi_strip(:, j) = interp1(eta_full, vals, y_norm_s, 'spline');
    end

    Gam_0  = solve_vlm(-V_cr * (-dzdx_mh60));
    Gam0_s = sum(reshape(Gam_0, Nc, Ns), 1)';
    CL_0   = sum(rho * V_cr * Gam_0 .* dy_p) / (q_cr * S);
    Cm_0   = sum((x_cg - xv_p) .* (rho * V_cr * Gam_0 .* dy_p)) / (q_cr * S * MAC);

    S_gam  = zeros(Ns, 1 + n_k); cL_vec = zeros(1, 1 + n_k); cM_vec = zeros(1, 1 + n_k);
    for p = 1:(1 + n_k)
        if p == 1, slope_p = ones(N, 1);
        else,      slope_p = fishbac_gain .* Phi_sym(:, p-1); end
        Gp = solve_vlm(-V_cr * slope_p);
        dLp = rho * V_cr * Gp .* dy_p;
        S_gam(:,p) = sum(reshape(Gp, Nc, Ns), 1)';
        cL_vec(p)  = sum(dLp) / (q_cr * S);
        cM_vec(p)  = sum((x_cg - xv_p) .* dLp) / (q_cr * S * MAC);
    end

    reg_scale = 0.0015 * mean(diag(S_gam(:,2:end)' * S_gam(:,2:end)));
    D2        = diff(eye(n_k), 2);
    R_mat     = blkdiag(0, reg_scale * (0.05*eye(n_k) + D2'*D2));

    vlm.Ns = Ns; vlm.Nc = Nc; vlm.N = N;
    vlm.theta_m = theta_m; vlm.yL = yL; vlm.yR = yR; vlm.yM = yM; vlm.dy = dy; vlm.eta_s = eta_s;
    vlm.c_strip = c_strip; vlm.xle_s = xle_s;
    vlm.y_p = y_p; vlm.eta_p = eta_p; vlm.dy_p = dy_p;
    vlm.xv_p = xv_p; vlm.xp_p = xp_p; vlm.x_hinge_p = x_hinge_p; vlm.is_aft = is_aft;
    vlm.solve_vlm = solve_vlm; vlm.dzdx_mh60 = dzdx_mh60; vlm.fishbac_gain = fishbac_gain;
    vlm.x_NP = x_NP; vlm.x_cg = x_cg; vlm.Phi_sym = Phi_sym; vlm.Phi_strip = Phi_strip;
    vlm.Gam0_s = Gam0_s; vlm.CL_0 = CL_0; vlm.Cm_0 = Cm_0;
    vlm.S_gam = S_gam; vlm.cL_vec = cL_vec; vlm.cM_vec = cM_vec; vlm.R_mat = R_mat;
end

function x = solve_kkt(S, Gam0, Gam_tgt, R, cL, cM, dCL, dCm)
    H = S' * S + R; g = S' * (Gam_tgt - Gam0); C = [cL; cM]; d = [dCL; dCm];
    sol = [H, C'; C, zeros(2,2)] \ [g; d];
    x   = sol(1:size(S,2));
end

function out = eval_case(x_sym, delta_roll_rad, delta_yaw_rad, zyaw_p, zyaw_s, p_hat, q_hat, ...
                         Vinf, q, vlm, M_harm, rho, S, b, AR, MAC)
    alpha     = x_sym(1);
    delta_sym = vlm.Phi_sym * x_sym(2:end);
    z3_shape  = max(0, (vlm.eta_p - 0.707) / (1.0 - 0.707));
    delta_ant = -sign(vlm.y_p) .* z3_shape * delta_roll_rad + zyaw_p * delta_yaw_rad;
    d_alpha_p = p_hat * (2 * vlm.y_p / b);
    d_alpha_q = q_hat * (2 * (vlm.xp_p - vlm.x_cg) / MAC);

    eff_slope = alpha - vlm.dzdx_mh60 + d_alpha_p + d_alpha_q + vlm.fishbac_gain .* (delta_sym + delta_ant);
    Gamma     = vlm.solve_vlm(-Vinf * eff_slope);

    dL_panel  = rho * Vinf * Gamma .* vlm.dy_p;
    Gam_strip = sum(reshape(Gamma, vlm.Nc, vlm.Ns), 1)';
    L_prime   = rho * Vinf * Gam_strip;
    CL        = sum(dL_panel) / (q * S);
    Cm_cg     = sum((vlm.x_cg - vlm.xv_p) .* dL_panel) / (q * S * MAC);

    n_vec    = 1:M_harm;
    SinMat   = sin(vlm.theta_m * n_vec);
    A_n      = (1 / (b * Vinf * vlm.Ns)) * (SinMat' * Gam_strip);
    wT       = -2 * Vinf * (SinMat * (n_vec' .* A_n)) ./ sin(vlm.theta_m);
    Di_prime = -0.5 * rho * Gam_strip .* wT;
    CDi      = pi * AR * sum(n_vec' .* (A_n.^2));
    e_osw    = CL^2 / (pi * AR * CDi);

    cl_local = L_prime ./ (q * vlm.c_strip);
    d_strip  = vlm.Phi_strip * x_sym(2:end) ...
             - sign(vlm.yM) .* max(0, (vlm.eta_s - 0.707)/(1.0 - 0.707)) * delta_roll_rad ...
             + zyaw_s * delta_yaw_rad;
    D_visc   = q * vlm.c_strip .* (0.0115 + 0.008*(cl_local - 0.35).^2 + 0.035*(d_strip.^2));
    D_kin    = -(p_hat * (2 * vlm.yM / b)) .* L_prime;
    D_tot    = Di_prime + D_visc + D_kin;
    CD_tot   = sum(D_tot .* vlm.dy) / (q * S);

    idxR     = vlm.yM > 0;
    out.CL = CL; out.Cm_cg = Cm_cg; out.CDi = CDi; out.CD_tot = CD_tot;
    out.e = e_osw; out.M_root = sum(vlm.yM(idxR) .* L_prime(idxR) .* vlm.dy(idxR));
    out.L_prime = L_prime; out.wT = wT;
    out.Cl_roll = -sum(vlm.yM .* L_prime .* vlm.dy) / (q * S * b);
    out.Cn_inv  =  sum(vlm.yM .* (Di_prime + D_kin) .* vlm.dy) / (q * S * b);
    out.Cn_tot  =  sum(vlm.yM .* D_tot .* vlm.dy) / (q * S * b);
end

function V = horseshoe_vel(P, A, B)
    eps_c = 1e-10;
    r1 = P - A; r2 = P - B; r0 = B - A;
    n1 = sqrt(sum(r1.^2, 2)) + eps_c; n2 = sqrt(sum(r2.^2, 2)) + eps_c;
    cr = cross(r1, r2, 2); cr2 = sum(cr.^2, 2) + eps_c;
    V_bound = (1/(4*pi)) * (cr ./ cr2) .* sum(r0 .* (r1./n1 - r2./n2), 2);
    u = repmat([1, 0, 0], size(A,1), 1);
    crB = cross(u, r2, 2); V_trR =  (1/(4*pi)) * (crB ./ (sum(crB.^2,2)+eps_c)) .* (1 + r2(:,1)./n2);
    crA = cross(u, r1, 2); V_trL = -(1/(4*pi)) * (crA ./ (sum(crA.^2,2)+eps_c)) .* (1 + r1(:,1)./n1);
    V = V_bound + V_trR + V_trL;
end