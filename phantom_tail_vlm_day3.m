%% PHANTOM TAIL — DAY 3 (PATH B FINAL): PI LATERAL FBW & COUPLED 2-DOF BIDIRECTIONAL GLA
clear; clc; close all;

%% 1. LOAD DAY 2 VLM DERIVATIVES & DEFINE UAV INERTIAS
load('phantom_tail_aero.mat', 'aero');

rho  = 1.225;
g    = 9.81;
m    = aero.mass;        % 6.5 kg
S    = aero.S;           % 0.90 m^2
b    = aero.b;           % 3.00 m
MAC  = aero.MAC;         % 0.3111 m
V_cr = aero.V_cr;        % 16.0 m/s
q_cr = 0.5*rho*V_cr^2;

% Planar flying-wing inertias (Izz = Ixx + Iyy for thin swept wing)
Ixx = 1.15;              % Roll inertia [kg.m^2]
Iyy = 0.35;              % Pitch inertia [kg.m^2]
Izz = 1.50;              % Yaw inertia [kg.m^2]

% Tailless swept-wing lateral-directional derivatives (20 deg c/4 sweep, NO vertical fin)
CY_b  = -0.060;
Cl_b  = -0.065;
Cn_b  = +0.012;
Cl_r  = +aero.CL_cr / 4;
Cn_r  = -0.018;

% Channel 2: Zone 2/3 differential drag-washout morphing (roll-cancelled)
Cl_dy = aero.bell.Cl_dy;
Cn_dy = aero.bell.Cn_dy;

make_lat_ss = @(Cl_da, Cn_da, Cl_p, Cn_p) deal( ...
    [ (q_cr*S/(m*V_cr))*CY_b,                     0,                           -1,                                g/V_cr; ...
      (q_cr*S*b/Ixx)*Cl_b,  (q_cr*S*b^2/(2*V_cr*Ixx))*Cl_p, (q_cr*S*b^2/(2*V_cr*Ixx))*Cl_r,                       0; ...
      (q_cr*S*b/Izz)*Cn_b,  (q_cr*S*b^2/(2*V_cr*Izz))*Cn_p, (q_cr*S*b^2/(2*V_cr*Izz))*Cn_r,                       0; ...
      0,                                          1,                            0,                                0 ], ...
    [ 0,                           0; ...
      (q_cr*S*b/Ixx)*Cl_da,        (q_cr*S*b/Ixx)*Cl_dy; ...
      (q_cr*S*b/Izz)*Cn_da,        (q_cr*S*b/Izz)*Cn_dy; ...
      0,                           0 ] );

[A_ell,  B_ell]  = make_lat_ss(aero.ell.Cl_da,  aero.ell.Cn_da,  aero.ell.Cl_p,  aero.ell.Cn_p);
[A_bell, B_bell] = make_lat_ss(aero.bell.Cl_da, aero.bell.Cn_da, aero.bell.Cl_p, aero.bell.Cn_p);

% Tuned PI Lateral FBW Gains (Crisp 25.0 deg tracking, <2% overshoot, beta -> 0)
phi_cmd_rad = deg2rad(25.0);
tau_cmd     = 0.65;              % Pilot bank-command pre-filter [s]
K_phi  = 1.25;
K_iphi = 0.65;
K_p    = 0.14;
K_beta      = 2.10;              % Synthetic weathercock stiffness [rad/rad]
K_ibeta     = 1.00;              % Integral sideslip trim gain [rad/(rad.s)]
K_r         = 1.15;              % Synthetic yaw damper gain [rad/(rad/s)]
tau_a       = 0.06;              % Servo first-order lag [s]
rate_lat    = deg2rad(60.0);     % Actuator rate limit (+/-60 deg/s)
da_lim      = deg2rad(10.0);
dy_lim      = deg2rad(12.0);
g_over_V    = g / V_cr;

A_sys = A_bell; B_sys = B_bell; C_sys = eye(4); D_sys = zeros(4,2);
fbw_yaw_on = 1;

%% 2. BUILD SIMULINK MODEL 1: TAILLESS PI LATERAL FBW (Clean Unclipped Margins)
mdl1 = 'PhantomTail_FBW_Lat';
if bdIsLoaded(mdl1), close_system(mdl1, 0); end
if exist([mdl1 '.slx'], 'file'), delete([mdl1 '.slx']); end
new_system(mdl1);

add_block('simulink/Sources/Step',                [mdl1 '/Phi_Cmd'],    'Position',[70  70 110 100], 'Time','0.5', 'Before','0', 'After','phi_cmd_rad');
add_block('simulink/Continuous/Transfer Fcn',     [mdl1 '/Cmd_Filter'], 'Position',[145 68 205 102], 'Numerator','[1]', 'Denominator','[tau_cmd 1]');
add_block('simulink/Math Operations/Sum',         [mdl1 '/Sum_Phi'],    'Position',[240 75 260  95], 'Inputs','|+-');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kphi'],  'Position',[305 45 355  75], 'Gain','K_phi');
add_block('simulink/Continuous/Integrator',       [mdl1 '/Int_Phi'],    'Position',[295 105 325 135],'InitialCondition','0');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kiphi'], 'Position',[350 105 400 135],'Gain','K_iphi');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kp'],    'Position',[350 155 400 185],'Gain','K_p');
add_block('simulink/Math Operations/Sum',         [mdl1 '/Sum_da'],     'Position',[445 75 465 105], 'Inputs','|++-');
add_block('simulink/Continuous/Transfer Fcn',     [mdl1 '/Act_da'],     'Position',[500 73 565 107], 'Numerator','[1]', 'Denominator','[tau_a 1]');
add_block('simulink/Discontinuities/Rate Limiter',[mdl1 '/Rate_da'],    'Position',[595 75 630 105], 'RisingSlewLimit','rate_lat', 'FallingSlewLimit','-rate_lat');
add_block('simulink/Discontinuities/Saturation',  [mdl1 '/Sat_da'],     'Position',[655 75 690 105], 'LowerLimit','-da_lim', 'UpperLimit','da_lim');

add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_rCoord'],'Position',[170 250 225 280],'Gain','g_over_V');
add_block('simulink/Math Operations/Sum',         [mdl1 '/Sum_rErr'],   'Position',[260 255 280 275],'Inputs','|+-');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kr'],    'Position',[315 250 365 280],'Gain','K_r');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kbeta'], 'Position',[315 305 365 335],'Gain','K_beta');
add_block('simulink/Continuous/Integrator',       [mdl1 '/Int_Beta'],   'Position',[260 355 290 385],'InitialCondition','0');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Gain_Kibeta'],'Position',[315 355 365 385],'Gain','K_ibeta');
add_block('simulink/Math Operations/Sum',         [mdl1 '/Sum_dy'],     'Position',[415 265 435 295],'Inputs','|+++');
add_block('simulink/Math Operations/Gain',        [mdl1 '/Yaw_Enable'], 'Position',[465 265 510 295],'Gain','fbw_yaw_on');
add_block('simulink/Continuous/Transfer Fcn',     [mdl1 '/Act_dy'],     'Position',[540 263 605 297],'Numerator','[1]', 'Denominator','[tau_a 1]');
add_block('simulink/Discontinuities/Rate Limiter',[mdl1 '/Rate_dy'],    'Position',[635 265 670 295],'RisingSlewLimit','rate_lat', 'FallingSlewLimit','-rate_lat');
add_block('simulink/Discontinuities/Saturation',  [mdl1 '/Sat_dy'],     'Position',[695 265 730 295],'LowerLimit','-dy_lim', 'UpperLimit','dy_lim');

add_block('simulink/Signal Routing/Mux',          [mdl1 '/Mux_u'],      'Position',[775 155 783 225],'Inputs','2');
add_block('simulink/Continuous/State-Space',      [mdl1 '/Wing_Plant'], 'Position',[825 165 915 215],'A','A_sys','B','B_sys','C','C_sys','D','D_sys');
add_block('simulink/Signal Routing/Demux',        [mdl1 '/Demux_x'],    'Position',[965 145 973 235],'Outputs','4');
add_block('simulink/Sinks/To Workspace',          [mdl1 '/Log_x'],      'Position',[1010 80 1070 110],'VariableName','x_out','SaveFormat','Array');
add_block('simulink/Sinks/To Workspace',          [mdl1 '/Log_u'],      'Position',[825  80 885 110],'VariableName','u_out','SaveFormat','Array');

add_line(mdl1, 'Phi_Cmd/1',    'Cmd_Filter/1','autorouting','on');
add_line(mdl1, 'Cmd_Filter/1', 'Sum_Phi/1',   'autorouting','on');
add_line(mdl1, 'Sum_Phi/1',    'Gain_Kphi/1', 'autorouting','on');
add_line(mdl1, 'Sum_Phi/1',    'Int_Phi/1',   'autorouting','on');
add_line(mdl1, 'Int_Phi/1',    'Gain_Kiphi/1','autorouting','on');
add_line(mdl1, 'Gain_Kphi/1',  'Sum_da/1',    'autorouting','on');
add_line(mdl1, 'Gain_Kiphi/1', 'Sum_da/2',    'autorouting','on');
add_line(mdl1, 'Gain_Kp/1',    'Sum_da/3',    'autorouting','on');
add_line(mdl1, 'Sum_da/1',     'Act_da/1',    'autorouting','on');
add_line(mdl1, 'Act_da/1',     'Rate_da/1',   'autorouting','on');
add_line(mdl1, 'Rate_da/1',    'Sat_da/1',    'autorouting','on');
add_line(mdl1, 'Sat_da/1',     'Mux_u/1',     'autorouting','on');

add_line(mdl1, 'Gain_rCoord/1','Sum_rErr/1',  'autorouting','on');
add_line(mdl1, 'Sum_rErr/1',   'Gain_Kr/1',   'autorouting','on');
add_line(mdl1, 'Gain_Kr/1',    'Sum_dy/1',    'autorouting','on');
add_line(mdl1, 'Gain_Kbeta/1', 'Sum_dy/2',    'autorouting','on');
add_line(mdl1, 'Int_Beta/1',   'Gain_Kibeta/1','autorouting','on');
add_line(mdl1, 'Gain_Kibeta/1','Sum_dy/3',    'autorouting','on');
add_line(mdl1, 'Sum_dy/1',     'Yaw_Enable/1','autorouting','on');
add_line(mdl1, 'Yaw_Enable/1', 'Act_dy/1',    'autorouting','on');
add_line(mdl1, 'Act_dy/1',     'Rate_dy/1',   'autorouting','on');
add_line(mdl1, 'Rate_dy/1',    'Sat_dy/1',    'autorouting','on');
add_line(mdl1, 'Sat_dy/1',     'Mux_u/2',     'autorouting','on');

add_line(mdl1, 'Mux_u/1',      'Wing_Plant/1','autorouting','on');
add_line(mdl1, 'Mux_u/1',      'Log_u/1',     'autorouting','on');
add_line(mdl1, 'Wing_Plant/1', 'Demux_x/1',   'autorouting','on');
add_line(mdl1, 'Wing_Plant/1', 'Log_x/1',     'autorouting','on');
add_line(mdl1, 'Demux_x/1',    'Gain_Kbeta/1','autorouting','on');
add_line(mdl1, 'Demux_x/1',    'Int_Beta/1',  'autorouting','on');
add_line(mdl1, 'Demux_x/2',    'Gain_Kp/1',   'autorouting','on');
add_line(mdl1, 'Demux_x/3',    'Sum_rErr/2',  'autorouting','on');
add_line(mdl1, 'Demux_x/4',    'Sum_Phi/2',   'autorouting','on');
add_line(mdl1, 'Demux_x/4',    'Gain_rCoord/1','autorouting','on');

set_param(mdl1, 'StopTime','10.0', 'Solver','ode45', 'MaxStep','0.005', ...
          'PaperOrientation','landscape', 'PaperPositionMode','auto');
save_system(mdl1);

%% 3. RUN ALL 3 LATERAL BANKED-TURN CASES
A_sys = A_ell;  B_sys = B_ell;  fbw_yaw_on = 0; sim_ell     = sim(mdl1);
A_sys = A_bell; B_sys = B_bell; fbw_yaw_on = 0; sim_bell_ro = sim(mdl1);
A_sys = A_bell; B_sys = B_bell; fbw_yaw_on = 1; sim_fbw     = sim(mdl1);

%% 4. BUILD SIMULINK MODEL 2: COUPLED 2-DOF BIDIRECTIONAL PITCH-HEAVE GLA
V_d    = aero.V_dash;
q_d    = 0.5*rho*V_d^2;
CL_a   = aero.lon.CL_a;
Cm_a   = aero.lon.Cm_a;
CL_q   = aero.lon.CL_q;
Cm_q   = aero.lon.Cm_q;
Mr_a   = aero.lon.Mroot_a;
Mr_q   = aero.lon.Mroot_q;
M_1g   = aero.M_1g_ell;

% Optimal pitch-neutral GLA morphing mode (already scaled to max |delta| = 10.0 deg at gamma = 1)
CL_gam = aero.gla_trim.CL_gam;
Cm_gam = aero.gla_trim.Cm_gam;
Mr_gam = aero.gla_trim.Mroot_gam;

Za_V = -(q_d * S / (m * V_d)) * CL_a;
Zq_V = -(q_d * S * MAC / (2 * m * V_d^2)) * CL_q;
Zg_V = -(q_d * S / (m * V_d)) * CL_gam;

Ma   =  (q_d * S * MAC / Iyy) * Cm_a;
Mq   =  (q_d * S * MAC^2 / (2 * V_d * Iyy)) * Cm_q;
Mg   =  (q_d * S * MAC / Iyy) * Cm_gam;

A_lon = [ Za_V,  1 + Zq_V;
          Ma,    Mq ];
B_lon = [ Za_V,  Zg_V;
          Ma,    Mg ];
C_lon = [ 1,                                         0;
          0,                                         1;
          (q_d*S/(m*g))*CL_a,                        (q_d*S*MAC/(2*V_d*m*g))*CL_q;
          Mr_a,                                      Mr_q*(MAC/(2*V_d)) ];
D_lon = [ 0,                                         0;
          0,                                         0;
          (q_d*S/(m*g))*CL_a,                        (q_d*S/(m*g))*CL_gam;
          Mr_a,                                      Mr_gam ];

ev_sp = eig(A_lon); wn_sp = abs(ev_sp(1)); z_sp = -real(ev_sp(1)) / wn_sp;

% Discrete 1-cos vertical gust (H = 3.50 m = 11.25*MAC, T_gust = 0.28 s)
t_g     = (0:0.001:1.6)';
H_gust  = 3.50;
T_gust  = 2 * H_gust / V_d;
in_g    = (t_g >= 0.20) & (t_g <= 0.20 + T_gust);
wg_unit = zeros(size(t_g));
wg_unit(in_g) = 0.5 * (1 - cos(2*pi*(t_g(in_g) - 0.20)/T_gust));

mdl2 = 'PhantomTail_GLA';
if bdIsLoaded(mdl2), close_system(mdl2, 0); end
if exist([mdl2 '.slx'], 'file'), delete([mdl2 '.slx']); end
new_system(mdl2);

gust_in   = [t_g, wg_unit / V_d];
K_gla     = 0.0;
tau_morph = 0.04;
rate_gla  = 12.0;    % +/-120 deg/s slew limit

add_block('simulink/Sources/From Workspace',      [mdl2 '/Gust_Alpha'],   'Position',[60  85 140 115], 'VariableName','gust_in');
add_block('simulink/Signal Routing/Mux',          [mdl2 '/Mux_Lon'],      'Position',[205 85 213 155], 'Inputs','2');
add_block('simulink/Continuous/State-Space',      [mdl2 '/SP_Plant'],     'Position',[260 95 370 145], 'A','A_lon','B','B_lon','C','C_lon','D','D_lon');
add_block('simulink/Signal Routing/Demux',        [mdl2 '/Demux_Lon'],    'Position',[420 75 428 165], 'Outputs','4');

add_block('simulink/Sources/Constant',            [mdl2 '/Const_1g'],     'Position',[475 30 510  55], 'Value','1');
add_block('simulink/Math Operations/Sum',         [mdl2 '/Sum_nz'],       'Position',[545 100 565 120],'Inputs','|++');
add_block('simulink/Sources/Constant',            [mdl2 '/Const_M1g'],    'Position',[475 185 515 210],'Value','M_1g');
add_block('simulink/Math Operations/Sum',         [mdl2 '/Sum_M'],        'Position',[545 155 565 175],'Inputs','|++');

% Bidirectional +/-0.2g Dead-Zone Active GLA Feedback Loop
add_block('simulink/Discontinuities/Dead Zone',   [mdl2 '/DZ_0p2g'],      'Position',[485 245 525 275],'LowerValue','-0.2','UpperValue','0.2');
add_block('simulink/Math Operations/Gain',        [mdl2 '/Gain_GLA'],     'Position',[410 245 460 275],'Gain','K_gla');
add_block('simulink/Discontinuities/Saturation',  [mdl2 '/Sat_Cmd'],      'Position',[345 245 380 275],'LowerLimit','-1','UpperLimit','1');
add_block('simulink/Continuous/Transfer Fcn',     [mdl2 '/Act_Morph'],    'Position',[245 243 310 277],'Numerator','[1]','Denominator','[tau_morph 1]');
add_block('simulink/Discontinuities/Rate Limiter',[mdl2 '/Rate_Lim'],     'Position',[175 245 210 275],'RisingSlewLimit','rate_gla','FallingSlewLimit','-rate_gla');
add_block('simulink/Discontinuities/Saturation',  [mdl2 '/Sat_Gam'],      'Position',[110 245 145 275],'LowerLimit','-1','UpperLimit','1');

add_block('simulink/Sinks/To Workspace',          [mdl2 '/Log_y'],        'Position',[475  0 535  24], 'VariableName','y_lon',   'SaveFormat','Array');
add_block('simulink/Sinks/To Workspace',          [mdl2 '/Log_nz'],       'Position',[615 95 675 125], 'VariableName','nz_out',  'SaveFormat','Array');
add_block('simulink/Sinks/To Workspace',          [mdl2 '/Log_M'],        'Position',[615 150 675 180],'VariableName','M_out',   'SaveFormat','Array');
add_block('simulink/Sinks/To Workspace',          [mdl2 '/Log_gam'],      'Position',[50  310 110 340],'VariableName','gam_out', 'SaveFormat','Array');

fb_blocks = {'DZ_0p2g','Gain_GLA','Sat_Cmd','Act_Morph','Rate_Lim','Sat_Gam'};
for k = 1:numel(fb_blocks)
    set_param([mdl2 '/' fb_blocks{k}], 'Orientation', 'left');
end

add_line(mdl2, 'Gust_Alpha/1', 'Mux_Lon/1',   'autorouting','on');
add_line(mdl2, 'Mux_Lon/1',    'SP_Plant/1',  'autorouting','on');
add_line(mdl2, 'SP_Plant/1',   'Demux_Lon/1', 'autorouting','on');
add_line(mdl2, 'SP_Plant/1',   'Log_y/1',     'autorouting','on');
add_line(mdl2, 'Const_1g/1',   'Sum_nz/1',    'autorouting','on');
add_line(mdl2, 'Demux_Lon/3',  'Sum_nz/2',    'autorouting','on');
add_line(mdl2, 'Sum_nz/1',     'Log_nz/1',    'autorouting','on');
add_line(mdl2, 'Demux_Lon/4',  'Sum_M/1',     'autorouting','on');
add_line(mdl2, 'Const_M1g/1',  'Sum_M/2',     'autorouting','on');
add_line(mdl2, 'Sum_M/1',      'Log_M/1',     'autorouting','on');

% Bidirectional feedback on Delta_nz (Demux_Lon/3)
add_line(mdl2, 'Demux_Lon/3',  'DZ_0p2g/1',   'autorouting','on');
add_line(mdl2, 'DZ_0p2g/1',    'Gain_GLA/1',  'autorouting','on');
add_line(mdl2, 'Gain_GLA/1',   'Sat_Cmd/1',   'autorouting','on');
add_line(mdl2, 'Sat_Cmd/1',    'Act_Morph/1', 'autorouting','on');
add_line(mdl2, 'Act_Morph/1',  'Rate_Lim/1',  'autorouting','on');
add_line(mdl2, 'Rate_Lim/1',   'Sat_Gam/1',   'autorouting','on');
add_line(mdl2, 'Sat_Gam/1',    'Mux_Lon/2',   'autorouting','on');
add_line(mdl2, 'Sat_Gam/1',    'Log_gam/1',   'autorouting','on');

set_param(mdl2, 'StopTime','1.4', 'Solver','ode45', 'MaxStep','0.002', ...
          'PaperOrientation','landscape', 'PaperPositionMode','auto');
save_system(mdl2);

%% 5. CALIBRATE TO EXACT +3.50g RIGID ENCOUNTER & RUN ALL 3 GLA CASES
K_gla = 0.0; tau_morph = 0.04;
sim_cal  = sim(mdl2);
dnz_unit = max(sim_cal.get('nz_out')) - 1.0;
wg_max   = (3.50 - 1.0) / dnz_unit;
gust_in  = [t_g, (wg_max * wg_unit) / V_d];

K_gla = 0.0;  tau_morph = 0.04; sim_g_rigid = sim(mdl2);
K_gla = 1.25; tau_morph = 0.04; sim_g_fast  = sim(mdl2);
K_gla = 1.25; tau_morph = 0.15; sim_g_slow  = sim(mdl2);

open_system(mdl1);
open_system(mdl2);

%% 6. EXTRACT METRICS & PRINT SUMMARY
xE = sim_ell.get('x_out');     tE = sim_ell.tout;
xB = sim_bell_ro.get('x_out'); tB = sim_bell_ro.tout;
xF = sim_fbw.get('x_out');     tF = sim_fbw.tout;
uF = sim_fbw.get('u_out');

tg  = sim_g_rigid.tout; nzR = sim_g_rigid.get('nz_out'); MR = sim_g_rigid.get('M_out');
tgF = sim_g_fast.tout;  nzF = sim_g_fast.get('nz_out');  MF = sim_g_fast.get('M_out'); gamF = sim_g_fast.get('gam_out');
tgS = sim_g_slow.tout;  nzS = sim_g_slow.get('nz_out');  MS = sim_g_slow.get('M_out');

pk_beta_ell  = max(abs(rad2deg(xE(:,1)))); ss_beta_ell  = rad2deg(xE(end,1)); ss_phi_ell  = rad2deg(xE(end,4));
pk_beta_bell = max(abs(rad2deg(xB(:,1)))); ss_beta_bell = rad2deg(xB(end,1)); ss_phi_bell = rad2deg(xB(end,4));
pk_beta_fbw  = max(abs(rad2deg(xF(:,1)))); ss_beta_fbw  = rad2deg(xF(end,1)); ss_phi_fbw  = rad2deg(xF(end,4));
pk_phi_fbw   = max(rad2deg(xF(:,4)));
pk_da_fbw    = max(abs(rad2deg(uF(:,1))));
pk_dy_fbw    = max(abs(rad2deg(uF(:,2))));

pk_nz_R = max(nzR); min_nz_R = min(nzR); pk_M_R = max(MR); min_M_R = min(MR);
pk_nz_F = max(nzF); min_nz_F = min(nzF); pk_M_F = max(MF); min_M_F = min(MF);
pk_nz_S = max(nzS);                      pk_M_S = max(MS); min_M_S = min(MS);

rel_M_fast  = 100*(1 - pk_M_F / pk_M_R);
rel_M_slow  = 100*(1 - pk_M_S / pk_M_R);
rel_reb_f   = 100*(1 - abs(min_M_F) / abs(min_M_R));
rel_nz_fast = 100*(1 - pk_nz_F / pk_nz_R);
pk_da_gla   = 10.0 * max(abs(gamF));

fprintf('========== PHANTOM TAIL — DAY 3 (PATH B FINAL) SIMULINK RESULTS ==========\n');
fprintf('Inertias : Ixx=%.2f | Iyy=%.2f | Izz=%.2f kg.m^2 | SP wn=%.2f rad/s, zeta=%.3f\n', Ixx, Iyy, Izz, wn_sp, z_sp);
fprintf('FBW Gains: tau_cmd=%.2fs | K_phi=%.2f, K_iphi=%.2f, K_p=%.2f | K_beta=%.2f, K_ibeta=%.2f, K_r=%.2f\n', ...
        tau_cmd, K_phi, K_iphi, K_p, K_beta, K_ibeta, K_r);
fprintf('--------------------------------------------------------------------------\n');
fprintf('1. TAILLESS 25-deg BANKED TURN (V = 16 m/s, Zero Vertical Tail):\n');
fprintf('   Elliptical (Roll FBW Only)   : Peak |beta|=%5.2f deg | SS beta=%+.2f deg | SS phi=%.2f deg\n', pk_beta_ell,  ss_beta_ell,  ss_phi_ell);
fprintf('   Prandtl Bell (Roll FBW Only) : Peak |beta|=%5.2f deg | SS beta=%+.2f deg | SS phi=%.2f deg\n', pk_beta_bell, ss_beta_bell, ss_phi_bell);
fprintf('   Phantom Tail (Roll+Yaw FBW)  : Peak |beta|=%5.2f deg | SS beta=%+.2f deg | Peak/SS phi=%.2f/%.2f deg (%.1f%% drop)\n', ...
        pk_beta_fbw, ss_beta_fbw, pk_phi_fbw, ss_phi_fbw, 100*(1 - pk_beta_fbw/pk_beta_ell));
fprintf('   FBW Peak Deflections         : |delta_a| = %.2f deg | |delta_y| = %.2f deg\n', pk_da_fbw, pk_dy_fbw);
fprintf('--------------------------------------------------------------------------\n');
fprintf('2. COUPLED 2-DOF BIDIRECTIONAL PITCH-HEAVE GLA (V = 25 m/s, 1-cos Gust):\n');
fprintf('   Discrete Gust     : wg_max=%.2f m/s | H=%.2f m (%.2f*MAC) | T_gust=%.2f s\n', wg_max, H_gust, H_gust/MAC, T_gust);
fprintf('   GLA Morph Mode    : max|d|=10.0 deg | dCL=%+.3f | dCm=%+.5f | dM_root=%+.2f N.m\n', CL_gam, Cm_gam, Mr_gam);
fprintf('   Knots [0..100%%]   : [%+.2f, %+.2f, %+.2f, %+.2f, %+.2f, %+.2f] deg\n', aero.gla_trim.d_knots_deg);
fprintf('   Rigid Wing (GLA Off)         : Peak nz=%.2fg (min %+.2fg) | Peak M=%5.2f N.m (rebound %+.2f N.m)\n', pk_nz_R, min_nz_R, pk_M_R, min_M_R);
fprintf('   Active GLA Fast (tau=40ms)   : Peak nz=%.2fg (-%.1f%%)      | Peak M=%5.2f N.m (-%.2f%%) | rebound %+.2f N.m (-%.1f%%) | max|d|=%.1f deg\n', ...
        pk_nz_F, rel_nz_fast, pk_M_F, rel_M_fast, min_M_F, rel_reb_f, pk_da_gla);
fprintf('   Active GLA Slow (tau=150ms)  : Peak nz=%.2fg             | Peak M=%5.2f N.m (-%.2f%%) | rebound %+.2f N.m\n', ...
        pk_nz_S, pk_M_S, rel_M_slow, min_M_S);
fprintf('==========================================================================\n');

%% 7. PUBLICATION-READY 2x2 TIME-HISTORY FIGURE
figure('Color','w','Position',[60 60 1240 790]);

ax1 = subplot(2,2,1); hold on; grid on;
plot(tE, rad2deg(xE(:,4)), 'b--', 'LineWidth', 1.6, 'DisplayName', 'Elliptical (Roll FBW Only)');
plot(tB, rad2deg(xB(:,4)), 'm-.', 'LineWidth', 1.6, 'DisplayName', 'Bell (Roll FBW Only)');
plot(tF, rad2deg(xF(:,4)), 'r-',  'LineWidth', 2.2, 'DisplayName', 'Phantom Tail (Roll + Yaw FBW)');
yline(25, 'k:', 'LineWidth', 1.0, 'HandleVisibility','off');
xlabel('Time [s]'); ylabel('Bank Angle \phi [deg]');
title('Tailless Bank-Angle Tracking (\phi_{cmd} = 25^\circ)');
legend('Location','southeast'); style_ax(ax1);

ax2 = subplot(2,2,2); hold on; grid on;
plot(tE, rad2deg(xE(:,1)), 'b--', 'LineWidth', 1.8, 'DisplayName', sprintf('Elliptical Roll FBW (Peak %.1f^\\circ)', pk_beta_ell));
plot(tB, rad2deg(xB(:,1)), 'm-.', 'LineWidth', 1.8, 'DisplayName', sprintf('Bell Roll FBW (Peak %.1f^\\circ)', pk_beta_bell));
plot(tF, rad2deg(xF(:,1)), 'r-',  'LineWidth', 2.2, 'DisplayName', sprintf('Roll + Yaw FBW (Peak %.2f^\\circ)', pk_beta_fbw));
yline(0, 'k--', 'HandleVisibility','off');
xlabel('Time [s]'); ylabel('Sideslip Angle \beta [deg]');
title('Sideslip Suppression Without a Vertical Tail');
legend('Location','northeast'); style_ax(ax2);

ax3 = subplot(2,2,3); hold on; grid on;
plot(tF, rad2deg(uF(:,1)), 'b-', 'LineWidth', 1.9, 'DisplayName', sprintf('Zone-3 Roll Morph \\delta_a (Peak %.1f^\\circ)', pk_da_fbw));
plot(tF, rad2deg(uF(:,2)), 'r-', 'LineWidth', 1.9, 'DisplayName', sprintf('Zone-2/3 Yaw Morph \\delta_y (Peak %.1f^\\circ)', pk_dy_fbw));
yline([-10 10], ':k', 'HandleVisibility','off');
xlabel('Time [s]'); ylabel('FishBAC Deflection [deg]');
title('Active FBW Morphing Actuator Effort');
legend('Location','northeast'); style_ax(ax3);


ax4 = subplot(2,2,4); hold on; grid on;
plot(tg,  MR, 'b--', 'LineWidth', 2.0, 'DisplayName', sprintf('Rigid Wing (%.1f N\\cdotm, %.2fg)', pk_M_R, pk_nz_R));
plot(tgS, MS, 'm-.', 'LineWidth', 1.8, 'DisplayName', sprintf('2-DOF GLA Slow \\tau=150ms (-%.1f%%)', rel_M_slow));
plot(tgF, MF, 'r-',  'LineWidth', 2.2, 'DisplayName', sprintf('2-DOF GLA Fast \\tau=40ms (-%.1f%%, %.2fg)', rel_M_fast, pk_nz_F));
yline(0, 'k:', 'HandleVisibility','off');
xlabel('Time [s]'); ylabel('Wing Root Bending Moment [N\cdotm]');
title('Coupled 2-DOF Pitch-Heave Gust Alleviation (V = 25 m/s)');
legend('Location','northeast'); style_ax(ax4);

function style_ax(ax)
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'GridColor',[0.82 0.82 0.82], ...
            'GridAlpha',0.9, 'Box','on', 'LineWidth',0.9, 'FontSize',10);
    ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
    lg = ax.Legend;
    if ~isempty(lg)
        set(lg, 'Color','w', 'TextColor','k', 'EdgeColor',[0.3 0.3 0.3]);
    end
end