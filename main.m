%% PropArt: preliminary design of a 100 N HTP/RP-1 bipropellant thruster
% Space Propulsion, Politecnico di Milano, A.Y. 2021-22 (team project)
%
% Design brief
%   - Bipropellant thruster, 100 N in vacuum, fuel RP-1, oxidizer H2O2 87.5% (HTP)
%   - Blowdown feed system pressurised with helium: no turbopumps, no separate
%     pressurant tank, no pressure regulator (open/close valve + check valve)
%   - Chamber pressure 20 bar, nozzle expansion ratio 80
%   - Chamber and injector plate in Inconel 718 (additive manufacturing),
%     pipes and tanks in AISI 316
%
% Requirements
%   - 100 s of total firing time
%   - Thrust decay during the firing not larger than 50% of the initial value
%   - Design compatible with additive manufacturing
%
% This script
%   1. sizes the nozzle and the combustion chamber at the nominal point
%   2. computes the initial tank pressures from the feed-line and
%      regenerative-cooling pressure losses
%   3. simulates the adiabatic blowdown over the firing, solving at each time
%      step for chamber pressure and propellant mass flows, with combustion
%      properties interpolated from NASA CEA tables
%   4. sizes the 1-on-1 unlike impinging injector
%
% Requires: MATLAB with the Optimization Toolbox (fsolve).

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));

%% Nominal point (from CEA at OF = 7.5, Pc = 20 bar)
R = 8314;                   % universal gas constant [J/(kmol K)]
OF_in = 7.5;                % initial mixture ratio, above stoichiometric (7.07) [-]
m_mol = 21.697;             % molar mass of combustion products [kg/kmol]
g0 = 9.807;                 % [m/s^2]
k = 1.0990;                 % specific heat ratio [-]
T_c = 2675.5;               % chamber temperature [K]
T = 101;                    % design thrust [N]
P_c = 2e6;                  % nominal chamber pressure [Pa]
exp_ratio = 80;             % nozzle expansion ratio [-]
t_burn = 100;               % firing time [s]

%% Nozzle and combustion chamber sizing
exit_pressure_eq = @(x) exp_ratio-1/(((k+1)/2)^(1/(k-1))*(x/P_c)^(1/k)*...
                        sqrt(((k+1)/(k-1))*(1-(x/P_c)^((k-1)/k))));
P_e = fzero(exit_pressure_eq, 10000)                         % exit pressure [Pa]
c_T = sqrt((2*k^2/(k-1))*(2/(k+1))^((k+1)/(k-1))*...
           (1-(P_e/P_c)^((k-1)/k)))+(P_e/P_c)*exp_ratio;     % thrust coefficient [-]
A_t = T/(P_c*c_T);                                           % throat area [m^2]
r_t = sqrt(A_t/pi);                                          % [m]
A_e = A_t*exp_ratio;                                         % exit area [m^2]
r_e = sqrt(A_e/pi);                                          % [m]
v_e = sqrt((2*k/(k-1))*(R/m_mol)*T_c*...
           (1-(P_e/P_c)^((k-1)/k)));                         % exhaust velocity [m/s]
mdot_p = (T-A_e*P_e)/v_e;                                    % total mass flow [kg/s]

% Bell nozzle with the same length as a 15 deg conical nozzle
alpha_ref = 15;                                              % [deg]
L_Bell = (r_e-r_t)/tand(alpha_ref);                          % [m]
theta_out = 4.5;                                             % exit angle [deg]
alpha_Bell = atand((r_e-r_t)/L_Bell);                        % [deg]
lambda_Bell = 0.5*(1+cosd((alpha_Bell+theta_out)/2))         % divergence factor [-]
T_2D = lambda_Bell*(mdot_p*v_e)+A_e*P_e                      % thrust with divergence loss [N]
Isp = T_2D/(mdot_p*g0)                                       % vacuum specific impulse [s]
Vandenkerckhove = sqrt(k*(2/(k+1))^((k+1)/(k-1)));           % [-]
c_star = sqrt((R/m_mol)*T_c)/Vandenkerckhove                 % characteristic velocity [m/s]

% Chamber: L* larger than tabulated values, since vaporisation is not modelled
L_star = 1.63;                                               % [m]
V_cc = L_star*A_t                                            % chamber volume [m^3]
Mach_cc = 0.07;                                              % chamber Mach number [-]
A_cc = (A_t/Mach_cc)*((2/(k+1))*(1+((k-1)/2)*...
        Mach_cc^2))^((k+1)/(2*k-2))                          % chamber cross-section [m^2]
L_cc = V_cc/A_cc                                             % chamber length [m]
r_cc = sqrt(A_cc/pi)                                         % chamber radius [m]
beta = 30;                                                   % convergent half-angle [deg]
L_conv = (r_cc-r_t)/tand(beta)                               % convergent length [m]
L_tot = L_cc+L_conv+L_Bell                                   % engine length [m]

%% Feed system: initial tank pressures
roughness = 1.5e-5;                                          % AISI 316 pipes [m]
diameter_pipe = 0.00635;                                     % 1/4 in feed lines [m]
diameter_inj_fu = 0.0005;                                    % [m]
diameter_inj_ox = 0.0012;                                    % [m]
pipe_length_ox = 0.3;                                        % [m]
pipe_length_fu = 0.3;                                        % [m]
viscosity_ox = 1.249e-3;                                     % [Pa s]
viscosity_fu = 1.64e-3;                                      % [Pa s]
C_d = 0.7;                                                   % injector discharge coefficient [-]
mdot_ox_in = OF_in/(1+OF_in)*mdot_p;                         % [kg/s]
mdot_fu_in = mdot_p-mdot_ox_in;                              % [kg/s]
ro_fu = 807;                                                 % RP-1 density [kg/m^3]
ro_ox = 1450*0.875+997*0.125;                                % HTP 87.5% density [kg/m^3]
d_channel = diameter_pipe/sqrt(3);                           % cooling channel diameter [m]

dp_cool = @(mdot_ox) cooling_channel_losses(mdot_ox, ro_ox, L_cc, L_Bell, L_conv, ...
                                            beta, alpha_Bell, d_channel, ...
                                            viscosity_ox, roughness);
dp_line_fu = @(p_tank, mdot) feed_line_losses(p_tank, mdot, ro_fu, viscosity_fu, ...
                                              roughness, pipe_length_fu, diameter_pipe, ...
                                              diameter_inj_fu, C_d);
dp_line_ox = @(p_tank, mdot) feed_line_losses(p_tank, mdot, ro_ox, viscosity_ox, ...
                                              roughness, pipe_length_ox, diameter_pipe, ...
                                              diameter_inj_ox, C_d);

d_p_loss_cool = dp_cool(mdot_ox_in)                          % [Pa]
delta_p_loss_fu = fzero(@(dp) dp_line_fu(P_c+dp, mdot_fu_in)-dp, 1e5)                    % [Pa]
delta_p_loss_ox = fzero(@(dp) dp_line_ox(P_c+dp, mdot_ox_in)+dp_cool(mdot_ox_in)-dp, 1e5) % [Pa]
p_tot_fu_in = P_c+delta_p_loss_fu                            % initial fuel tank pressure [Pa]
p_tot_ox_in = P_c+delta_p_loss_ox                            % initial oxidizer tank pressure [Pa]

%% Blowdown simulation (adiabatic expansion of the helium ullage)
m_He = 0.03;                                                 % helium mass per tank [kg]
T_He_in = 273.15;                                            % [K]
m_mol_He = 4;                                                % [kg/kmol]
V_He_fu_in = (m_He*(R/m_mol_He)*T_He_in)/p_tot_fu_in         % initial ullage, fuel [m^3]
V_He_ox_in = (m_He*(R/m_mol_He)*T_He_in)/p_tot_ox_in         % initial ullage, oxidizer [m^3]
k_He = 1.66;                                                 % [-]

time_step = 0.1;                                             % [s]
n_steps = round(t_burn/time_step);
t_vect = time_step:time_step:t_burn;                         % [s]

mdot_ox = zeros(1,n_steps);      mdot_fu = zeros(1,n_steps);     % [kg/s]
m_ox_used = zeros(1,n_steps);    m_fu_used = zeros(1,n_steps);   % per step [kg]
V_ox_used = zeros(1,n_steps);    V_fu_used = zeros(1,n_steps);   % per step [m^3]
V_He_ox = zeros(1,n_steps);      V_He_fu = zeros(1,n_steps);     % ullage volume [m^3]
p_tot_tank_ox = zeros(1,n_steps); p_tot_tank_fu = zeros(1,n_steps); % [Pa]
P_c_vec = zeros(1,n_steps);      c_star_vec = zeros(1,n_steps);
OF = zeros(1,n_steps);           T_vec = zeros(1,n_steps);
v_e_vec = zeros(1,n_steps);      Is_vec = zeros(1,n_steps);

mdot_ox(1) = mdot_ox_in;         mdot_fu(1) = mdot_fu_in;
V_He_ox(1) = V_He_ox_in;         V_He_fu(1) = V_He_fu_in;
p_tot_tank_ox(1) = p_tot_ox_in;  p_tot_tank_fu(1) = p_tot_fu_in;
P_c_vec(1) = P_c;                c_star_vec(1) = c_star;
OF(1) = OF_in;                   T_vec(1) = T_2D;
v_e_vec(1) = v_e;                Is_vec(1) = Isp;

solver_options = optimoptions('fsolve', 'Display', 'off');

for i = 2:n_steps
    % Propellant expelled in the previous step and ullage expansion
    m_ox_used(i) = mdot_ox(i-1)*time_step;
    m_fu_used(i) = mdot_fu(i-1)*time_step;
    V_ox_used(i) = m_ox_used(i)/ro_ox;
    V_fu_used(i) = m_fu_used(i)/ro_fu;
    V_He_ox(i) = V_He_ox(i-1) + V_ox_used(i);
    V_He_fu(i) = V_He_fu(i-1) + V_fu_used(i);
    p_tot_tank_ox(i) = p_tot_tank_ox(i-1)*(V_He_ox(i-1)/V_He_ox(i))^k_He;
    p_tot_tank_fu(i) = p_tot_tank_fu(i-1)*(V_He_fu(i-1)/V_He_fu(i))^k_He;

    % Unknowns x = [P_c, mdot_fu, mdot_ox]: c* relation and pressure balance
    % of each feed line, with c* from the previous step
    c_star_prev = c_star_vec(i-1);
    p_fu = p_tot_tank_fu(i);
    p_ox = p_tot_tank_ox(i);
    balance = @(x) [x(1) - c_star_prev*(x(2)+x(3))/A_t;
                    x(1) + dp_line_fu(p_fu, x(2)) - p_fu;
                    c_star_prev*(x(2)+x(3))/A_t + dp_line_ox(p_ox, x(3)) + dp_cool(x(3)) - p_ox];
    x_new = fsolve(balance, [P_c_vec(i-1), mdot_fu(i-1), mdot_ox(i-1)], solver_options);
    P_c_vec(i) = x_new(1);
    mdot_fu(i) = x_new(2);
    mdot_ox(i) = x_new(3);
    OF(i) = mdot_ox(i)/mdot_fu(i);

    % Combustion properties at the new operating point
    [T_c_cea, ~, Cp_cea, Molar_mass_cea] = cea_properties(P_c_vec(i)/1e5, OF(i));
    C_pmol = Cp_cea*Molar_mass_cea*1000;                     % [J/(kmol K)]
    C_vmol = C_pmol-R;                                       % [J/(kmol K)]
    k = C_pmol/C_vmol;                                       % [-]
    Vandenkerckhove = sqrt(k*(2/(k+1))^((k+1)/(k-1)));
    c_star_vec(i) = sqrt((R/Molar_mass_cea)*T_c_cea)/Vandenkerckhove;

    % Nozzle performance at the new operating point
    exit_pressure_eq = @(y) exp_ratio-1/(((k+1)/2)^(1/(k-1))*(y/P_c_vec(i))^(1/k)*...
                            sqrt(((k+1)/(k-1))*(1-(y/P_c_vec(i))^((k-1)/k))));
    P_e_step = fzero(exit_pressure_eq, 0.003*P_c_vec(i));
    v_e_vec(i) = sqrt(((2*k)/(k-1))*(R/m_mol)*T_c_cea*...
                      (1-(P_e_step/P_c_vec(i))^((k-1)/k)));             % [m/s]
    T_vec(i) = lambda_Bell*(mdot_ox(i)+mdot_fu(i))*v_e_vec(i)+P_e_step*A_e;  % [N]
    Is_vec(i) = T_vec(i)/((mdot_ox(i)+mdot_fu(i))*g0);                     % [s]
end
m_tot_fu = sum(m_fu_used);                                   % [kg]
m_tot_ox = sum(m_ox_used);                                   % [kg]

fprintf('\nBlowdown summary\n');
fprintf('  Thrust:            %6.2f N  ->  %6.2f N  (decay %.1f%%, limit 50%%)\n', ...
        T_vec(1), T_vec(end), 100*(1-T_vec(end)/T_vec(1)));
fprintf('  Specific impulse:  %6.1f s  ->  %6.1f s\n', Is_vec(1), Is_vec(end));
fprintf('  Chamber pressure:  %6.2f bar -> %6.2f bar\n', P_c_vec(1)/1e5, P_c_vec(end)/1e5);
fprintf('  Mixture ratio:     %6.2f    ->  %6.2f\n', OF(1), OF(end));
fprintf('  Propellant used:   RP-1 %.3f kg, HTP %.3f kg\n\n', m_tot_fu, m_tot_ox);

%% Plots
figure()
plot(t_vect, P_c_vec, 'r')
grid minor
title('Combustion Chamber Pressure Trend')
xlabel('Time [s]')
ylabel('P_c [Pa]')

figure()
title('Performances Trend')
xlabel('Time [s]')
yyaxis left
plot(t_vect, T_vec)
ylabel('Thrust [N]', 'Color', 'k')
yyaxis right
plot(t_vect, Is_vec)
ylabel('Specific Impulse [s]', 'Color', 'k')
grid minor

figure()
plot(t_vect, p_tot_tank_ox, 'b', t_vect, p_tot_tank_fu, 'r')
grid minor
title('Tanks Pressures Trend')
xlabel('Time [s]')
ylabel('Pressure [Pa]')
legend('Oxidizer tank', 'Fuel tank')

figure()
plot(t_vect, c_star_vec, 'r')
grid minor
title('Characteristic Velocity Trend')
xlabel('Time [s]')
ylabel('c* [m/s]')

figure()
plot(t_vect, OF, 'r')
grid minor
title('Oxidizer to Fuel Ratio Trend')
xlabel('Time [s]')
ylabel('OF [-]')

%% Injector head design
% 1-on-1 unlike impinging doublet, short-tube orifices with conical entrance.
C_d_fu = 0.7;                                                % [-]
delta_p_inj = 0.2*P_c;                                       % injector pressure drop [Pa]
A_inj_fu = mdot_fu_in/(C_d_fu*sqrt(2*delta_p_inj*ro_fu));    % [m^2]
d_inj_fu = sqrt(4*A_inj_fu/pi)                               % fuel orifice diameter [m]
C_d_ox_guess = C_d_fu;                                       % [-]
A_inj_ox = mdot_ox_in/(C_d_ox_guess*sqrt(2*delta_p_inj*ro_ox));  % [m^2]
d_inj_ox = sqrt(4*A_inj_ox/pi)                               % oxidizer orifice diameter [m]
C_d_ox = 0.89;                                               % [-]
v_fu = C_d_fu*sqrt((2*delta_p_inj)/ro_fu)                    % fuel jet velocity [m/s]
v_ox = C_d_ox*sqrt((2*delta_p_inj)/ro_ox)                    % oxidizer jet velocity [m/s]
angle_fu = 45                                                % fuel jet angle [deg]
angle_ox = asind((mdot_fu_in*v_fu*sind(angle_fu))/(mdot_ox_in*v_ox))  % oxidizer jet angle [deg]
% The regenerative cooling raises the sensible enthalpy of the oxidizer and
% shortens its decomposition time, so the propellant couple behaves as nearly
% hypergolic and does not need a stable impingement point.
