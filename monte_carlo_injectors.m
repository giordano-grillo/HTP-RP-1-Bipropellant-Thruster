%% PropArt: Monte Carlo analysis of injector manufacturing tolerances
% Space Propulsion, Politecnico di Milano, A.Y. 2021-22 (team project)
%
% The injector orifices are produced by additive manufacturing, so their
% diameters carry a manufacturing uncertainty. This script samples the fuel
% and oxidizer orifice diameters from normal distributions (sigma = 60 um),
% solves the feed system and chamber balance at ignition for every
% combination (100 x 100 = 10,000 cases), and tracks the convergence of the
% mean thrust and of its standard deviation.
%
% Requires: MATLAB with the Optimization Toolbox (fsolve) and the
% Statistics and Machine Learning Toolbox (normrnd).
% Runtime: a few minutes (10,000 nonlinear solves).

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
rng('default');                                              % reproducible sampling

%% Nominal point (from CEA at OF = 7.5, Pc = 20 bar)
R = 8314;                   % [J/(kmol K)]
OF_in = 7.5;                % [-]
m_mol = 21.697;             % [kg/kmol]
g0 = 9.807;                 % [m/s^2]
gamma = 1.099;              % [-]
T_c = 2675.5;               % [K]
T = 100;                    % [N]
P_c = 2e6;                  % [Pa]
exp_ratio = 80;             % [-]

%% Nozzle and combustion chamber sizing (same procedure as main.m)
exit_pressure_eq = @(x) exp_ratio-1/(((gamma+1)/2)^(1/(gamma-1))*(x/P_c)^(1/gamma)*...
                        sqrt(((gamma+1)/(gamma-1))*(1-(x/P_c)^((gamma-1)/gamma))));
P_e = fzero(exit_pressure_eq, 10000);                        % [Pa]
c_T = sqrt((2*gamma^2/(gamma-1))*(2/(gamma+1))^((gamma+1)/(gamma-1))*...
           (1-(P_e/P_c)^((gamma-1)/gamma)))+(P_e/P_c)*exp_ratio;  % [-]
A_t = T/(P_c*c_T);                                           % [m^2]
r_t = sqrt(A_t/pi);                                          % [m]
A_e = A_t*exp_ratio;                                         % [m^2]
r_e = sqrt(A_e/pi);                                          % [m]
v_e = sqrt((2*gamma/(gamma-1))*(R/m_mol)*T_c*...
           (1-(P_e/P_c)^((gamma-1)/gamma)));                 % [m/s]
mdot_p = (T-A_e*P_e)/v_e;                                    % [kg/s]
L_Bell = (r_e-r_t)/tand(15);                                 % [m]
alpha_Bell = atand((r_e-r_t)/L_Bell);                        % [deg]
lambda_Bell = 0.5*(1+cosd((alpha_Bell+4.5)/2));              % [-]
Vandenkerckhove = sqrt(gamma*(2/(gamma+1))^((gamma+1)/(gamma-1)));
c_star = sqrt((R/m_mol)*T_c)/Vandenkerckhove;                % [m/s]
L_star = 1.63;                                               % [m]
V_cc = L_star*A_t;                                           % [m^3]
Mach_cc = 0.07;                                              % [-]
A_cc = (A_t/Mach_cc)*((2/(gamma+1))*(1+((gamma-1)/2)*...
        Mach_cc^2))^((gamma+1)/(2*gamma-2));                 % [m^2]
L_cc = V_cc/A_cc;                                            % [m]
r_cc = sqrt(A_cc/pi);                                        % [m]
beta = 30;                                                   % [deg]
L_conv = (r_cc-r_t)/tand(beta);                              % [m]

%% Feed system: tank pressures at ignition
roughness = 1.5e-5;                                          % [m]
diameter_pipe = 0.00635;                                     % [m]
pipe_length = 0.3;                                           % [m]
viscosity_ox = 1.249e-3;                                     % [Pa s]
viscosity_fu = 1.64e-3;                                      % [Pa s]
C_d = 0.7;                                                   % [-]
mdot_ox_in = OF_in/(1+OF_in)*mdot_p;                         % [kg/s]
mdot_fu_in = mdot_p-mdot_ox_in;                              % [kg/s]
ro_fu = 807;                                                 % [kg/m^3]
ro_ox = 1450*0.875+997*0.125;                                % [kg/m^3]
d_channel = diameter_pipe/sqrt(3);                           % [m]

dp_cool = @(mdot_ox) cooling_channel_losses(mdot_ox, ro_ox, L_cc, L_Bell, L_conv, ...
                                            beta, alpha_Bell, d_channel, ...
                                            viscosity_ox, roughness);
dp_line_fu = @(p_tank, mdot, d_inj, Cd) feed_line_losses(p_tank, mdot, ro_fu, viscosity_fu, ...
                                        roughness, pipe_length, diameter_pipe, d_inj, Cd);
dp_line_ox = @(p_tank, mdot, d_inj, Cd) feed_line_losses(p_tank, mdot, ro_ox, viscosity_ox, ...
                                        roughness, pipe_length, diameter_pipe, d_inj, Cd);

delta_p_loss_fu = fzero(@(dp) dp_line_fu(P_c+dp, mdot_fu_in, 0.0005, C_d)-dp, 1e5);
delta_p_loss_ox = fzero(@(dp) dp_line_ox(P_c+dp, mdot_ox_in, 0.0012, C_d)+dp_cool(mdot_ox_in)-dp, 1e5);
p_tot_fu_in = P_c+delta_p_loss_fu                            % [Pa]
p_tot_ox_in = P_c+delta_p_loss_ox                            % [Pa]

%% Nominal injector orifices
C_d_fu = 0.7;                                                % [-]
C_d_ox = 0.89;                                               % [-]
delta_p_inj = 0.2858*P_c;                                    % [Pa]
d_inj_fu = sqrt(4*mdot_fu_in/(C_d_fu*sqrt(2*delta_p_inj*ro_fu))/pi)  % [m]
d_inj_ox = sqrt(4*mdot_ox_in/(C_d_fu*sqrt(2*delta_p_inj*ro_ox))/pi)  % [m]

%% Monte Carlo sampling
N = 100;                                                     % samples per orifice
sigma = 60e-6;                                               % diameter tolerance [m]
d_fu_samples = normrnd(d_inj_fu, sigma, [1, N]);
d_ox_samples = normrnd(d_inj_ox, sigma, [1, N]);
idx_fu = randperm(N, N);
idx_ox = randperm(N, N);

n_cases = N*N;
T_mat = zeros(n_cases,1);
T_avg = zeros(n_cases,1);
sigma_T = zeros(n_cases,1);
solver_options = optimoptions('fsolve', 'Display', 'off');

for a = 1:N
    for b = 1:N
        n = (a-1)*N + b;
        d_fu = d_fu_samples(idx_fu(a));
        d_ox = d_ox_samples(idx_ox(b));

        % Unknowns x = [P_c, mdot_fu, mdot_ox] at ignition
        balance = @(x) [x(1) - c_star*(x(2)+x(3))/A_t;
                        x(1) + dp_line_fu(p_tot_fu_in, x(2), d_fu, C_d_fu) - p_tot_fu_in;
                        c_star*(x(2)+x(3))/A_t + dp_line_ox(p_tot_ox_in, x(3), d_ox, C_d_ox) ...
                        + dp_cool(x(3)) - p_tot_ox_in];
        x_new = fsolve(balance, [P_c, mdot_fu_in, mdot_ox_in], solver_options);
        P_c_n = x_new(1);
        mdot_n = x_new(2) + x_new(3);

        % Thrust with frozen gas properties
        exit_pressure_eq = @(z) exp_ratio-1/(((gamma+1)/2)^(1/(gamma-1))*(z/P_c_n)^(1/gamma)*...
                                sqrt(((gamma+1)/(gamma-1))*(1-(z/P_c_n)^((gamma-1)/gamma))));
        P_e_n = fzero(exit_pressure_eq, 0.003*P_c_n);
        v_e_n = sqrt((2*gamma/(gamma-1))*(R/m_mol)*T_c*(1-(P_e_n/P_c_n)^((gamma-1)/gamma)));
        T_mat(n) = lambda_Bell*mdot_n*v_e_n + P_e_n*A_e;                      % [N]
        T_avg(n) = mean(T_mat(1:n));
        sigma_T(n) = std(T_mat(1:n));
    end
end
fprintf('\nMonte Carlo: mean thrust %.2f N, standard deviation %.2f N (%d cases)\n\n', ...
        T_avg(end), sigma_T(end), n_cases);

%% Plots
population = 0:n_cases-1;
figure()
plot(population, T_avg, 'r')
hold on
plot(population, T_avg(end)*ones(1,n_cases), '--k')
hold off
title('Mean Thrust')
xlabel('Population')
ylabel('T [N]')
legend('', 'Mean Value')
grid minor

figure()
plot(population, sigma_T, 'r')
title('Standard Deviation \sigma_{T}')
xlabel('Population')
ylabel('\sigma_{T} [N]')
grid minor
