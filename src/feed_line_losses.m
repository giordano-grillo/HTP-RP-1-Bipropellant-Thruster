function delta_p_loss = feed_line_losses(p_tank, mdot, density, viscosity, ...
                                         roughness, pipe_length, diameter_pipe, ...
                                         diameter_inj, C_d)
%FEED_LINE_LOSSES Total pressure drop between a propellant tank and the chamber.
%
%   delta_p_loss = FEED_LINE_LOSSES(p_tank, mdot, density, viscosity, roughness,
%                  pipe_length, diameter_pipe, diameter_inj, C_d)
%
%   Contributions:
%     - distributed losses in the feed pipe (Darcy-Weisbach, Colebrook friction)
%     - concentrated losses, assumed equal to 10% of the tank pressure
%     - injector pressure drop (single orifice, discharge coefficient C_d)
%     - dynamic pressure in the feed pipe
%     - open/close valve and check valve, interpolated from catalogue
%       pressure-drop curves (water data, mass flow in kg/s, drop in bar)
%
%   All inputs and the output are in SI units.

g0 = 9.807;                                                             % [m/s^2]
area_pipe = pi*diameter_pipe^2/4;                                       % [m^2]
area_inj  = pi*diameter_inj^2/4;                                        % [m^2]

% Open/close valve: catalogue pressure drop [bar] vs mass flow [kg/s]
valve_mdot = [0.00165 0.0022 0.00275 0.0033 0.00385 0.0044 0.00495 0.00714];
valve_dp   = [0.0414  0.0621 0.0965  0.124  0.172   0.207  0.262   0.297];
open_close_valve = griddedInterpolant(valve_mdot, valve_dp);

% Check valve: catalogue pressure drop [bar] vs mass flow [kg/s]
check_mdot = [0      0.0055 0.0110 0.0165 0.0203];
check_dp   = [0.0345 0.0690 0.1034 0.1241 0.1379];
check_valve = griddedInterpolant(check_mdot, check_dp);

% Distributed losses (Darcy-Weisbach)
relative_roughness = roughness/diameter_pipe;                           % [-]
Re = 4*mdot/(pi*diameter_pipe*viscosity);                               % [-]
friction = moody(relative_roughness, Re);                               % [-]
v = mdot/(density*area_pipe);                                           % [m/s]
head_loss = friction*(pipe_length/diameter_pipe)*v^2/(2*g0);            % [m]
delta_p_distributed = density*g0*head_loss;                             % [Pa]

% Concentrated losses: assumed 10% of the tank pressure
delta_p_concentrated = 0.1*p_tank;                                      % [Pa]

delta_p_pipes = delta_p_concentrated + delta_p_distributed;             % [Pa]
delta_p_inj   = (1/(2*density))*(mdot/(C_d*area_inj))^2;                % [Pa]
delta_p_dyn   = density/2*v^2;                                          % [Pa]
delta_p_valve = open_close_valve(mdot)*1e5;                             % [Pa]
delta_p_check = check_valve(mdot)*1e5;                                  % [Pa]

delta_p_loss = delta_p_pipes + delta_p_inj + delta_p_dyn + ...
               delta_p_valve + delta_p_check;                          % [Pa]
end
