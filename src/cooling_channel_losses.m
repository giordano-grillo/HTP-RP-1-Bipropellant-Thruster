function delta_p_cool = cooling_channel_losses(mdot, density, L_cc, L_div, L_conv, ...
                                              angle_conv, angle_div, diameter_channel, ...
                                              viscosity, roughness)
%COOLING_CHANNEL_LOSSES Pressure drop of the oxidizer in the regenerative cooling jacket.
%
%   The oxidizer flows along the chamber, the convergent and the divergent
%   section. The channel length follows the wall contour, so the convergent and
%   divergent lengths are divided by the cosine of their half-angles.
%
%   angle_conv and angle_div are half-angles in DEGREES.
%   All other inputs and the output are in SI units.

relative_roughness = roughness/diameter_channel;                        % [-]
L_channel = L_cc + L_conv/cosd(angle_conv) + L_div/cosd(angle_div);    % [m]
A_channel = 0.25*pi*diameter_channel^2;                                 % [m^2]
v_channel = mdot/(density*A_channel);                                   % [m/s]
Re = v_channel*density*diameter_channel/viscosity;                      % [-]
friction = moody(relative_roughness, Re);                               % [-]
delta_p_cool = 3*friction*density*v_channel^2*L_channel/diameter_channel; % [Pa]
end
