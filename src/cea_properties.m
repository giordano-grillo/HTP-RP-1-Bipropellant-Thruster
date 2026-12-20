function [Tc, cstar, cp, molar_mass] = cea_properties(P_bar, OF)
%CEA_PROPERTIES Combustion properties of HTP 87.5% / RP-1 from NASA CEA tables.
%
%   [Tc, cstar, cp, molar_mass] = CEA_PROPERTIES(P_bar, OF) interpolates
%   chamber temperature [K], characteristic velocity [m/s], frozen specific
%   heat [kJ/(kg K)] and molar mass [kg/kmol] at chamber pressure P_bar [bar]
%   and mixture ratio OF [-].
%
%   Tables: P = 10:0.5:20 bar, OF = 6:0.1:7.7 (data/cea/*.mat).
%   Outside this range griddedInterpolant extrapolates linearly.

persistent cp_int mm_int Tc_int cstar_int
if isempty(cp_int)
    data_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', 'cea');
    S_cp    = load(fullfile(data_dir, 'Cp_values.mat'));
    S_mm    = load(fullfile(data_dir, 'Molar_mass_values.mat'));
    S_Tc    = load(fullfile(data_dir, 'Tc_values.mat'));
    S_cstar = load(fullfile(data_dir, 'Cstar_values.mat'));

    P_grid  = 10:0.5:20;                                   % [bar]
    OF_grid = 6:0.1:7.7;                                   % [-]
    [P_mesh, OF_mesh] = ndgrid(P_grid, OF_grid);

    cp_int    = griddedInterpolant(P_mesh, OF_mesh, S_cp.Cp1);
    mm_int    = griddedInterpolant(P_mesh, OF_mesh, S_mm.Molar_mass);
    Tc_int    = griddedInterpolant(P_mesh, OF_mesh, S_Tc.Tc);
    cstar_int = griddedInterpolant(P_mesh, OF_mesh, S_cstar.Cstar);
end

% Argument order matters: pressure first, mixture ratio second
cp         = cp_int(P_bar, OF);
molar_mass = mm_int(P_bar, OF);
Tc         = Tc_int(P_bar, OF);
cstar      = cstar_int(P_bar, OF);
end
