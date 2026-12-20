function f = moody(ed, Re)
%MOODY Darcy friction factor from the Colebrook equation (Moody chart).
%
%   f = MOODY(ed, Re) with ed = relative roughness (epsilon/diameter) and
%   Re = Reynolds number. Laminar flow (Re < 2000) uses f = 64/Re.
%
%   Adapted from moody.m by G. Recktenwald, "Numerical Methods with MATLAB"
%   (NMM toolbox). The deprecated inline() call was replaced by an
%   anonymous function; the algorithm is unchanged.

if Re < 0
    error('Reynolds number = %f cannot be negative', Re);
elseif Re < 2000
    f = 64/Re;                                   % laminar flow
    return
end
if ed > 0.05
    warning('epsilon/diameter ratio = %f is not on Moody chart', ed);
end

% Colebrook equation, solved with fzero. The initial guess comes from the
% Haaland equation (White, eq. 6.64a).
colebrook = @(f) 1.0/sqrt(f) + 2.0*log10(ed/3.7 + 2.51/(Re*sqrt(f)));
f_guess = 1/(1.8*log10(6.9/Re + (ed/3.7)^1.11))^2;
f = fzero(colebrook, f_guess, optimset('TolX', 5e-6, 'Display', 'off'));

if f < 0
    error('Friction factor = %f, but cannot be negative', f);
end
end
