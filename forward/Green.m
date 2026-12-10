function G = Green(x1, x2, y1, y2, k, h)
% GREEN
%
% Evaluates the waveguide Green's function using a truncated modal
% expansion.
%
% The Green's function is the fundamental solution appearing in the
% Lippmann-Schwinger formulation of the direct scattering problem and
% satisfies
%       (Delta + k^2)G(x,y) = -delta(x-y)
% together with Neumann boundary conditions and the outgoing modal
% radiation condition.
%
% Numerically, the infinite modal expansion is truncated to N_modes terms.
%
% This routine is used by:
%   - direct_problem.m
%   - forward_ring.m
%
% NOTES:
% Truncation should be chosen sufficiently large that additional modes do
% not change the computed field appreciably.
%
% INPUTS:
%   x1, x2    observation point coordinates
%   y1, y2    source point coordinates
%   k         acoustic wavenumber
%   h         waveguide height
%
% OUTPUTS:
%   G         approximation of the waveguide Green's function
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.

    % initialize Green's function
    G_val = 0;

    % truncated modal expansion
    N_modes = max(50, floor(k*h/pi)+10);

    for n = 0:N_modes
        beta_n = beta(n, k, h);
        theta_x2 = theta(n, h, x2);
        theta_y2 = theta(n, h, y2);
        G_val = G_val - exp(1i.*beta_n.*abs(x1-y1))/(2i.*beta_n).*theta_x2.*theta_y2;
    end

    G = G_val;
end