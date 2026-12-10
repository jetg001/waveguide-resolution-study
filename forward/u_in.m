function u_inc = u_in(k, h, a, x1, x2, y1, y2, wave_type, n)
% U_IN
%
% Evaluates the incident field used to illuminate the waveguide.
%
% Two source types are supported:
%   1. Plane-wave using the nth waveguide mode
%       u_inc(x) = exp(i*beta_n(x1-a))*theta_n(x2)
%   2. Point-source illumination represented by a truncated modal expansion
%   of the waveguide Green's function.
%
% This routine provides the forcing term for the direct scattering problem
% and is used when generating synthetic scattered-field data.
%
% INPUTS
%   k         acoustic wavenumber
%   h         height of waveguide
%   a         source location for plane-wave illumination
%   x1,x2     computational grid coordinates
%   y1, y2    point-source location
%   wave_type type of incident field: "plane" or "point"
%   n         waveguide mode index
%
% OUTPUT
%   u_inc     incident field evaluated on the computational grid
%
% NOTES
% Plane-wave illumination is used throughout the final project experiments,
% while point'source excitation is retaines for compatibility with the
% original REU framework.
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.

    % initalize incident-field array
    u_inc = zeros(size(x1));

    % construct the requested incident-field model
    switch wave_type

        % nth waveguide mode propagating in the positive x1 direction
        case "plane"

            beta_n = beta(n, k, h);
            theta_x2 = theta(n, h, x2);
            u_inc = exp(1i .* beta_n .* (x1 - a)) .* theta_x2;

        % truncated modal representation of a point source
        case "point"

            N_modes = floor(k*h/pi) + 20;

            for l = 0:N_modes
                beta_l = beta(l, k, h);
                theta_x2 = theta(l, h, x2);
                theta_y2 = theta(l, h, y2);

                u_inc = u_inc - exp(1i .* beta_l .* abs(x1 - y1)) ./ (2i .* beta_l) .* theta_x2 .* theta_y2;
            end

        % neither option chosen -> throw error
        otherwise

            error('Unknown wave type: %s', wave_type);

    end

end
