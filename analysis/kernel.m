function KJ = kernel(Z1, Z2, y1, y2, k, h)
% KERNEL
%
% Computes the truncated modal kernel K_J(z,y) associated with the
% waveguide imaging functional.
%
% The kernel is defined by 
%       K_J(z,y) = Σ_{n=0}^J (exp(i*beta_n*(z1-y1)) / (4*beta_n)) 
%                               *theta_n(z2)*theta_n(y2)
% where
%       beta_n = sqrt(k^2 - (n*pi/h)^2).
% The number of propagating modes is 
%       J = floor(k*h/pi).
%
% This kernel plays the role of a point-spread function for the imaging
% method. The width of its central peak determines the achievable
% reconstruction resolution.
%
% INPUTS:
%   Z1, Z2  reconstruction grid coordinates
%   y1, y2  reference point
%   k       acoustic wavenumber
%   h       height of waveguide
%
% OUTPUTS:
%   KJ      truncated modal kernel evaluated on the grid
%
% Created for MATH/PHGN 598B Final Project.

    % number of propagating modes
    J = floor(k*h/pi);

    % initialize kernel
    KJ = zeros(size(Z1));

    % modal expansion
    for n = 0:J
        beta_n   = beta(n, k, h);
        theta_z2 = theta(n, h, Z2);
        theta_y2 = theta(n, h, y2);

        KJ = KJ + exp(1i*beta_n.*(Z1-y1))./(4*beta_n).*theta_z2.*theta_y2;
    end
end