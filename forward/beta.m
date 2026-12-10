function beta_n = beta(n, k, h)
% BETA
%
% Computes the longitudinal modal wavenumber 
%       beta_n = sqrt(k^2 - (n*pi/h)^2)
% associated with the nth waveguide mode.
%
% Real values correspond to propagating modes.
%
% Imaginary values correspond to evanscent modes that decay exponentially away from the
% scatterer.
%
% INPUTS:
%   n       waveguide mode index
%   k       acoustic wave number
%   h       height of waveguide
%
% OUTPUT:    
%   beta_n  longitudinal modal wavenumber
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.
    
    % compute transverse wave number
    k_n = n.*pi/h;

    % compute longitudinal wavenumber
    beta_n = sqrt(k^2 - k_n.^2);

end