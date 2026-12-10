function theta_n_x = theta(n, h, x2)
% THETA
%
% Evaluates the normalized Neumann waveguide eigenfunction
%       theta_n(x2)
% associated with mode n.
%
% The set {theta_n} forms an orthonormal basis of L^2(0,h) and provides the
% transverse component of the modal expansion used throughout the waveguide
% formulation.
%
% The functions theta_n form the transverse basis used in:
%   - incident fields
%   - Green's functions
%   - imaging kernels
%   - modal radiation conditions
%
% INPUTS:
%   n         waveguide mode index
%   h         height of waveguide
%   x2        transverse coordinate(s)
%
% OUTPUT
%   theta_n_x eigenfunction evaluated at x2
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.
    
    % compute waveguide eigenfunction
    if n == 0
        theta_n_x = sqrt(1/h);
    else
        theta_n_x = sqrt(2/h).*cos(n*pi/h.*x2);
    end
end