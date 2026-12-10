function q = make_ring(X1, X2, m, h)
% MAKE_RING
%
% Constructs the annular scatterer model used throughout the nonlinear
% inversion experiments.
%
% The parameter vector
%       m = [c1, c2, s_r, s_q]
% controls:
%   c1      horizontal center location
%   c2      vertical center location
%   s_r     radius scaling factor
%   s_q     contrast scaling factor
% The reference annulus has
%   r_in  = 0.3 L_0
%   r_out = 0.6 L_0
%   q0    = 0.2
% and is transformed according to m before being evaluated on the
% computational grid.
%
% INPUTS:
%   X1, X2  computational grid coordinates
%   m       ring parameter vector
%   h       waveguide height
%
% OUTPUT:
%   q       contrast function evaluated on the grid
%
% NOTES
% This parameterization defines the prior model used by the nonlinear
% least-squares inversion.
%
% Used by:
%   - forward_ring.m
%   - fit_ring_nls.m
%   - recon_test.m
% 
% Created for MATH/PHGN 598B Final Project.

    X1_map = (X1 - m(1)) / m(3);
    X2_map = 2.0 + (X2 - m(2)) / m(3);
    q = m(4) * build_scatterer(X1_map, X2_map, "ring", h);
end