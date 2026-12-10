function u_sc = forward_ring(m, M, k, h, rho, N, t, wave_type, a, L, N_2, X1, X2)
% FORWARD_RING
%
% Evaluates the forward scattering model for the four-parameter annular
% scatterer used in the nonlinear inversion study.
%
% The parameter vector
%       m = [c1, c2, s_r, s_q]
% defines a ring-shaped contrast function through MAKE_RING, which is then
% passed to DIRECT_PROBLEM to generate synthetic scattered-field data.
%
% This routine provides the nonlinear mapping
%       d = g(m)
% used in the least-squares inversion.
%
% INPUTS:
%   m           annular-scatterer parameter vector
%   M           Neumann-series truncation level
%   k           acoustic wavenumber
%   h           waveguide height
%   rho         periodization half-width
%   N           computational grid resolution
%   t           receiver-line location
%   wave_type   "plane" or "point"
%   a           source parameter
%   q           scattering potential
%   L           number of illuminations
%   N_2         number of receiver samples
%   X1, X2      computational mesh
%
% OUTPUT
%   u_sc        predicted scattered-field measurements
%
% USED BY:
%   - fit_ring_nls.m
%   - reconstruction_study.m
%   - recon_test.m
%
% NOTES
% This routine acts as the forward operator g(m) in the nonlinear
% least-squares formulation discussed in the paper.

    % construct contrast model from parameter vector
    q = make_ring(X1, X2, m, h);

    % generate scattered-field data for the resulting object
    [u_sc, ~, ~, ~] = direct_problem(M, k, h, rho, N, t, wave_type, a, q, L, N_2);
end