function [u_sc_l, X1, X2, x_2] = direct_problem(M, k, h, rho, N, t, wave_type, a, q, L, N_2)
% DIRECT_PROBLEM
%
% Solves the forward acoustic scattering problem in a two-dimensional
% waveguide using a periodized Lippmann-Schwinger formulation.
%
% The total field is approximated by a truncated Neumann series 
%       u = u_inc + K(u_inc) + K^2(u_inc) + ...
% where K denotes the periodized integral operator associated with the
% scattering potential q.
%
% The resulting scattered field is evaluated on the receiver line x1 = t
% and serves as the synthetic measurement data used by the imaging and
% nonlinear inversion studies.
%
% This routine is the primary forward model for:
%   - reconstruction_study.m
%   - recon_test.m
%
% INPUTS:
%   M           number of Neumann-series terms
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
%
% OUTPUTS:
%   u_sc_l      simulated scattered-field measurements
%   X1, X2      computational mesh
%   x_2         reciever coordinates
%
% ASSUMPTIONS:
% The contrast q is sufficiently small that the truncated Neumann series
% provides an accurate approximation of the total field.
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.

    % construct computational waveguide grid
    x1 = linspace(-rho, rho, N); % x1 for horizontal space of waveguide in Lamda_rho
    x2 = linspace(0, h, N); % x2 for vertical space of waveguide
    [X1, X2] = meshgrid(x1, x2); % create meshgrid of waveguide
    % modal indices used in the spectral representation
    n2 = 0:N - 1; 
    n1 = -N/2 + 1:N/2; 
    x_2 = linspace(0,h,N_2);
    
    % define inital wave parameters
    y1 = -rho; % point source for point initial wave
    y2 = h/2; % point source for point initial wave
    
    u_sc_l = zeros(L,N_2);
    
    % precompute operator eigenvalues so they can be reused for every
    % illumination
    K_tilde = eigenvalue(rho, n1, n2, k, h);
    
    for l = 1:L
        % evaluate chosen incident field
        u_initial = u_in(k, h, a, X1, X2, y1, y2, wave_type, l);
        
        % initialize Neumann-series approximation of the total field
        u_total = zeros(length(x1), length(x2)); % initialize sum
        % apply Fourier transform for first term
        F_m = p_F(u_initial, length(n1), length(n2), rho, h);
        % apply inverse Fourier transform for first term
        g = p_iF(F_m, length(n1), length(n2), rho, h);
        % add to sum
        u_total = u_total + g;
        
        % loop for sum of total wave u_total
        for m = 1:M
        
            % take Fourier transform of k^2*eigenvalue*integral*phi for
            F_m = p_F(q.*g, length(n1), length(n2), rho, h);
            % mth Neumann correction: g <- K(q*g)
            g = p_iF(k^2*K_tilde.*F_m, length(n1), length(n2), rho, h);
            % add to sum
            u_total = u_total + g;
        
        end
        
          for i = 1:N_2
            G = Green(t, x_2(i), X1, X2, k, h);
            int_t = sum(sum(G.*q.*u_total)).*2*rho/(N-1)*h/(N-1);
            u_sc_l(l,i) = k^2*int_t;
          end
    end
end