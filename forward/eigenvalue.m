function K_tilde = eigenvalue(rho, n1, n2, k, h)
% EIGENVALUE
%
% Computes the spectral eigenvalues of the periodized Lippmann-Schwinger
% operator.
%
% Under the Fourier-cosine basis used by the FFT solver, the periodized
% integral operator becomes diagonal. This routine evaluates the
% corresponding diagonal entries (eigenvalues), allowing efficient
% computation of the Neumann-series solution.
%
%
% INPUTS:
%   rho       half the period of periodization block
%   n1        Fourier mode indices
%   n2        waveguide mode indices
%   k         acoustic wavenumber
%   h         height of waveguide
% 
% OUTPUTS:
%   K_tilde   spectral eigenvalues of the periodized operator
%
% NOTES:
% Separate expressions are required for:
%   1. the generic case
%       beta_n ± n1*pi/rho ~= 0
%   2. resonant cases in which one denominator vanishes.
%
% These eigenvalues are resused throughotu the Neumann-series computation
% and are therefore precomputed once per wavenumber.
%
% Used by:
%   - direct problem.m
%
% Developed during the 2025 SUMaR REU project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.
    
    % construct Fourier-cosine spectral grid
    [N1, N2] = meshgrid(n1, n2);

    beta_n2 = beta(N2, k, h);
    
    % resonance denominators appearing in the eigenvalue formulas
    I = beta_n2 + N1.*pi/rho;
    J = beta_n2 - N1.*pi/rho;

    K_tilde = zeros(size(N1));
    
    % identify generic and resonant spectral modes
    d1 = (I~=0) & (J~=0);
    d2 = I == 0;
    d3 = J == 0;
    
    % evaluate spectral eigenvalues in each regime
    K_tilde(d1) = (beta_n2(d1).^2 - (pi/rho)^2*N1(d1).^2).^(-1).*((-1).^N1(d1).*exp(1i.*beta_n2(d1)*rho) - 1);
    K_tilde(d2) = 1i./(2*beta_n2(d2)).*(rho - 1i./(beta_n2(d2) - pi*rho.*N1(d2)).*(exp(1i.*(beta_n2(d2) - pi/rho.*N1(d2)).*rho) - 1));
    K_tilde(d3) = 1i./(2*beta_n2(d3)).*(1i./(beta_n2(d3) + pi/rho.*N1(d3)).*(1 - exp(1i.*(beta_n2(d3) + pi/rho.*N1(d3)).*rho)) + rho);

end

