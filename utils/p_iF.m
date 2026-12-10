function y = p_iF(x, N1, N2, rho, h)
% P_IF
%
% Computes the inverse spectral transform used in the periodized
% Lippmann-Schwinger solver.
%
% The transform combines:
%   - an inverse Fourier transform in x1,
%   - an inverse discrete cosine transform (IDCT) in x2,
% together with the normalization required by the periodized waveguide
% formulation.
%
% This operator maps spectral coefficients back to physical space.
%
% INPUTS:
%   x       spectral coefficients
%   N1      number of Fourier modes
%   N2      number of cosine modes
%   rho     half-width of the periodization region
%   h       height of waveguide
%
% OUTPUTS:
%   y       physical-space field values
%
% NOTES
% This routine is the inverse of P_F.
%
% Developed during the 2025 SUMaR REU Project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.
    
    % apply inverse spectral transform
    y = (N1*sqrt(h))/sqrt(2*rho)/N2*iF1(idct(x).',N1,N2).';
end

function y = iF1(x,N1,N2)
% IF1
%
% Internal helper routine used by P_IF.
%
% Applies the inverse Fourier-transform component of the periodized
% spectral transform.
    y = zeros(N1,N2); 
    M = ones(N2,1)*exp(2*pi*sqrt(-1)*(1-N1/2)*(1:N1)/N1);
    u = ifft(x.*M.');
    Q = ones(N1,1)*exp(2*pi*sqrt(-1)*(((1-N1/2)*(1:N1)+N1^2/4-1))/N1);
    y = u.*Q.';
end