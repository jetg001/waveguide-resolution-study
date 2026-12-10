function coeffs = p_F(x, N1, N2, rho, h)
% P_F
%
% Computes the forward spectral transform used in the periodized
% Lippmann-Schwinger solver. 
%
% The transform combines:
%   - a discrete cosine transform (DCT) in x2,
%   - a Fourier transform in x1,
% together with the normalization required by the periodized waveguide
% formulation.
%
% This operator maps a field from physical space into the spectral basis
% used to diagonalize the periodized integral operator.
%
% INPUTS:
%   x       field values on the computational grid
%   N1      number of Fourier modes
%   N2      number of cosine modes
%   rho     half-width of the periodization region
%   h       height of waveguide
% 
% OUTPUTS:
%   coeffs  spectral coefficients
%
% NOTES:
% This routine is used in conjunction with p_iF, which implements the
% inverse transform.
%
% Developed during the 2025 SUMaR REU Project on direct and inverse
% scattering in acoustic waveguides.
%
% Documentation revised for MATH/PHGN 598B Final Project.

    % apply normalized spectral transform
    coeffs = sqrt(2*rho)*N2/(N1*sqrt(h))*F1(dct(x).',N1,N2).';
end

function y = F1(x,N1,N2)
% F1
%
% Internal helper routine used by P_F.
%
% Applies the Fourier-transform component of the periodized spectral
% transform.

    y = zeros(N1,N2);
    M = ones(N2,1)*exp(-2*pi*sqrt(-1)*(1-N1/2)*(1:N1)/N1);
    u = fft(x.*M.');
    Q = ones(N2,1)*exp(-2*pi*sqrt(-1)*(((1-N1/2)*(1:N1)+N1^2/4-1))/N1);
    y = u.*Q.';
end