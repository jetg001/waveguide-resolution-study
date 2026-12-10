function v = stack_complex(z)
% STACK_COMPLEX
%
% Converts a complex-valued array into a real-valued vector by stacking the
% real and imaginary components.
%
% Given a complex vector z, the output is 
%       v = [real(z); imag(z)].
% This representation is required by MATLAB optimization routines such as
% lsqnonlin, which operate on real-valued residual vectors.
%
% INPUT:
%   z   complex-valued array
%
% OUTPUT:
%   v   stacked real-valued vector
%
% Used by:
%   - fit_ring_nls.m
%   - recon_test.m
%
% Created for MATH/PHGN 598B Final Project.

    z = z(:);
    v = [real(z); imag(z)];
end