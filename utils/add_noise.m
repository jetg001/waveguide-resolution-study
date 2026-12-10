function [u_noisy, sigma_re] = add_noise(u_sc, noise_level)
% ADD_NOISE
%
% Adds complex Gaussian noise to simulated scattered-field data.
%
% The noise level is specified relative to the RMS magnitude of the input
% data and is scaled according to 
%       sigma_re = noise_level * ||u_sc||/sqrt(2*numel(u_sc))
% so that the real and imaginary components have equal variance.
%
% INPUTS:
%   u_sc        noise-free scattered field data
%   noise_level relative noise amplitude
%
% OUTPUTS:
%   u_noisy     noisy scattered field
%   sigma_re    standard deviation of the real noise component
%
% REPRODUCIBILITY
% Random-number seeds should be fixed before calling this routine.
%
% Used by:
%   - reconstruction_study.m
%   - recon_test.m
%
% Created for MATH/PHGN 598B Final Project.

    sigma_re = noise_level * norm(u_sc(:)) / sqrt(2 * numel(u_sc));
    noise    = sigma_re * (randn(size(u_sc)) + 1i * randn(size(u_sc)));
    u_noisy  = u_sc + noise;
end
