function err = reconstruction_error(recon, q)
% RECONSTRUCTION_ERROR
%
% Computes the relative binary support error used to compare reconstruction
% methods.
%
% Both the reconstructed image and true contrast model are converted into
% binary support masks.
%       reconstruction support : recon / max(recon) > 0.5
%       true support           : q > 0
% 
% The reported error is 
%       E = ||I_recon - I_true||_2 / ||I_true||_2
% where I_recon and I_true denote the binary support masks.
%
% This metric measures support recovery rather than amplitude recovery and
% is the quantity reported throughout the resolution and inversion studies.
%
% INPUTS:
%   recon   reconstructed image or imaging functional
%   q       true contrast model
%
% OUTPUTS:
%   err     relative support error
%
% NOTES
% The fixed threshold recon/max(recon) > 0.5 matches the definition used in
% the paper. Because the metric compares binary masks, boundary-pixel
% disagreements can contribute disproportionally to the reported error.
%
% Used by:
%   - reconstruction_study.m
%   - recon_test.m
%
% Created for MATH/PHGN 598B Final Project.

    % normalize reconstruction and true model
    recon = recon/max(recon(:));
    q_norm = q / max(q(:));

    % convert to binary support masks
    recon_bin = double(recon > 0.5);
    q_bin = double(q_norm > 0);

    % relative support error
    err = norm(recon_bin(:) - q_bin(:)) / norm(q_bin(:));
end