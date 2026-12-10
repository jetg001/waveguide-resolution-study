function width = kernel_width(KJ, dx2)
% KERNEL_WIDTH
%
% Computes an estimate of the full width at half maximum (FWHM) of the
% central peak of the imaging kernel.
%
% The FWHM provides a quantitative measure of the resolution: smaller
% widths correspond to sharper focusing and improved localization
% capability.
%
% INPUTS:
%   KJ      imaging kernel
%   dx2
%
% OUTPUTS:
%   width   full width at half maximum
%
% Created for MATH 598B Final Project.

    % normalize kernel
    KJ = abs(KJ);
    KJ = KJ/max(KJ(:));

    % extract central profile
    profile = KJ(:,round(end/2));
    [~, i_peak] = max(profile);

    i_left = i_peak;

    while i_left > 1 && profile(i_left - 1) >= 0.5
        i_left = i_left - 1;
    end

    i_right = i_peak;
    while i_right < length(profile) && profile(i_right + 1) >= 0.5
        i_right = i_right + 1;
    end

    width = (i_right - i_left) * dx2;
end
