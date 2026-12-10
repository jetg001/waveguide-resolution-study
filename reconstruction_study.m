%% RECONSTRUCTION_STUDY
%
% Main numerical study for:
%   "Resolution Floors in Waveguide Imaging and the Role of Prior
%   Information"
% This script reproduces all numerical experiments reported in the paper.
%
% The study compares:
%   1. Direct reconstruction using the imaging functional I_z.
%   2. Four-parameter nonlinear least squares inversion.
%
% For each wavenumber:
%   - kernel width W(J) is measured,
%   - noisy scattering data are generated,
%   - imaging reconstructions are computed,
%   - NLS reconstructions are computed,
%   - uncertainty statistics are accumulated.
%
% REPRODUCIBILITY
%
% Random seeds are fixed using:
%   rng(1)
% and per-trial seeds:
%   rng(10000*ni + 1000*j + trial)
%
% OUTPUT:
%   results/trackB_nls_results.mat
%   figures/fig2_error_vs_J.png
%   figures/fig3_width_vs_J.png
%   figures/fig4_jacobian_spectra.png
%
% Jordan Tierney
% MATH/PHGN 598B Final Project

clear; clc; close all;
rng(1);

% Add project folders to the MATLAB path
project_root = fileparts(mfilename('fullpath'));

addpath(genpath(fullfile(project_root,'forward')));
addpath(genpath(fullfile(project_root,'inverse')));
addpath(genpath(fullfile(project_root,'analysis')));
addpath(genpath(fullfile(project_root,'utils')));

figures_dir = fullfile(project_root,'figures');
results_dir = fullfile(project_root,'results');

assert(exist('forward_ring','file') == 2, 'forward_ring.m not found.');

assert(exist('fit_ring_nls','file') == 2, 'fit_ring_nls.m not found.');

assert(exist('inverse_problem','file') == 2, 'inverse_problem.m not found.');

% Physical parameters (in waveguide length unit L_0)
h   = 4;   % waveguide height
rho = 3;   % half-width of periodization region
t   = 4;   % receiver cross-section location

% Computational parameters
M   = 20;  % Neumann-series truncation level
N   = 100; % reconstruction grid resolution
N_2 = 200; % number of receiver locations
p   = 2;   % imaging functional exponent

% Illumination
wave_type = "plane";
a   = 5;

% Study sweep
k_vals       = [4 6 8 10 12 14 16];
k_nls        = [4 8 12 16]; % subset for NLS to keep runtime ~35-55 min
noise_levels = [0.02 0.10];
n_trials_img = 20;
n_trials_nls = 3;

x1  = linspace(-t, t, N);
x2  = linspace(0, h, N);
dx2 = x2(2) - x2(1);
[X1, X2] = meshgrid(x1, x2);

% Shared truth via build_scatterer: m = [c1, c2, scale, q_scale]
% r_in = 0.3*scale, r_out = 0.6*scale, q0 = 0.2*q_scale
m_true = [0.0, 2.0, 1.0, 1.0];
q      = make_ring(X1, X2, m_true, h);

% Initial guess offset from m_true so convergence is tested
m0 = [0.20, 1.85, 1.10, 0.85];
lb = [-t/2, 0.40, 0.40, 0.20];
ub = [ t/2, h - 0.40, 2.00, 2.00];

n_tests = length(k_vals);
n_noise = length(noise_levels);
n_par   = length(m_true);

J_vals        = zeros(1, n_tests);
kernel_widths = zeros(1, n_tests);
mean_err_img  = zeros(n_noise, n_tests);
std_err_img   = zeros(n_noise, n_tests);
mean_err_nls  = NaN(n_noise, n_tests);
std_err_nls   = NaN(n_noise, n_tests);
med_s_jac     = NaN(n_noise, n_par, n_tests);
mean_m_hat    = NaN(n_noise, n_par, n_tests);
emp_std_m     = NaN(n_noise, n_par, n_tests);
mean_se_m     = NaN(n_noise, n_par, n_tests);
med_rel_res   = NaN(n_noise, n_tests);
sample_Iz     = cell(1, n_tests);
sample_q_hat  = cell(1, n_tests);

%% Numerical study
%
% Evaluate imaging and NLS performance as a function of a modal bandwidth J
% and noise level.
for j = 1:n_tests
    k = k_vals(j);
    fprintf('Running k = %.1f\n', k);

    J = floor(k * h / pi);
    J_vals(j) = J;
    L = J;

    % Resolution-kernel FWHM along x2 (in L_0)
    KJ = kernel(X1, X2, 0, h/2, k, h);
    kernel_widths(j) = kernel_width(KJ, dx2);

    % Generate one noise-free scattered field realization. All noisy trials
    % for the current wavenumber are derived from this reference solution.
    u_sc = forward_ring(m_true, M, k, h, rho, N, t, wave_type, a, L, N_2, X1, X2);

    for ni = 1:n_noise
        nl = noise_levels(ni);
        run_nls_here = ismember(k, k_nls) && (nl == 0.10 || k == 12);

        err_img = zeros(n_trials_img, 1);
        err_nls = zeros(n_trials_nls, 1);
        s_run   = zeros(n_par, n_trials_nls);
        m_run   = zeros(n_par, n_trials_nls);
        se_run  = zeros(n_par, n_trials_nls);
        res_run = zeros(n_trials_nls, 1);

        for trial = 1:n_trials_img
            rng(10000 * ni + 1000 * j + trial);
            [d, sigma_re] = add_noise(u_sc, nl);

            % Direct reconstruction with no explicit geometric prior
            I_z = inverse_problem(d, k, h, t, X1, X2, N_2, L, p);
            err_img(trial) = reconstruction_error(I_z, q);

            % Parametric inversion using the same noisy measurements. The
            % reconstruction is restricted to a four-parameter annular
            % scatterer model.
            q_hat = [];
            if run_nls_here && trial <= n_trials_nls
                [m_hat, cov_m, q_hat, s_jac, rel_res] = fit_ring_nls( ...
                    d, m0, lb, ub, M, k, h, rho, N, t, wave_type, a, L, N_2, X1, X2, sigma_re);

                err_nls(trial)   = reconstruction_error(q_hat, q);
                s_run(:, trial)  = s_jac;
                m_run(:, trial)  = m_hat(:);
                se_run(:, trial) = sqrt(diag(cov_m));
                res_run(trial)   = rel_res;
            end

            if ni == n_noise && trial == 1
                sample_Iz{j} = I_z;
                if ~isempty(q_hat)
                    sample_q_hat{j} = q_hat;
                end
            end
        end

        mean_err_img(ni, j) = mean(err_img);
        std_err_img(ni, j)  = std(err_img);

        if run_nls_here
            mean_err_nls(ni, j)  = mean(err_nls);
            std_err_nls(ni, j)   = std(err_nls);
            med_s_jac(ni, :, j)  = median(s_run, 2);
            mean_m_hat(ni, :, j) = mean(m_run, 2);
            emp_std_m(ni, :, j)  = std(m_run, 0, 2);
            mean_se_m(ni, :, j)  = mean(se_run, 2);
            med_rel_res(ni, j)   = median(res_run);
        end
    end
end

% Power-law fit W(J) = c * (h / J)^alpha for 598B scaling comparison
fit_coeffs = polyfit(log(h ./ J_vals), log(kernel_widths), 1);
alpha_fit  = fit_coeffs(1);
c_fit      = exp(fit_coeffs(2));
fprintf('Kernel FWHM fit: W(J) = %.3f * (h/J)^%.3f (dx2 = %.4f L_0)\n', ...
    c_fit, alpha_fit, dx2);

% Print physical parameter summary (formal vs. empirical std) at highest k
ni_main = n_noise;
m_last  = squeeze(mean_m_hat(ni_main, :, n_tests));
se_last = squeeze(mean_se_m(ni_main, :, n_tests));
es_last = squeeze(emp_std_m(ni_main, :, n_tests));
fprintf('k=%.1f (J=%d): c1=%.3f (formal %.3f, emp %.3f), c2=%.3f (formal %.3f, emp %.3f)\n', ...
    k_vals(n_tests), J_vals(n_tests), m_last(1), se_last(1), es_last(1), m_last(2), se_last(2), es_last(2));
fprintf('  r_in=%.3f (emp %.3f), r_out=%.3f (emp %.3f), q0=%.3f (emp %.3f)\n', ...
    0.3*m_last(3), 0.3*es_last(3), 0.6*m_last(3), 0.6*es_last(3), 0.2*m_last(4), 0.2*es_last(4));

%% Save results
%
% Store all statistics required for figure generation.
save(fullfile(results_dir,'trackB_nls_results.mat'), ...
    'J_vals', ...
    'kernel_widths', ...
    'mean_err_img', ...
    'std_err_img', ...
    'mean_err_nls', ...
    'std_err_nls', ...
    'med_s_jac', ...
    'noise_levels', ...
    'dx2', ...
    'c_fit', ...
    'alpha_fit', ...
    'h');

%% Figure regeneration
%
% The full study results have been saved.
% Figures are regenerated below from the saved MAT file so that styling and
% formatting changes do not require rerunning the full inversion study.

S = load(fullfile(results_dir,'trackB_nls_results.mat'));

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 9);
set(groot, 'defaultTextFontSize', 9);
set(groot, 'defaultLegendFontSize', 8);

col_w    = 3.4;                  % PRL single-column width (inches)
tok_sz = horzcat(18, 8);

% Distinct styles per noise level: ni=1 (2%) vs ni=2 (10%)
img_cfg(2) = struct('col', [0.00, 0.35, 0.65], 'ls', '-',  'lw', 2.2, 'mk', 'o', 'mfc', [0.00, 0.35, 0.65], 'ms', 4.5, 'alpha', 0.22);
img_cfg(1) = struct('col', [0.20, 0.72, 0.85], 'ls', '--', 'lw', 1.6, 'mk', '^', 'mfc', 'w',                  'ms', 4.5, 'alpha', 0.16);

nls_cfg(2) = struct('col', [0.80, 0.25, 0.05], 'ls', '-',  'lw', 2.2, 'mk', 's', 'mfc', [0.80, 0.25, 0.05], 'ms', 4.5, 'alpha', 0.24);
nls_cfg(1) = struct('col', [0.95, 0.65, 0.10], 'ls', '--', 'lw', 1.6, 'mk', 'd', 'mfc', 'w',                  'ms', 5.0, 'alpha', 0.18);

order =[2,1]; % draw 10% underneath, 2% on top so overlap still shows

%% Figure 2: Reconstruction error versus propagating modes
fig2 = figure('Units', 'inches', 'Position', [1, 1, col_w, 3.7], ...
    'Renderer', 'painters');
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Top panel: Imaging functional I_z
ax1 = nexttile; hold on;
yline(ax1, 1.1, ':', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
for ni = order
    pct = 100 * S.noise_levels(ni);
    plot_band(S.J_vals, S.mean_err_img(ni, :), S.std_err_img(ni, :), ...
        img_cfg(ni), sprintf('%.0f\\%% noise', pct));
end
title('Imaging functional $I_z$');
set(ax1, 'XTickLabel', []);
ylim([0, 3.4]);
lgd1 = legend('Location', 'north', 'NumColumns', 2, 'Box', 'off');
lgd1.ItemTokenSize = tok_sz;
grid on; box on;
set(ax1, 'GridAlpha', 0.2);

% Bottom panel: Parametric NLS
ax2 = nexttile; hold on;
yline(ax2, 1.1, ':', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');
for ni = order
    pct   = 100 * S.noise_levels(ni);
    valid = ~isnan(S.mean_err_nls(ni, :));
    if sum(valid) >= 2
        plot_band(S.J_vals(valid), S.mean_err_nls(ni, valid), S.std_err_nls(ni, valid), ...
            nls_cfg(ni), sprintf('%.0f\\%% noise', pct));
    elseif sum(valid) == 1
        jv = S.J_vals(valid);
        mv = S.mean_err_nls(ni, valid);
        sv = S.std_err_nls(ni, valid);
        cfg = nls_cfg(ni);
        fill([jv - 0.35, jv + 0.35, jv + 0.35, jv - 0.35], ...
            [mv - sv, mv - sv, mv + sv, mv + sv], cfg.col, ...
            'FaceAlpha', cfg.alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(jv, mv, cfg.mk, 'Color', cfg.col, 'MarkerFaceColor', cfg.mfc, ...
            'MarkerSize', cfg.ms + 1, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%.0f\\%% noise', pct));
    end
end
title('Four-parameter NLS');
xlabel('Propagating modes $J = \lfloor kh/\pi \rfloor$');
ylim([0, 1.25]);
lgd2 = legend('Location', 'northwest', 'NumColumns', 2, 'Box', 'off');
lgd2.ItemTokenSize =[18,8];
grid on; box on;
set(ax2, 'GridAlpha', 0.2);

linkaxes([ax1, ax2], 'x');
xlim(ax1, [min(S.J_vals) - 0.8, max(S.J_vals) + 0.8]);
ylabel(tl, 'Relative support error', 'Interpreter', 'latex', 'FontSize', 9);

exportgraphics(fig2, '../figures/fig2_error_vs_J.png', 'ContentType', 'vector');

%% Figure 3: Kernel width versus propagating modes
fig3 = figure('Units', 'inches', 'Position', [1, 1, col_w, 2.4], ...
    'Renderer', 'painters');
hold on;

tok_sz = horzcat(18, 8);

w_unc = S.dx2 * ones(size(S.J_vals));
plot_band(S.J_vals, S.kernel_widths, w_unc, w_cfg, 'Measured FWHM');
plot(S.J_vals, S.c_fit * (S.h ./ S.J_vals).^S.alpha_fit, '--', ...
    'Color', [0.80, 0.25, 0.05], 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Fit: $%.2f\\,(h/J)^{%.2f}$', S.c_fit, S.alpha_fit));
yline(S.dx2, ':', 'Color', [0.40, 0.40, 0.40], 'LineWidth', 1.3, ...
    'DisplayName', 'Grid spacing $\Delta x_2$');

xlabel('Propagating modes $J = \lfloor kh/\pi \rfloor$');
ylabel('Kernel FWHM $W(J)\ (L_0)$');
xlim([min(S.J_vals) - 0.8, max(S.J_vals) + 0.8]);
ylim([0, 0.95]);
lgd3 = legend('Location', 'northeast', 'Box', 'off');
lgd3.ItemTokenSize = tok_sz;
grid on; box on;
set(gca, 'GridAlpha', 0.2);

exportgraphics(fig3, '../figures/fig3_width_vs_J.png', 'ContentType', 'vector');


%% Figure 4: Jacobian singular-value spectra
fig4 = figure('Units', 'inches', 'Position', [1, 1, col_w, 2.4]);
ni_main = length(S.noise_levels);
valid_j  = ~isnan(S.med_s_jac(ni_main, 1, :));
labels_s = {'$\sigma_1$', '$\sigma_2$', '$\sigma_3$', '$\sigma_4$'};
for idx = 1:n_par
    semilogy(S.J_vals(valid_j), squeeze(S.med_s_jac(ni_main, idx, valid_j)), '-o', ...
        'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', labels_s{idx});
    hold on;
end
xlabel('Propagating modes $J = \lfloor kh/\pi \rfloor$');
ylabel('Jacobian $\sigma_i$ (units of $d/m$)');
xlim([min(J_vals(valid_j)) - 0.8, max(J_vals(valid_j)) + 0.8]);
legend('Location', 'southeast', 'NumColumns', 2, 'Box', 'off');
grid on; box on;
set(gca, 'GridAlpha', 0.2);

exportgraphics(fig4, fullfile(figures_dir, 'fig4_jacobian_spectra.png'), 'ContentType', 'vector');

function plot_band(x, mu, sig, cfg, label_str)
    x   = x(:).';
    mu  = mu(:).';
    sig = sig(:).';

    fill([x, fliplr(x)], [mu - sig, fliplr(mu + sig)], cfg.col, ...
        'FaceAlpha', cfg.alpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(x, mu, [cfg.ls, cfg.mk], 'Color', cfg.col, ...
        'MarkerFaceColor', cfg.mfc, 'MarkerEdgeColor', cfg.col, ...
        'LineWidth', cfg.lw, 'MarkerSize', cfg.ms, 'DisplayName', label_str);
end