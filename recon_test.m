%% RECON_TEST
%
% Single-wavenumber validation experiment.
%
% Performs a complete forward solve, imaging reconstruction, and nonlinear
% least-squares inversion for 
%       k = 12
%       J = 15
% The resulting outputs are used to generate Figure 1 of the paper.
%
% This script provides:
%   - validation of the inversion workflow,
%   - representative reconstruction examples,
%   - uncertainty diagnostics,
%   - Jacobian conditioning information.
%
% Random seed:
%       rng(1)
%
% OUTPUT:
%   figures/fig1_reconstructions.png
%
% Jordan Tierney
% MATH/PHGN 598B Final Project

clear; clc; close all;
rng(1);
figures_dir = '../figures';

% Physical parameters (in waveguide length unit L_0)
h   = 4;
rho = 3;
t   = 4;

% Computational parameters
M   = 20;
N   = 100;
N_2 = 200;
p   = 2;

% Illumination
wave_type = "plane";
a   = 5;

% Single test point
k = 12;
J = floor(k * h / pi);
L = J;
noise_level = 0.10;

x1  = linspace(-t, t, N);
x2  = linspace(0, h, N);
dx2 = x2(2) - x2(1);
[X1, X2] = meshgrid(x1, x2);

% 1. Truth via build_scatterer: m = [c1, c2, scale, q_scale]
m_true = [0.0, 2.0, 1.0, 1.0];
q      = make_ring(X1, X2, m_true, h);

% 2. Kernel FWHM
KJ = kernel(X1, X2, 0, h/2, k, h);
W  = kernel_width(KJ, dx2);

% 3. Shared data: d = g(m_true) + i.i.d. complex Gaussian noise
tic;
u_sc = forward_ring(m_true, M, k, h, rho, N, t, wave_type, a, L, N_2, X1, X2);
t_fwd = toc;
[d, sigma_re] = add_noise(u_sc, noise_level);

% 4. Imaging functional
I_z     = inverse_problem(d, k, h, t, X1, X2, N_2, L, p);
err_img = reconstruction_error(I_z, q);

% 5. 4-parameter NLS on the same d
m0 = [0.20, 1.85, 1.10, 0.85];
lb = [-t/2, 0.40, 0.40, 0.20];
ub = [ t/2, h - 0.40, 2.00, 2.00];

res_fun = @(m) stack_complex( ...
    forward_ring(m, M, k, h, rho, N, t, wave_type, a, L, N_2, X1, X2) - d);

opts = optimoptions('lsqnonlin', ...
    'Algorithm', 'trust-region-reflective', ...
    'FiniteDifferenceStepSize', 3e-2, ...
    'MaxIterations', 8, ...
    'StepTolerance', 1e-3, ...
    'FunctionTolerance', 1e-3, ...
    'Display', 'iter');

tic;
[m_hat, ~, res_final, ~, ~, ~, Jac] = lsqnonlin(res_fun, m0, lb, ub, opts);
t_nls = toc;

q_hat   = make_ring(X1, X2, m_hat, h);
err_nls = reconstruction_error(q_hat, q);

J_dense = full(Jac);
s_jac   = svd(J_dense, 'econ');
cov_m   = (sigma_re^2) * pinv(J_dense' * J_dense);
se_m    = sqrt(diag(cov_m)).';
rel_res = norm(res_final) / norm(stack_complex(d));

fprintf('\n--- Single-k test (k = %.1f, J = %d) ---\n', k, J);
fprintf('max(q) = %.3f | max|u_sc| = %.3e\n', max(q(:)), max(abs(u_sc(:))));
fprintf('1 forward call: %.2f s | NLS: %.1f s | est full sweep: %.1f min\n', ...
    t_fwd, t_nls, (t_nls * 2 * 3 * 7) / 60);
fprintf('W = %.3f L_0 (dx2 = %.4f L_0, h/J = %.3f L_0)\n', W, dx2, h/J);
fprintf('Support error: imaging = %.3f | NLS = %.3f\n', err_img, err_nls);
fprintf('Relative residual = %.3f (target ~ %.3f)\n', rel_res, noise_level);
fprintf('c1    = %.3f +- %.3f L_0 (true 0.000)\n', m_hat(1), se_m(1));
fprintf('c2    = %.3f +- %.3f L_0 (true 2.000)\n', m_hat(2), se_m(2));
fprintf('r_in  = %.3f +- %.3f L_0 (true 0.300)\n', 0.3*m_hat(3), 0.3*se_m(3));
fprintf('r_out = %.3f +- %.3f L_0 (true 0.600)\n', 0.6*m_hat(3), 0.6*se_m(3));
fprintf('q0    = %.3f +- %.3f     (true 0.200)\n', 0.2*m_hat(4), 0.2*se_m(4));
fprintf('Jacobian singular values: %s\n', num2str(s_jac.', '%.2e '));
%%

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 9);
set(groot, 'defaultTextFontSize', 9);
set(groot, 'defaultLegendFontSize', 8);

col_w = 3.4;
q_clim = [0, max(q(:))];

fig = figure('Units', 'inches', 'Position', [1, 1, col_w, 5.2]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile;
imagesc(x1, x2, q); axis xy image; clim(q_clim);
cb = colorbar; cb.TickLabelInterpreter = 'latex';
set(ax1, 'XTickLabel', []);
ylabel('$x_2\ (L_0)$');
title('True contrast $q$');

ax2 = nexttile;
imagesc(x1, x2, I_z); axis xy image;
cb = colorbar; cb.TickLabelInterpreter = 'latex';
set(ax2, 'XTickLabel', []);
ylabel('$x_2\ (L_0)$');
title(sprintf('Imaging functional $I_z$ ($J = %d$)', J));

nexttile;
imagesc(x1, x2, q_hat); axis xy image; clim(q_clim);
cb = colorbar; cb.TickLabelInterpreter = 'latex';
xlabel('$x_1\ (L_0)$');
ylabel('$x_2\ (L_0)$');
title(sprintf('NLS ring fit ($J = %d$, rel.\\ res.\\ $= %.3f$)', ...
    J, rel_res));

exportgraphics(fig, fullfile(figures_dir, 'fig1_reconstructions.png'), 'ContentType', 'vector');
