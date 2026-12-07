% PlotPerceptionResults — presentation figures for the perception-side results.
%
% Produces:
%   Fig 1   : the 5 MT weighting schemes (weightingfunctions) as 88x88 matrices
%   Fig 2-3 : angle / velocity decode error vs contrast, per sigma_orient (pool)
%   Fig 4-5 : angle / velocity decode error vs contrast, per weight_mode (1..5)
%   Fig 6+  : SENSORIMOTOR RESULTS (placeholder — populated when available)
%
% Run after RunSimulations.m has produced files in SIMULATIONS/PlaidAnalysis/New/NoNoise/

clear variables; close all; clc
addpath FUNCTIONS

%% Load the most recent no-noise simulation
folder = 'SIMULATIONS\PlaidAnalysis\New\NoNoise\';
d = dir([folder, '*.mat']);
[~, idx] = sort([d.datenum], 'descend');
fprintf('Loading %s\n', d(idx(1)).name);
load([folder, d(idx(1)).name])

data  = cat(5, totsim{1,:});
stim  = squeeze(cat(4, totsim{2,:}));
param = squeeze(cat(4, totsim{3,:}));

norm_param_sigma = cat(1, param.sigma_orient);   % pool widths tested
sze = size(data);
numTestedPopParameters = sze(5);

%% Reshape stimulus dimensions
TotTestedGrat  = cat(1, stim.theta_g);
TestedGrat_1   = unique(TotTestedGrat(:,1));
TestedGrat_2   = unique(TotTestedGrat(:,2));
TotTestedDiff  = diff(cat(1, stim.c), [], 2);
TestedDiff     = unique(TotTestedDiff);

data_reshaped = reshape(data, [sze(1:end-2), numel(TestedGrat_1), numel(TestedGrat_2), ...
    numel(TestedDiff), numTestedPopParameters]);
sze_reshaped  = size(data_reshaped);
data_reshaped = reshape(data_reshaped, [sze_reshaped(1:3), prod(sze_reshaped(4:5)), sze_reshaped(6:end)]);

theta_cell_OUT = 0:pi/param(1).n_orient:pi-pi/param(1).n_orient;
[xx, tt] = meshgrid(param(1).pref_vel, theta_cell_OUT);

%% Decode across all weight modes and all pool widths
n_modes = 5;
dec = struct('K', 2, 'logistic_slope', 2, 'logistic_centre', 0.2, 'max_iteration', 3);
sigma_r = param(1).pref_vel(end) - param(1).pref_vel(end-1);
sigma_t = pi/8;

% W_all: [88 x 88 x n_stim_combos x n_pool x n_modes]
W_all = permute(repmat(weightingfunctions(xx, tt), 1, 1, 1, prod(sze_reshaped(4:5)), ...
    sze_reshaped(6), n_modes), [1, 2, 4, 5, 6, 3]);

sze_pop = [sze_reshaped(1:2), prod(sze_reshaped(4:5)), sze_reshaped(6), sze_reshaped(7)];
num_cond = prod(sze_pop(3:end));

angle_err = zeros(num_cond, n_modes);
vel_err   = zeros(num_cond, n_modes);

for ii = 1:num_cond
    e_2 = squeeze(data_reshaped(2,:,:,ii,:,:));          % even channel
    for m = 1:n_modes
        w = squeeze(W_all(:,:,ii,:,:,m));
        pop_resp = getpopresponse(w, e_2);
        [~, vx, vy] = DecodeMxHat(squeeze(pop_resp), param(1), ...
            sigma_r, sigma_t, dec.K, dec.max_iteration, dec.logistic_slope, dec.logistic_centre);
        v   = sqrt(vx^2 + vy^2);
        ori = atan2(vy, vx); if ori < 0, ori = ori + 2*pi; end
        true_theta = stim(1,1).truetheta + pi/2; if true_theta < 0, true_theta = true_theta + 2*pi; end
        angle_err(ii, m) = abs(rad2deg(angdiff(ori, true_theta)));
        vel_err(ii, m)   = abs(stim(1,1).vpld - v);
    end
end

% Reshape errors: [stim_combo, pool(sigma_orient), mode]
angle_err = reshape(angle_err, [sze_pop(3:end), n_modes]);
vel_err   = reshape(vel_err,   [sze_pop(3:end), n_modes]);

gradientMap = jet(numel(norm_param_sigma));
modeColors  = lines(n_modes);

%% FIG 1 — weighting schemes
figure('Name', 'MT weighting schemes', 'Position', [100 100 1400 250])
labels = {'1: Gaussian envelope', '2: Cosine (opponent)', '3: Cosine env.', '4: Gabor env.', '5: Raw diff'};
for m = 1:n_modes
    subplot(1, n_modes, m)
    imagesc(squeeze(W_all(:,:,1,1,1,m))); axis image
    title(labels{m}, 'Interpreter', 'none'); xlabel('presynaptic'); ylabel('postsynaptic')
end
sgtitle('Analytic MT weighting schemes (88 x 88)')

%% FIG 2-3 — effect of normalization pool (sigma_orient) on decoding, weight_mode 1
mode = 1;
figure('Name', 'Effect of normalization pool', 'Position', [100 100 700 800])
subplot(2,1,1); hold on
for i = 1:numel(norm_param_sigma)
    plot(TestedDiff, squeeze(angle_err(:,i,mode)), 'Color', gradientMap(i,:), 'LineWidth', 1.5)
end
xlabel('delta-contrast'); ylabel('angle error [deg]'); title('Direction error vs contrast (weight mode 1)')
legend(string(norm_param_sigma), 'Location', 'best'); grid on

subplot(2,1,2); hold on
for i = 1:numel(norm_param_sigma)
    plot(TestedDiff, squeeze(vel_err(:,i,mode)), 'Color', gradientMap(i,:), 'LineWidth', 1.5)
end
xlabel('delta-contrast'); ylabel('speed error [pix/frame]'); title('Speed error vs contrast (weight mode 1)')
legend(string(norm_param_sigma), 'Location', 'best'); grid on
sgtitle(sprintf('Effect of orientation pooling (sigma_orient) — legend = sigma'))

%% FIG 4-5 — comparison across weighting schemes, fixed pool (largest sigma = full pool)
pool = numel(norm_param_sigma);   % sigma_orient = 10 (all channels pooled)
figure('Name', 'Weighting scheme comparison', 'Position', [850 100 700 800])
subplot(2,1,1); hold on
for m = 1:n_modes
    plot(TestedDiff, squeeze(angle_err(:,pool,m)), 'Color', modeColors(m,:), 'LineWidth', 1.5)
end
xlabel('delta-contrast'); ylabel('angle error [deg]'); title(sprintf('Direction error vs contrast (pool = sigma %.2g)', norm_param_sigma(pool)))
legend(labels, 'Location', 'best', 'Interpreter', 'none'); grid on

subplot(2,1,2); hold on
for m = 1:n_modes
    plot(TestedDiff, squeeze(vel_err(:,pool,m)), 'Color', modeColors(m,:), 'LineWidth', 1.5)
end
xlabel('delta-contrast'); ylabel('speed error [pix/frame]'); title(sprintf('Speed error vs contrast (pool = sigma %.2g)', norm_param_sigma(pool)))
legend(labels, 'Location', 'best', 'Interpreter', 'none'); grid on
sgtitle('Comparison of weighting schemes')

%% FIG 6+ — SENSORIMOTOR RESULTS (placeholder)
% When learning/sensorimotor_learning.m has run, it saves a .mat with fields:
%   epochs, angle_err_history, vel_err_history, struct_history, contingency_*
% into SIMULATIONS/Sensorimotor/. This section loads and plots them if present.
smFolder = 'SIMULATIONS\Sensorimotor\';
if exist(smFolder, 'dir') && ~isempty(dir([smFolder, '*.mat']))
    dsm = dir([smFolder, '*.mat']);
    [~, i] = sort([dsm.datenum], 'descend');
    load([smFolder, dsm(i).name])
    figure('Name', 'Sensorimotor learning over time', 'Position', [100 500 1300 400])
    subplot(1,3,1); hold on
    plot(hist_cont.epochs, hist_cont.angle, 'b', 'LineWidth', 1.5)
    plot(hist_shuf.epochs, hist_shuf.angle, 'r--', 'LineWidth', 1.5)
    xlabel('epoch'); ylabel('angle error [deg]'); title('Direction decode over training')
    legend('contingent motor', 'shuffled motor'); grid on
    subplot(1,3,2); hold on
    plot(hist_cont.epochs, hist_cont.vel, 'b', 'LineWidth', 1.5)
    plot(hist_shuf.epochs, hist_shuf.vel, 'r--', 'LineWidth', 1.5)
    xlabel('epoch'); ylabel('speed error [pix/frame]'); title('Speed decode over training')
    legend('contingent motor', 'shuffled motor'); grid on
    subplot(1,3,3); hold on
    plot(hist_cont.epochs, hist_cont.struct, 'b', 'LineWidth', 1.5)
    plot(hist_shuf.epochs, hist_shuf.struct, 'r--', 'LineWidth', 1.5)
    xlabel('epoch'); ylabel('tuning misalignment [deg]'); title('Weight structure vs assigned grid')
    legend('contingent motor', 'shuffled motor'); grid on
    sgtitle('Sensorimotor contingency learning (scalar motor target)')
    fprintf('Sensorimotor results plotted from %s\n', dsm(i).name);
else
    figure('Name', 'Sensorimotor results (pending)');
    axis off
    text(0.5, 0.5, {'SENSORIMOTOR RESULTS — pending', ...
        'Run learning/sensorimotor_learning.m to populate this figure', ...
        '(learning curves: decode error + weight structure over epochs)'}, ...
        'HorizontalAlignment', 'center', 'FontSize', 12)
    fprintf('Sensorimotor results not yet available — run learning/sensorimotor_learning.m\n');
end
