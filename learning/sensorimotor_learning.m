% sensorimotor_learning — learn V1→MT weights from a scalar motor teaching signal.
%
% Hypothesis: a motor channel carrying the true stimulus velocity (efference
% copy of hand movement) provides a teaching signal that shapes the V1→MT
% weights to decode plaid/RDS pattern velocity — better than sensory-only.
%
% Design:
%   sensory  c (88x1) = V1 component response (even+odd, flattened, normalized)
%   88 MT pattern neurons, neuron i pre-assigned a preferred velocity g_i
%   motor target pattern  t_i = exp(-|g_i - m|^2 / 2 sigma_m^2),  m = true (vx,vy)
%   delta rule            dw_i = eta * (t_i - y_i) * c,   y_i = w_i' c
%   decode                (vx,vy) = center-of-mass of y over the velocity grid
%
% Measured OVER TIME (every checkpoint):
%   1. functional  : angle & speed decode error on a held-out set
%   2. structural  : mean angle between each neuron's learned preferred velocity
%                    and its assigned grid g_i  (permutation-free)
%   3. contingency : same training with motor targets SHUFFLED across stimuli
%
% Run from repo root:  addpath FUNCTIONS; learning/sensorimotor_learning
% (needs MATLAB; saves to SIMULATIONS/Sensorimotor/)

clear; clc; close all
addpath FUNCTIONS
addpath learning

%% ---- Parameters ----
p = config();

n_dir      = 18;       % total directions around the circle (dense coverage helps generalization)
speed      = p.vplaid; % stimulus speed [pix/frame]
n_test     = 2;        % held-out directions
n_epochs   = 300;
checkpoint = 10;       % measure every N epochs
eta        = 1e-2;     % learning rate
sigma_m    = 1.5;      % width of motor-target Gaussian in velocity space [pix/frame]
seed       = 1;

rng(seed);

%% ---- Build stimulus set (moving RDS with known velocity) ----
all_dir = linspace(0, 2*pi, n_dir + n_test + 1); all_dir(end) = [];
train_dir = all_dir(1:end-n_test);
test_dir  = all_dir(end-n_test+1:end);

stim = makeRDSStimulus(all_dir, speed, p, 'dur', 43);

fprintf('Computing V1 population responses for %d stimuli...\n', numel(all_dir));
[e, p] = motionPopV1MT(p, stim);   % e: [2 x n_orient x n_vel x n_stim]

n_stim = size(e, 4);
n_orient = p.n_orient;
n_vel    = numel(p.pref_vel);
N        = n_orient * n_vel;      % 88 component neurons

%% Component vectors c (N x n_stim)
C = zeros(N, n_stim);
for s = 1:n_stim
    c = squeeze(e(1,:,:,s) + e(2,:,:,s));   % sum even+odd channels
    C(:,s) = c(:) / (norm(c(:)) + eps);
end

%% True motor velocity per stimulus  m_s = speed * (cos dir, sin dir)
M = speed * [cos(all_dir(:)'); sin(all_dir(:)')];   % 2 x n_stim

%% Neuron grid: preferred velocity vector g_i for each of the N neurons
theta_cell_OUT = 0:pi/n_orient:pi-pi/n_orient;
[xx, tt] = meshgrid(p.pref_vel, theta_cell_OUT);
tt = tt + pi/2 + pi*(xx < 0);      % orientation -> motion direction
xx = abs(xx);
G = [xx(:).*cos(tt(:)), xx(:).*sin(tt(:))]';   % 2 x N  (preferred velocity per neuron)

train_idx = 1:numel(train_dir);
test_idx  = numel(train_dir)+1 : n_stim;

%% ---- Training function (returns metric histories) ----
    function hist = train(Ctr, Mtr, Cte, Mte, G, eta, sigma_m, n_epochs, checkpoint, mode)
        N = size(G, 2);
        W = 0.01 * randn(N, size(Ctr,1));          % N neurons x N components
        hist.epochs = []; hist.angle = []; hist.vel = []; hist.struct = [];
        for ep = 1:n_epochs
            perm = randperm(size(Ctr,2));
            for s = perm
                c = Ctr(:,s);
                m = Mtr(:,s);                                   % shuffled by caller if mode='shuffled'
                t = exp(-sum((G - m).^2, 1) / (2*sigma_m^2));   % motor target pattern (1 x N)
                y = W * c;                                     % N x 1
                W = W + eta * (t' - y) * c';                   % delta rule
            end
            if mod(ep, checkpoint) == 0 || ep == n_epochs
                [a, v, st] = evaluate(W, Cte, Mte, G);
                hist.epochs(end+1) = ep; %#ok<AGPL>
                hist.angle(end+1)  = a;
                hist.vel(end+1)    = v;
                hist.struct(end+1) = st;
            end
        end
    end

%% ---- Evaluation: decode error + structural alignment on a stimulus set ----
    function [angle_err, vel_err, struct_err] = evaluate(W, C, M, G)
        N = size(G, 2);
        Y = W * C;                                   % N x n_stim responses
        % center-of-mass decode in velocity space
        S = sum(Y, 1) + eps;
        vx = sum(G(1,:)' .* Y, 1) ./ S;
        vy = sum(G(2,:)' .* Y, 1) ./ S;
        v   = sqrt(vx.^2 + vy.^2);
        ori = atan2(vy, vx);
        m_ori = atan2(M(2,:), M(1,:));
        angle_err = mean(abs(rad2deg(angdiff(ori, m_ori))));
        vel_err   = mean(abs(sqrt(M(1,:).^2+M(2,:).^2) - v));
        % structural: each neuron's learned preferred velocity vs assigned grid
        pref = zeros(2, N);
        for i = 1:N
            r = Y(i,:);
            if sum(r) > eps
                pref(:,i) = (M * r') / sum(r);
            else
                pref(:,i) = [0;0];
            end
        end
        ori_learned = atan2(pref(2,:), pref(1,:));
        ori_grid    = atan2(G(2,:), G(1,:));
        struct_err  = mean(abs(rad2deg(angdiff(ori_learned, ori_grid))));
    end

%% ---- Run conditions ----
fprintf('Training: CONTINGENT (motor = true velocity)...\n');
hist_cont = train(C(:,train_idx), M(:,train_idx), C(:,test_idx), M(:,test_idx), ...
    G, eta, sigma_m, n_epochs, checkpoint, 'contingent');

% Contingency control: shuffle motor targets across training stimuli
rng(seed);
M_shuf = M(:,train_idx);
M_shuf = M_shuf(:, randperm(size(M_shuf,2)));
fprintf('Training: SHUFFLED motor (contingency control)...\n');
hist_shuf = train(C(:,train_idx), M_shuf, C(:,test_idx), M(:,test_idx), ...
    G, eta, sigma_m, n_epochs, checkpoint, 'shuffled');

%% ---- Report ----
fprintf('\n=== Final metrics (contingent) ===\n');
fprintf('  angle err = %.2f deg,  speed err = %.3f,  struct = %.2f deg\n', ...
    hist_cont.angle(end), hist_cont.vel(end), hist_cont.struct(end));
fprintf('=== Final metrics (shuffled motor) ===\n');
fprintf('  angle err = %.2f deg,  speed err = %.3f,  struct = %.2f deg\n', ...
    hist_shuf.angle(end), hist_shuf.vel(end), hist_shuf.struct(end));

%% ---- Save ----
if ~exist('SIMULATIONS\Sensorimotor', 'dir'), mkdir('SIMULATIONS\Sensorimotor'); end
fname = sprintf('SIMULATIONS\\Sensorimotor\\sensorimotor_%s.mat', char(datetime('now'),'yyyyMMdd_HHmmss'));
save(fname, 'hist_cont', 'hist_shuf', 'p', 'eta', 'sigma_m', 'n_epochs');
fprintf('Saved %s\n', fname);

%% ---- Plot learning curves ----
figure('Name', 'Sensorimotor learning over time', 'Position', [100 100 1200 400])
subplot(1,3,1); hold on
plot(hist_cont.epochs, hist_cont.angle, 'b', 'LineWidth', 1.5)
plot(hist_shuf.epochs, hist_shuf.angle, 'r--', 'LineWidth', 1.5)
xlabel('epoch'); ylabel('angle error [deg]'); title('Direction decode'); legend('contingent','shuffled'); grid on

subplot(1,3,2); hold on
plot(hist_cont.epochs, hist_cont.vel, 'b', 'LineWidth', 1.5)
plot(hist_shuf.epochs, hist_shuf.vel, 'r--', 'LineWidth', 1.5)
xlabel('epoch'); ylabel('speed error [pix/frame]'); title('Speed decode'); legend('contingent','shuffled'); grid on

subplot(1,3,3); hold on
plot(hist_cont.epochs, hist_cont.struct, 'b', 'LineWidth', 1.5)
plot(hist_shuf.epochs, hist_shuf.struct, 'r--', 'LineWidth', 1.5)
xlabel('epoch'); ylabel('tuning misalignment [deg]'); title('Weight structure vs assigned grid'); legend('contingent','shuffled'); grid on
sgtitle('Sensorimotor contingency learning (scalar motor target) — over time')
