% RunSimulationsTuningCurves — tuning-curve variant of the main simulation.
% Same pipeline as RunSimulations.m but tests velocity/orientation tuning
% curves instead of a contrast sweep.

clear; clc; close all
addpath FUNCTIONS

%% POPULATION INIT
param = config();
param.diff_c = linspace(.25, .75, 11);
diff_c = param.diff_c;

theta_grat1 = param.truetheta + deg2rad(30);
theta_grat2 = param.truetheta + deg2rad(linspace(-45, 80, 4));
[tgrat(:,1), tgrat(:,2)] = meshgrid(theta_grat1, theta_grat2);

dt  = datetime('now');
str = char(dt, 'yyyyMMdd_HHmmss');

sigma_orient_vals = [.25, 1, 10];

%% 1. CLEAN PLAIDS
param.norm_param = [1e-17, 1];
param.num_or_ch_pooled = 8;
totsim = cell(3, numel(sigma_orient_vals));

for i = 1:numel(sigma_orient_vals)
    tic
    stim = initPlaidStimulus(param.truetheta, [tgrat(:,1), tgrat(:,2)], ...
        param.vplaid, diff_c(:), param.spat_freq, param.filter_sample, 0, 'disp', 0);
    param = set_orient_pooling(param, sigma_orient_vals(i));
    [e, param] = motionPopV1MT(param, stim);
    totsim{1,i} = e; totsim{2,i} = stim; totsim{3,i} = param;
    toc
    disp(['NoNoise simulation ', num2str(i), ' finished'])
end
save(['SIMULATIONS\PlaidAnalysis\New\NoNoise\SimulationTot_NormEffect', str], 'totsim')

%% 2. NOISY PLAIDS (10 seeds)
param.norm_param = [1, 1];
totsim = cell(3, numel(sigma_orient_vals));
for j = 1:10
    for i = 1:numel(sigma_orient_vals)
        tic
        rng(j)
        stim = initPlaidStimulus(param.truetheta, [tgrat(:,1), tgrat(:,2)], ...
            param.vplaid, diff_c(:), param.spat_freq, param.filter_sample, 0, ...
            'type', "plaid_noise", 'sigma_noise', .25, 'disp', 0);
        param = set_orient_pooling(param, sigma_orient_vals(i));
        [e, param] = motionPopV1MT(param, stim);
        totsim{1,i} = e; totsim{2,i} = stim; totsim{3,i} = param;
        toc
        disp(['Noise simulation ', num2str(i), ' Seed ', num2str(j), ' finished'])
    end
    save(['SIMULATIONS\PlaidAnalysis\New\Noise\SimulationTot_Noise_NormEffect_', str, ...
        '_Seed_', num2str(j)], 'totsim')
end

%% 3. MOVING RDS — tuning curves across velocity and direction
[tt, vv] = meshgrid(linspace(0, pi, param.n_orient), param.pref_vel*2);
stim = makeRDSStimulus(tt(:), vv(:), param, 'dur', 127);

param.norm_param       = [1, 1];
param                  = set_orient_pooling(param, 10);  % pool over all orientations
totsim = cell(3, 1);

[e, param] = motionPopV1MT(param, stim);
totsim{1,1} = e; totsim{2,1} = stim; totsim{3,1} = param;

save(['SIMULATIONS\RDSAnalysis\SimulationTot_NormEffect', str], 'totsim')
disp('RDS tuning-curve simulation finished')
