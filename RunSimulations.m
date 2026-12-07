% RunSimulations — main simulation script for Population-V1MT
% Runs three simulation blocks:
%   1. Clean type-II plaids across contrast differences
%   2. Noisy plaids (10 random seeds)
%   3. Moving RDS
% Results are saved to SIMULATIONS/ as .mat files.

clear; clc; close all
addpath FUNCTIONS

%% POPULATION INIT — all parameters from centralized config
param = config();

% Stimulus grid: grating orientations relative to plaid direction
theta_grat1 = param.truetheta + deg2rad(30);
theta_grat2 = param.truetheta + deg2rad(linspace(-45, 80, 4));
[tgrat(:,1), tgrat(:,2)] = meshgrid(theta_grat1, theta_grat2);

diff_c = param.diff_c;

dt  = datetime('now');
str = char(dt, 'yyyyMMdd_HHmmss');

sigma_orient_vals = [.25, 1, 10];   % orientation pooling widths to test

%% 1. POP RESPONSE TO TYPE II PLAID (no noise)
param.norm_param = [1e-17, 1];      % near-linear normalization
param.num_or_ch_pooled = 8;
totsim = cell(3, numel(sigma_orient_vals));

for i = 1:numel(sigma_orient_vals)
    tic
    stim = initPlaidStimulus(param.truetheta, [tgrat(:,1), tgrat(:,2)], ...
        param.vplaid, diff_c(:), param.spat_freq, param.filter_sample, 0, 'disp', 0);

    param = set_orient_pooling(param, sigma_orient_vals(i));

    [e, param] = motionPopV1MT(param, stim);
    totsim{1,i} = e;
    totsim{2,i} = stim;
    totsim{3,i} = param;
    toc
    disp(['NoNoise simulation ', num2str(i), ' finished'])
end

mypath = 'SIMULATIONS\PlaidAnalysis\New\NoNoise\';
save([mypath, 'SimulationTot_NormEffect', str], 'totsim')

%% 2. POP RESPONSE TO PLAID II WITH NOISE (10 seeds)
param.norm_param = [1, 1];          % full divisive normalization
totsim = cell(3, numel(sigma_orient_vals));

for j = 1:10
    for i = 1:numel(sigma_orient_vals)
        tic
        rng(j)
        stim = initPlaidStimulus(param.truetheta, [tgrat(:,1), tgrat(:,2)], ...
            param.vplaid, diff_c(:), param.spat_freq, param.filter_sample, 0, ...
            'type', "plaid_noise", 'sigma_noise', .05, 'disp', 0);

        param = set_orient_pooling(param, sigma_orient_vals(i));

        [e, param] = motionPopV1MT(param, stim);
        totsim{1,i} = e;
        totsim{2,i} = stim;
        totsim{3,i} = param;
        toc
        disp(['Noise simulation ', num2str(i), ' Seed ', num2str(j), ' finished'])
    end
    mypath = 'SIMULATIONS\PlaidAnalysis\New\Noise\';
    save([mypath, 'SimulationTot_Noise_NormEffect_', str, '_Seed_', num2str(j)], 'totsim')
end

%% 3. POP RESPONSE TO MOVING RDS
stim = makeRDSStimulus(0, param.vplaid, param, 'dur', 43);

param.norm_param       = [0, 1];
param.num_or_ch_pooled = 1;
totsim = cell(3, 1);

[e, param] = motionPopV1MT(param, stim);
totsim{1,1} = e;
totsim{2,1} = stim;
totsim{3,1} = param;

mypath = 'SIMULATIONS\RDSAnalysis\';
save([mypath, 'SimulationTot_NormEffect', str], 'totsim')
disp('RDS simulation finished')
