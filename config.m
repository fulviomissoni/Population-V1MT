function param = config()
% CONFIG  Centralized parameter configuration for the Population-V1MT model.
%   param = config() returns the standard param struct used by all
%   simulation and analysis scripts. Override individual fields after
%   calling config() as needed, e.g.:
%       param = config();
%       param.diff_c = linspace(.005,.95,11);

%% Spatial filters
param.spatial_filt  = 'FILTERS/New/Gt43B0.0210f0.063.mat'; % 43x43 Gabor filters
param.spat_freq     = 0.063;        % spatial frequency [cycle/pix]
param.samples       = 127;          % stimulus dimension [pix]
param.filter_sample = 43;           % filter size [pix]
param.n_orient      = 8;            % number of orientation channels

%% Temporal filter
param.temp_filt = 'gabor';          % 'gabor' | 'exp_decay' | 'adelson_bergen'

%% Preferred velocities
% max velocity = 1/(2*k0) (Nyquist); 11 evenly spaced values in [-vmax, vmax]
param.pref_vel = linspace(-1,1,11) * round(1/2 * 1/param.spat_freq);

%% Normalization
param.norm_param        = [1e-17, 1];  % [alpha1, alpha2]: C1/(a1 + a2*pool)
                                       % if alpha1 < 0, use percentile mode:
                                       %   a1 = prctile(S, -alpha1*100)
param.sigma_pool        = 3;           % spatial pooling sigma
param.num_or_ch_pooled  = 8;           % orientation channels pooled in normalization

%% Orientation pooling (Gaussian weighting across channels)
param.sigma_orient = 10;               % sigma of orientation pooling Gaussian
x   = linspace(1, param.n_orient, 100);
x_8 = round(linspace(1, 100, param.n_orient));
w_o = exp(-(x(x_8)-(1:param.n_orient)').^2 ./ (2*param.sigma_orient^2));
param.orient_weighting = w_o ./ sum(w_o(:));

%% Contrast sweep (default; override per-experiment)
param.diff_c = linspace(.005, .95, 11);

%% Plaid stimulus defaults
param.vplaid    = 6.4;                 % plaid speed [pix/frame]
param.truetheta = deg2rad(30);         % plaid direction [rad]

%% Stimulus defaults — consumed by the stimulus factories
% (initPlaidStimulus.m, makeRDSStimulus.m). These are knobs, not built
% stimulus structs: each script builds its own stim array from these.
param.stim = struct( ...
    'type',        'plaid', ...        % default stimulus type
    'dur',         128, ...            % stimulus duration [frames]
    'disp',        0, ...              % 1 = animate the stimulus
    'mode',        1, ...              % plaid generation mode (1 = analytic)
    'alpha',       0.5, ...            % blend of the two gratings
    'sigma_noise', 0, ...              % RDS noise amplitude (plaid_noise)
    'k_gauss',     0);                 % Gaussian blur level (0 = none)

end
