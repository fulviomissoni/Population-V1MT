% DataAnalysisPlaidSimulations_with_differentSeeds — decode activity across noise seeds.
% Loads all seed files from SIMULATIONS/PlaidAnalysis/Noise/ and plots
% angle/velocity error aggregated over seeds.

clear variables; close all
addpath FUNCTIONS

list = dir('SIMULATIONS\PlaidAnalysis\Noise\');
num_seeds = numel(list) - 2;

dec = struct();
dec.K               = 2;
dec.logistic_slope  = 2;
dec.logistic_centre = 0.2;
dec.max_iteration   = 3;
weight_mode = 2;

for jj = 1:num_seeds
    str = "SimulationTot_Noise_NormEffect_20250806_210923_Seed_";
    load(strcat("SIMULATIONS\PlaidAnalysis\Noise\", str, num2str(jj), ".mat"))

    data  = cat(5, totsim{1,:});
    stim  = squeeze(cat(4, totsim{2,:}));
    param = squeeze(cat(4, totsim{3,:}));

    norm_param_sigma = cat(1, param.sigma_orient);
    sze = size(data);
    numTestedPopParameters = sze(5);

    TotTestedGrat  = cat(1, stim.theta_g);
    TestedGrat_1   = unique(TotTestedGrat(:,1));
    TestedGrat_2   = unique(TotTestedGrat(:,2));
    TotTestedVGrat = cat(1, stim.vgrat);
    TotTestedDiff  = diff(cat(1, stim.c), [], 2);
    TestedDiff     = unique(TotTestedDiff);

    data_reshaped = reshape(data, [sze(1:end-2), numel(TestedGrat_1), numel(TestedGrat_2), ...
        numel(TestedDiff), numTestedPopParameters]);
    sze_reshaped  = size(data_reshaped);
    data_reshaped = reshape(data_reshaped, [sze_reshaped(1:3), prod(sze_reshaped(4:5)), sze_reshaped(6:end)]);

    theta_cell_OUT = 0:pi/param(1).n_orient:pi-pi/param(1).n_orient;
    [xx, tt] = meshgrid(param(1).pref_vel, theta_cell_OUT);

    W = permute(repmat(weightingfunctions(xx, tt), 1, 1, 1, prod(sze_reshaped(4:5)), ...
        sze_reshaped(6), sze_reshaped(7)), [1, 2, 4, 5, 6, 3]);

    for ii = 1:prod(sze_reshaped(4:5))
        e_1(:,:,ii,:,:) = squeeze(data_reshaped(1,:,:,ii,:,:));
        e_2(:,:,ii,:,:) = squeeze(data_reshaped(2,:,:,ii,:,:));
        w = squeeze(W(:,:,ii,:,:,:));
        pop_resp_odd(:,:,ii,:,:,:)  = getpopresponse(w, e_1(:,:,ii,:,:));
        pop_resp_even(:,:,ii,:,:,:) = getpopresponse(w, e_2(:,:,ii,:,:));
    end

    sigma_r = param(1).pref_vel(end) - param(1).pref_vel(end-1);
    sigma_t = pi/8;

    sze_pop  = size(pop_resp_even);
    num_cond = prod(sze_pop(3:end));

    for ii = 1:num_cond
        [~, vx(jj,ii), vy(jj,ii)] = DecodeMxHat( ...
            squeeze(pop_resp_even(:,:,ii)), param(1), ...
            sigma_r, sigma_t, dec.K, dec.max_iteration, ...
            dec.logistic_slope, dec.logistic_centre);
    end
end

%% Plot aggregated over seeds
vx = reshape(vx, [num_seeds, sze_pop(3:end)]);
vy = reshape(vy, [num_seeds, sze_pop(3:end)]);
gradientMap = jet(numel(norm_param_sigma));

v   = sqrt(vx.^2 + vy.^2);
ori = atan2(vy, vx);

for ii = 1:size(ori, 2)
    figure
    for jj = 1:num_seeds
        subplot(2,1,1); hold on
        estim = squeeze(ori(jj, ii, :, :, weight_mode));
        true  = repmat(stim(1,1).truetheta, size(estim,1), size(estim,2));
        scatter(TestedDiff, abs(rad2deg(angdiff(estim, true))), 'filled', ...
            'MarkerFaceAlpha', 0.4, 'MarkerEdgeColor', 'none', 'Color', gradientMap)
        plot(TestedDiff, abs(rad2deg(angdiff(estim, true))))
        legend(string(norm_param_sigma)); colororder(gradientMap)
        ylim([0, 150]); grid on; title('angle error')

        estim = squeeze(v(jj, ii, :, :, weight_mode));
        true  = repmat(stim(1,1).vpld, size(estim,1), size(estim,2));
        subplot(2,1,2); hold on
        scatter(TestedDiff, abs(true-estim), 'filled', ...
            'MarkerFaceAlpha', 0.4, 'MarkerEdgeColor', 'none', 'Color', gradientMap)
        plot(TestedDiff, abs(true-estim))
        legend(string(norm_param_sigma)); colororder(gradientMap)
        title('velocity error'); grid on; ylim([0, 1.7])
    end
end
