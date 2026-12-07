% CheckSimulations — load saved simulations, apply MT weighting, decode, plot.
% Reads .mat files from SIMULATIONS/PlaidAnalysis/New/NoNoise/ and produces
% angle-error and velocity-error plots vs. contrast difference.

clear variables; close all
addpath FUNCTIONS

folder2check = "NoNoise";
folder = dir(strcat("SIMULATIONS\PlaidAnalysis\New\", folder2check));
totFile = numel(folder) - 2;
weight_mode = 1;

% Decoding parameters
dec = struct();
dec.K               = 2;
dec.logistic_slope  = 2;
dec.logistic_centre = 0.2;
dec.max_iteration   = 3;

for numFile = 1:totFile
    load(strcat("SIMULATIONS\PlaidAnalysis\New\", folder2check, "\", folder(numFile+2).name))

    data  = cat(5, totsim{1,:});
    stim  = squeeze(cat(4, totsim{2,:}));
    param = squeeze(cat(4, totsim{3,:}));

    num_diff_c        = unique(cat(1, param.diff_c));
    norm_param_sigma  = cat(1, param.sigma_orient);

    sze = size(data);
    numTestedPopParameters = sze(5);

    % Stim tested parameters
    TotTestedGrat  = cat(1, stim.theta_g);
    TestedGrat_1   = unique(TotTestedGrat(:,1));
    TestedGrat_2   = unique(TotTestedGrat(:,2));
    TotTestedVGrat = cat(1, stim.vgrat);
    TotTestedDiff  = diff(cat(1, stim.c), [], 2);
    TestedDiff     = unique(TotTestedDiff);

    TotTestedGrat  = reshape(TotTestedGrat, [numel(TestedGrat_1), numel(TestedGrat_2), numel(TestedDiff), numTestedPopParameters, 2]);
    TotTestedVGrat = reshape(TotTestedVGrat, [numel(TestedGrat_1), numel(TestedGrat_2), numel(TestedDiff), numTestedPopParameters, 2]);
    TotTestedDiff  = reshape(TotTestedDiff, [numel(TestedGrat_1), numel(TestedGrat_2), numel(TestedDiff), numTestedPopParameters]);

    data_reshaped = reshape(data, [sze(1:end-2), numel(TestedGrat_1), numel(TestedGrat_2), numel(TestedDiff), numTestedPopParameters]);

    testedTrueThetaPlaid = unique(stim(1).truetheta);
    testedVplaid         = unique(stim(1).vpld);

    sze_reshaped   = size(data_reshaped);
    data_reshaped  = reshape(data_reshaped, [sze_reshaped(1:3), prod(sze_reshaped(4:5)), sze_reshaped(6:end)]);
    theta_cell_OUT = 0:pi/param(1).n_orient:pi-pi/param(1).n_orient;
    [xx, tt]       = meshgrid(param(1).pref_vel, theta_cell_OUT);

    % MT weighting models
    W = permute(repmat(weightingfunctions(xx, tt), 1, 1, 1, prod(sze_reshaped(4:5)), sze_reshaped(6), sze_reshaped(7)), [1, 2, 4, 5, 6, 3]);

    for ii = 1:prod(sze_reshaped(4:5))
        e_1(:,:,ii,:,:) = squeeze(data_reshaped(1,:,:,ii,:,:));
        e_2(:,:,ii,:,:) = squeeze(data_reshaped(2,:,:,ii,:,:));
        w = squeeze(W(:,:,ii,:,:,:));
        pop_resp_odd(:,:,ii,:,:,:)  = getpopresponse(w, e_1(:,:,ii,:,:));
        pop_resp_even(:,:,ii,:,:,:) = getpopresponse(w, e_2(:,:,ii,:,:));
    end

    %% Decode activity
    sigma_r = param(1).pref_vel(end) - param(1).pref_vel(end-1);
    sigma_t = pi/8;

    sze_pop  = size(pop_resp_even);
    num_cond = prod(sze_pop(3:end));

    for ii = 1:num_cond
        [PR_decoded(:,:,:,ii), vx(ii), vy(ii)] = DecodeMxHat( ...
            squeeze(pop_resp_even(:,:,ii)), param(1), ...
            sigma_r, sigma_t, dec.K, dec.max_iteration, ...
            dec.logistic_slope, dec.logistic_centre);
    end
    PR_decoded = reshape(PR_decoded, [sze_pop(1), sze_pop(2), dec.max_iteration, sze_pop(3:end)]);

    figure(6)
    t = popresponse_tiled(cat(3, reshape(squeeze(e_2(:,:,4,:,3)), [sze_pop(1:2), 1, sze_pop(4)]), ...
        squeeze(PR_decoded(:,:,:,4,:,3,weight_mode))), param(1).pref_vel);

    vx = reshape(vx, sze_pop(3:end));
    vy = reshape(vy, sze_pop(3:end));
    gradientMap = jet(numel(norm_param_sigma));

    v   = sqrt(vx.^2 + vy.^2);
    ori = atan2(vy, vx);
    ori(ori < 0) = ori(ori < 0) + 2*pi;

    true_theta_normalized = stim(1,1).truetheta + pi/2;
    if true_theta_normalized < 0, true_theta_normalized = true_theta_normalized + 2*pi; end

    for ii = 1:size(ori,1)
        figure(ii)
        subplot(2,1,1); hold on
        estim = squeeze(ori(ii,:,:,weight_mode));
        true  = repmat(true_theta_normalized, size(estim,1), size(estim,2));
        ang_error = abs(rad2deg(angdiff(estim, true)));
        scatter(TestedDiff, ang_error, 'filled', 'MarkerFaceAlpha', 0.4, ...
            'MarkerEdgeColor', 'none', 'Color', gradientMap);
        plot(TestedDiff, ang_error)
        legend(string(norm_param_sigma)); colororder(gradientMap)
        grid on; title('angle error'); ylabel('[deg]'); xlabel('[delta-contrast]')

        estim = squeeze(v(ii,:,:,weight_mode));
        true  = repmat(stim(1,1).vpld, size(estim,1), size(estim,2));
        subplot(2,1,2); hold on
        scatter(TestedDiff, abs(true-estim), 'filled', 'MarkerFaceAlpha', 0.4, ...
            'MarkerEdgeColor', 'none', 'Color', gradientMap);
        plot(TestedDiff, abs(true-estim))
        legend(string(norm_param_sigma)); colororder(gradientMap)
        title('velocity error'); grid on; ylabel('[pix/frames]'); xlabel('[delta-contrast]')
    end
end
