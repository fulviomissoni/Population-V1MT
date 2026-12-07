function [pop_resp_V1MT, v_CM, v_max] = DecodeMxHat( ...
    pop_resp, param, sigma_r, sigma_t, K, max_iteration, logistic_slope, logistic_centre)
%DECODEMXHAT Competitive localization via Mexican-hat filtering in neural space

%% normalise pop_resp for having weights for CM decoding
% Normalize pop_resp to ensure weights for CM decoding
pop_resp = pop_resp / sum(pop_resp(:));
%% Parameters
% th = 2e-2;
th = 1e-15;
theta_cell_OUT = 0:pi/param.n_orient:pi-pi/param.n_orient;

n_orient = param.n_orient;
n_vel = numel(param.pref_vel);

%% ================= INTERPOLATION (unchanged) =================
[tt_nd, xx_nd] = ndgrid(theta_cell_OUT, param.pref_vel);

tt_fine = linspace(min(theta_cell_OUT), max(theta_cell_OUT), 100);
xx_fine = linspace(min(param.pref_vel), max(param.pref_vel), 100);
[tt_interp, xx_interp] = ndgrid(tt_fine, xx_fine);

pop_resp_interp = interp2(xx_nd, tt_nd, pop_resp, xx_interp, tt_interp, 'cubic');

% tt_interp_adj = tt_interp + pi*(xx_interp < 0);
% xx_interp_adj = abs(xx_interp);



%% ================= MEXICAN HAT (FIXED) =================
% Neural grid (orientation × velocity)
[TH1, V1] = ndgrid(theta_cell_OUT, param.pref_vel);
[TH2, V2] = ndgrid(theta_cell_OUT, param.pref_vel);

TH1 = TH1(:);  V1 = V1(:);
TH2 = TH2(:);  V2 = V2(:);

% --- circular orientation distance (π-periodic) ---
dtheta = abs(TH1 - TH2');
dtheta = min(dtheta, pi - dtheta);

% --- velocity distance ---
dvel = abs(V1 - V2');

% --- squared distance in NEURAL space ---
D2 = (dvel.^2) / sigma_r^2 + (dtheta.^2) / sigma_t^2;

% --- Mexican hat (Difference of Gaussians) ---
Exc = exp(-D2/2);
Inh = (1/K^2) * exp(-D2/(2*K^2));
MX = Exc - Inh;

%Max number of recurrency iteration
%     max_iteration = 10;
sze = size(squeeze(pop_resp(:,:)));

% logistic_centre = M*logistic_centre;
% for i=1:size(pop_resp,1)
    % tmp = pop_resp_BioGautama;
    tmp = pop_resp;
    %organize population responses
    pop_resp_V1MT(:,:,1) = pop_resp;
    for indResp = 2:max_iteration
        % Iterative Mexican-hat filtering with logistic contrast enhancement
        CT = reshape(tmp,sze(1)*sze(2),1);
        CT(CT<th) = 0;                          % hard threshold (noise removal)
        M = max(CT,[],'all');
        if M > 0
            CT = M./(1+exp(-logistic_slope*(CT-M*logistic_centre))); % logistic enhancement
        end
        CT = MX*CT;                             % center-surround (Mexican hat) filtering
        pop_resp_V1MT(:,:,indResp) = reshape(CT,sze);
        tmp = CT;
    end
pop_resp_V1MT = reshape(pop_resp_V1MT,param.n_orient,numel(param.pref_vel),max_iteration);

% --- centro di massa nello spazio interpolato ---
% M = sum(subPopResp_interp(:));

v_CM(1) = sum(sum(subPopResp_interp .* ...
           (xx_interp .* cos(tt_interp)))) ./ sum(sum(subPopResp_interp));

v_CM(2) = sum(sum(subPopResp_interp .* ...
           (xx_interp .* sin(tt_interp)))) ./ sum(sum(subPopResp_interp));

[~, max_ind] = max(subPopResp_interp(:));
[row_max, col_max] = ind2sub(size(subPopResp_interp), max_ind);

v_max(1) = xx_interp(row_max,col_max) * cos(tt_interp(row_max,col_max));
v_max(2) = xx_interp(row_max,col_max) * sin(tt_interp(row_max,col_max));

end
