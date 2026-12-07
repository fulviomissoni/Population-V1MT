function param = set_orient_pooling(param, sigma_orient)
% SET_ORIENT_POOLING  Set Gaussian orientation-pooling weights on param.
%   param = set_orient_pooling(param, sigma_orient) computes the 8-channel
%   Gaussian weighting w_o for the given sigma and stores it (normalized)
%   in param.orient_weighting, along with param.sigma_orient.

x   = linspace(1, param.n_orient, 100);
x_8 = round(linspace(1, 100, param.n_orient));
w_o = exp(-(x(x_8)-(1:param.n_orient)').^2 ./ (2*sigma_orient^2));
param.orient_weighting = w_o ./ sum(w_o(:));
param.sigma_orient     = sigma_orient;

end
