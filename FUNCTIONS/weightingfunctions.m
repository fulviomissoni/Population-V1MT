function W = weightingfunctions(xx,tt)
% WEIGHTINGFUNCTIONS  MT-like weighting matrices for population decoding.
%   W = weightingfunctions(xx, tt) returns W of size [N, N, 5] where N =
%   numel(xx) (= n_orient * n_vel). Five weighting schemes are computed:
%     1: Gaussian envelope on velocity-orientation difference
%     2: Cosine with sign flip for negative-velocity neurons (opponent coding)
%     3: Cosine envelope (opponent model)
%     4: Gabor envelope (Gaussian * cosine)
%     5: Raw velocity-orientation difference

sigma = 0.25;
sigmaGabor = sigma;

xx = xx(:);
tt = tt(:);
N = numel(xx);

W = zeros(N, N, 5);

% Split indices: negative-velocity neurons vs non-negative-velocity neurons.
% Orientation channels span [0, pi); the complementary half is encoded by
% negative velocities, hence the sign flip in scheme 2.
neg = xx < 0;          % logical index of negative-velocity neurons
pos = ~neg;            % logical index of non-negative-velocity neurons

W(:,:,1) = exp( ...
    -(xx.*cos(tt-tt') - xx').^2 ./ (2*sigma.^2));   % Gaussian envelope

W(neg,pos,2) = -cos(tt(neg)-tt(pos)');               % opponent: neg vs pos
W(pos,pos,2) =  cos(tt(pos)-tt(pos)');
W(neg,neg,2) =  cos(tt(neg)-tt(neg)');
W(pos,neg,2) = -cos(tt(pos)-tt(neg)');

W(:,:,3) = cos(xx.*cos(tt'-tt) - xx');               % cosine envelope
W(:,:,4) = exp(-(xx.*cos(tt'-tt) - xx').^2./(2*sigmaGabor.^2)) .* ...
    cos(2*pi*1./(4*xx').*(xx.*cos(tt'-tt) - xx'));   % Gabor envelope
W(:,:,5) = (xx.*cos(tt-tt') - xx');                  % raw difference

W(isnan(W)) = 0;

