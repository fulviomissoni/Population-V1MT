function stim = makeRDSStimulus(truetheta, vstim, param, varargin)
% MAKERDSSTIMULUS  Build a moving-RDS stimulus definition (single struct).
%
%   stim = makeRDSStimulus(truetheta, vstim, param) returns ONE struct with
%   vector fields truetheta/vstim (the layout motionPopV1MT expects for
%   'RDS_moving': it loops over 1:length(stim.truetheta)). Scalars are
%   broadcast to the length of the other input. dur/disp default to
%   param.stim; override with name-value:
%
%       stim = makeRDSStimulus(dirs, speeds, param, 'dur', 43, 'disp', 0);
%
% OUTPUT fields: type, truetheta (1 x n), vstim (1 x n), dur, disp

    p = inputParser;
    addParameter(p, 'dur',  param.stim.dur,  @(x) isscalar(x) && x > 0);
    addParameter(p, 'disp', param.stim.disp, @(x) isscalar(x) && (x == 0 || x == 1));
    parse(p, varargin{:});

    truetheta = truetheta(:)';
    vstim     = vstim(:)';
    n = max(numel(truetheta), numel(vstim));
    if numel(truetheta) == 1, truetheta = repmat(truetheta, 1, n); end
    if numel(vstim)     == 1, vstim     = repmat(vstim, 1, n); end
    if numel(truetheta) ~= n || numel(vstim) ~= n
        error('truetheta and vstim must be scalars or equal-length vectors.');
    end

    stim = struct();
    stim.type      = 'RDS_moving';
    stim.truetheta = truetheta;      % directions [rad], 1 x n
    stim.vstim     = vstim;          % speeds [pix/frame], 1 x n
    stim.dur       = p.Results.dur;
    stim.disp      = p.Results.disp;
end
