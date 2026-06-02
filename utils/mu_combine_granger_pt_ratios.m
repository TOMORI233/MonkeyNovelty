function resComb = mu_combine_granger_pt_ratios(resRatios, opts)
%MU_COMBINE_GRANGER_PT_RATIOS Combine ratio-level permutation GC results.
%
% resRatios{i}.dGC_obs  : nChanCmb x nFWin x nTWin
% resRatios{i}.dGC_perm : nChanCmb x nFWin x nTWin x nPerm
%
% This version is robust to MATLAB's trailing singleton dimension collapse.
%
% Recommended use:
%   resRatios = {res104, res106, res108};
%   resComb = mu_combine_granger_pt_ratios(resRatios);

arguments
    resRatios cell
    opts.weights = "equal"
    opts.keepPerm (1,1) logical = true
end

%% Remove empty entries, if any
valid = ~cellfun(@isempty, resRatios);
resRatios = resRatios(valid);

nRatio = numel(resRatios);

if nRatio < 2
    error("At least two valid ratios are required for ratio combination.");
end

%% Explicit 3-D observed size
sz0 = getObsSize3_(resRatios{1});
nChanCmb = sz0(1);
nFWin    = sz0(2);
nTWin    = sz0(3);

%% Get permutation number robustly
nPerm0 = getNPerm_(resRatios{1}.dGC_perm, sz0);

%% Check dimensions
for i = 1:nRatio

    szThis = getObsSize3_(resRatios{i});

    if ~isequal(szThis, sz0)
        error("dGC_obs size mismatch at ratio %d. Expected [%s], got [%s].", ...
            i, num2str(sz0), num2str(szThis));
    end

    nPermThis = getNPerm_(resRatios{i}.dGC_perm, sz0);

    if nPermThis ~= nPerm0
        error("nPerm mismatch at ratio %d. Expected %d, got %d.", ...
            i, nPerm0, nPermThis);
    end
end

%% weights
if ischar(opts.weights) || isstring(opts.weights)
    switch string(opts.weights)
        case "equal"
            w = ones(nRatio, 1);
        otherwise
            error("Unknown opts.weights.");
    end
else
    w = opts.weights(:);

    if numel(w) ~= nRatio
        error("opts.weights must have length equal to number of valid ratios.");
    end
end

if any(~isfinite(w)) || all(w == 0)
    error("opts.weights must contain finite nonzero values.");
end

w = w ./ sum(w);

%% combine observed dGC
dGC_obs_comb = zeros(sz0, "like", resRatios{1}.dGC_obs);

for i = 1:nRatio
    tmpObs = getObs3_(resRatios{i}.dGC_obs, sz0);
    dGC_obs_comb = dGC_obs_comb + w(i) .* tmpObs;
end

dGC_obs_comb = reshape(dGC_obs_comb, sz0);

%% combine permutation null
dGC_perm_comb = zeros([sz0, nPerm0], "like", resRatios{1}.dGC_perm);

for iperm = 1:nPerm0

    tmp = zeros(sz0, "like", resRatios{1}.dGC_obs);

    for i = 1:nRatio
        tmpPerm = getPermSlice3_(resRatios{i}.dGC_perm, iperm, sz0);
        tmp = tmp + w(i) .* tmpPerm;
    end

    % Important: force RHS to nChanCmb x nFWin x nTWin
    dGC_perm_comb(:, :, :, iperm) = reshape(tmp, sz0);
end

%% p values
p_right = (1 + sum(dGC_perm_comb >= dGC_obs_comb, 4)) ./ (nPerm0 + 1);
p_left  = (1 + sum(dGC_perm_comb <= dGC_obs_comb, 4)) ./ (nPerm0 + 1);
p_both  = min(1, 2 .* min(p_left, p_right));

p_right = reshape(p_right, sz0);
p_left  = reshape(p_left,  sz0);
p_both  = reshape(p_both,  sz0);

%% output
resComb = struct();

resComb.dGC_obs = reshape(dGC_obs_comb, sz0);
resComb.p_right = p_right;
resComb.p_left  = p_left;
resComb.p_both  = p_both;

if opts.keepPerm
    resComb.dGC_perm = dGC_perm_comb;
end

resComb.weights = w;
resComb.nRatio = nRatio;
resComb.nperm = nPerm0;
resComb.outSize = sz0;

fieldsToCopy = ["freq", "time", "frange", "trange", "dimord", ...
                "chancmbtype", "diffDefinition", ...
                "pRightDefinition", "pLeftDefinition", "pBothDefinition", ...
                "channelcmb"];

for fn = fieldsToCopy
    if isfield(resRatios{1}, fn)
        resComb.(fn) = resRatios{1}.(fn);
    end
end

end

%% ========================================================================
function sz0 = getObsSize3_(resOrArray)
%GETOBSSIZE3_ Get intended 3-D size of dGC_obs.
%
% Uses explicit size(A,dim) to avoid MATLAB trailing singleton collapse.

if isstruct(resOrArray)
    A = resOrArray.dGC_obs;
else
    A = resOrArray;
end

sz0 = [size(A, 1), size(A, 2), size(A, 3)];

end

%% ========================================================================
function A3 = getObs3_(A, sz0)
%GETOBS3_ Return observed dGC as nChanCmb x nFWin x nTWin.

if numel(A) ~= prod(sz0)
    error("dGC_obs element number mismatch. Expected %d elements, got %d.", ...
        prod(sz0), numel(A));
end

A3 = reshape(A, sz0);

end

%% ========================================================================
function nPerm = getNPerm_(P, sz0)
%GETNPERM_ Robustly infer nPerm from dGC_perm.
%
% Normal form:
%   nChanCmb x nFWin x nTWin x nPerm
%
% Common collapsed form when nTWin = 1:
%   nChanCmb x nFWin x nPerm
%
% Extreme squeezed form when nFWin = 1 and nTWin = 1:
%   nChanCmb x nPerm

nChanCmb = sz0(1);
nFWin    = sz0(2);
nTWin    = sz0(3);

if size(P, 1) ~= nChanCmb
    error("dGC_perm channel dimension mismatch. Expected %d, got %d.", ...
        nChanCmb, size(P, 1));
end

% Normal 4-D case, including nTWin = 1.
if ndims(P) >= 4
    if size(P, 2) ~= nFWin || size(P, 3) ~= nTWin
        error("dGC_perm spatial size mismatch. Expected [%d %d %d], got [%d %d %d].", ...
            nChanCmb, nFWin, nTWin, size(P,1), size(P,2), size(P,3));
    end

    nPerm = size(P, 4);
    return;
end

% Collapsed 3-D case:
%   nChanCmb x nFWin x nPerm, when nTWin = 1
if ndims(P) == 3 && nTWin == 1
    if size(P, 2) ~= nFWin
        error("dGC_perm fwin dimension mismatch. Expected %d, got %d.", ...
            nFWin, size(P, 2));
    end

    nPerm = size(P, 3);
    return;
end

% Extreme squeezed 2-D case:
%   nChanCmb x nPerm, when nFWin = 1 and nTWin = 1
if ismatrix(P) && nFWin == 1 && nTWin == 1
    nPerm = size(P, 2);
    return;
end

error("Cannot infer nPerm from dGC_perm with size [%s] and expected obs size [%s].", ...
    num2str(size(P)), num2str(sz0));

end

%% ========================================================================
function S3 = getPermSlice3_(P, iperm, sz0)
%GETPERMSLICE3_ Return one permutation slice as nChanCmb x nFWin x nTWin.

nChanCmb = sz0(1);
nFWin    = sz0(2);
nTWin    = sz0(3);

% Normal 4-D case.
if ndims(P) >= 4
    S = P(:, :, :, iperm);
    S3 = reshape(S, sz0);
    return;
end

% Collapsed 3-D case:
%   nChanCmb x nFWin x nPerm, when nTWin = 1
if ndims(P) == 3 && nTWin == 1
    S = P(:, :, iperm);
    S3 = reshape(S, sz0);
    return;
end

% Extreme squeezed 2-D case:
%   nChanCmb x nPerm, when nFWin = 1 and nTWin = 1
if ismatrix(P) && nFWin == 1 && nTWin == 1
    S = P(:, iperm);
    S3 = reshape(S, sz0);
    return;
end

error("Cannot extract permutation slice %d from dGC_perm with size [%s].", ...
    iperm, num2str(size(P)));

end