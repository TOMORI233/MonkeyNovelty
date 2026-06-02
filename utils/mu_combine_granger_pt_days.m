function resComb = mu_combine_granger_pt_days(resDays, opts)
%MU_COMBINE_GRANGER_PT_DAYS Combine day-level permutation GC results.
%
% resDays{i}.dGC_obs  : chancmb x fwin x twin
% resDays{i}.dGC_perm : chancmb x fwin x twin x nPerm
%
% opts.weights:
%   [] or "equal"      : equal weight for each day
%   numeric vector     : custom weights, length = nDay
%
% Output:
%   resComb.dGC_obs
%   resComb.p_left
%   resComb.p_right
%   resComb.p_both
%   resComb.dGC_perm_comb, optional

arguments
    resDays cell
    opts.weights = "equal"
    opts.keepPerm (1,1) logical = false
end

nDay = numel(resDays);
if nDay < 2
    error("At least two days are recommended for day-level combination.");
end

%% check dimensions
sz0 = size(resDays{1}.dGC_obs);
nPerm0 = size(resDays{1}.dGC_perm, 4);

for iDay = 1:nDay
    if ~isequal(size(resDays{iDay}.dGC_obs), sz0)
        error("dGC_obs size mismatch at day %d.", iDay);
    end

    if size(resDays{iDay}.dGC_perm, 4) ~= nPerm0
        error("nPerm mismatch at day %d.", iDay);
    end
end

%% weights
if ischar(opts.weights) || isstring(opts.weights)
    switch string(opts.weights)
        case "equal"
            w = ones(nDay, 1);
        otherwise
            error("Unknown opts.weights: %s", string(opts.weights));
    end
else
    w = opts.weights(:);
    if numel(w) ~= nDay
        error("opts.weights must have length equal to number of days.");
    end
end

w = w ./ sum(w);

%% combine observed dGC
dGC_obs_comb = zeros(sz0, "like", resDays{1}.dGC_obs);

for iDay = 1:nDay
    dGC_obs_comb = dGC_obs_comb + w(iDay) .* resDays{iDay}.dGC_obs;
end

%% combine permutation null
dGC_perm_comb = zeros([sz0, nPerm0], "like", resDays{1}.dGC_perm);

for iperm = 1:nPerm0
    tmp = zeros(sz0, "like", resDays{1}.dGC_obs);

    for iDay = 1:nDay
        tmp = tmp + w(iDay) .* resDays{iDay}.dGC_perm(:, :, :, iperm);
    end

    dGC_perm_comb(:, :, :, iperm) = tmp;
end

%% p values
p_right = (1 + sum(dGC_perm_comb >= dGC_obs_comb, 4)) ./ (nPerm0 + 1);
p_left  = (1 + sum(dGC_perm_comb <= dGC_obs_comb, 4)) ./ (nPerm0 + 1);
p_both  = min(1, 2 .* min(p_left, p_right));

%% output
resComb = struct();
resComb.dGC_obs = dGC_obs_comb;
resComb.p_left = p_left;
resComb.p_right = p_right;
resComb.p_both = p_both;
resComb.weights = w;
resComb.nDay = nDay;
resComb.nperm = nPerm0;

if opts.keepPerm
    resComb.dGC_perm = dGC_perm_comb;
end

% inherit metadata
fieldsToCopy = ["freq", "time", "frange", "trange", "dimord", ...
                "chancmbtype", "diffDefinition", ...
                "pRightDefinition", "pLeftDefinition", "pBothDefinition"];

for f = fieldsToCopy
    if isfield(resDays{1}, f)
        resComb.(f) = resDays{1}.(f);
    end
end

end