ccc;

%% Locate daily ratio-combined stat files
STATPATHs = dir("..\MAT Data\granger result stat\PE\[150-250] gamma\single\**\7-10Freq Active\**\*.mat");
STATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), STATPATHs, "UniformOutput", false);
STATPATHs = STATPATHs(:);

if isempty(STATPATHs)
    error("No stat files found.");
end

%% Output
OUTROOT = "..\MAT Data\granger result stat\PE\day-combined";
mkdir(OUTROOT);

KEEP_PERM_FINAL = true;     % keep final day-combined permutation null
SAVE_SINGLE = true;
OVERWRITE = true;
EXPECTED_N_DAY = 5;

%% Build file table
nFile = numel(STATPATHs);

T = table();
T.path = string(STATPATHs);
T.folder = strings(nFile, 1);
T.name = strings(nFile, 1);
T.monkey = strings(nFile, 1);
T.day = strings(nFile, 1);

for iFile = 1:nFile
    [folder, name, ext] = fileparts(T.path(iFile));
    T.folder(iFile) = string(folder);
    T.name(iFile) = string(name + ext);

    [monkey, day] = parseMonkeyDay_(T.path(iFile));
    T.monkey(iFile) = monkey;
    T.day(iFile) = day;
end

MONKEYs = unique(T.monkey, "stable");

disp("Found monkeys:");
disp(MONKEYs);

%% Combine days within each monkey and each seed-target file
for mIndex = 1:numel(MONKEYs)

    monkey = MONKEYs(mIndex);

    fprintf("\n========================================================\n");
    fprintf("Current monkey: %s\n", monkey);

    Tm = T(T.monkey == monkey, :);

    DAYs = unique(Tm.day, "stable");
    fprintf("Found %d days:\n", numel(DAYs));
    disp(DAYs);

    fileNames = unique(Tm.name, "stable");

    OUTPATH = fullfile(OUTROOT, monkey);
    mkdir(OUTPATH);

    for fIndex = 1:numel(fileNames)

        fileName = fileNames(fIndex);
        Tf = Tm(Tm.name == fileName, :);

        % Sort by day for reproducibility
        [~, ord] = sort(Tf.day);
        Tf = Tf(ord, :);

        savePath = fullfile(OUTPATH, fileName);

        if ~OVERWRITE && exist(savePath, "file")
            fprintf("Skip existing: %s\n", savePath);
            continue;
        end

        fprintf("\n--------------------------------------------------------\n");
        fprintf("Combining: %s\n", fileName);
        fprintf("nDay available = %d\n", height(Tf));

        if height(Tf) ~= EXPECTED_N_DAY
            warning("Expected %d days for %s / %s, but found %d days.", ...
                EXPECTED_N_DAY, monkey, fileName, height(Tf));
        end

        %% Load daily results
        resDays = cell(height(Tf), 1);

        for iDay = 1:height(Tf)
            fprintf("Loading day %s: %s\n", Tf.day(iDay), Tf.path(iDay));

            S = load(Tf.path(iDay), "res");

            if ~isfield(S, "res")
                error("No variable named res in %s.", Tf.path(iDay));
            end

            resDay = S.res;

            % Attach day metadata
            resDay.day = Tf.day(iDay);
            resDay.statPath = Tf.path(iDay);

            % Robustly standardize dimensions:
            % dGC_obs  -> nChanCmb x nFWin x nTWin
            % dGC_perm -> nChanCmb x nFWin x nTWin x nPerm
            resDay = standardizePTResult_(resDay);

            resDays{iDay} = resDay;
        end

        %% Combine day-level permutation null
        resComb = combineDaysRobust_(resDays, ...
            "weights", "equal", ...
            "keepPerm", KEEP_PERM_FINAL);

        %% Compress final result if requested
        if SAVE_SINGLE
            resComb = singlePTResult_(resComb);
        end

        %% Add metadata
        resComb.monkey = monkey;
        resComb.days = string(Tf.day);
        resComb.sourceFiles = string(Tf.path);
        resComb.nDayExpected = EXPECTED_N_DAY;
        resComb.nDayAvailable = height(Tf);
        resComb.combineLevel = "day";
        resComb.combineWeights = "equal-day";
        resComb.outputPath = string(savePath);

        %% Inherit useful seed/target metadata from first day
        metaFields = [
            "stdRatio"
            "devRatioUse"
            "ratioUsed"
            "ratioNTrial"
            "areaSeed"
            "areaTarget"
            "seedChannel"
            "targetChannels"
            "foi"
            "toi"
            "fs"
            "f_use"
            "t_use"
            "fIdx"
            "tIdx"
            "channelcmb"
        ];

        for fn = metaFields(:)'
            if isfield(resDays{1}, fn)
                resComb.(fn) = resDays{1}.(fn);
            end
        end

        %% Save
        res = resComb;
        fprintf("Saving combined result: %s\n", savePath);
        save(savePath, "res", "-v7.3");

        clear res resComb resDays;
    end
end

%% ========================================================================
function [monkey, day] = parseMonkeyDay_(filePath)
%PARSEMONKEYDAY_ Parse monkey/day from stat file path.
%
% Expected rough structure:
%   ...\granger result stat\PE\single\...\<Monkey>\7-10Freq Active\<Day>\*.mat
%
% This function is intentionally defensive.

filePath = string(filePath);
parts = split(filePath, filesep);

% Remove empty parts
parts(parts == "") = [];

% Remove filename
partsNoFile = parts(1:end-1);

idxActive = find(contains(partsNoFile, "Active"), 1, "last");

if ~isempty(idxActive)
    % Most likely:
    %   parts{idxActive - 1} = monkey
    %   parts{idxActive + 1} = day
    if idxActive > 1
        monkey = partsNoFile(idxActive - 1);
    else
        monkey = "UnknownMonkey";
    end

    if idxActive < numel(partsNoFile)
        day = partsNoFile(idxActive + 1);
    else
        % fallback: parent folder
        day = partsNoFile(end);
    end
else
    % Fallback compatible with your original getlastpath logic.
    try
        [~, ~, monkeyCell] = mu.getlastpath(char(filePath), 3);
        [~, ~, dayCell] = mu.getlastpath(char(filePath), 1);

        monkey = string(monkeyCell);
        day = string(dayCell);
    catch
        monkey = "UnknownMonkey";
        day = partsNoFile(end);
    end
end

% Sanitize for folders
monkey = sanitizeName_(monkey);
day = sanitizeName_(day);
end

%% ========================================================================
function s = sanitizeName_(s)
s = string(s);
s = replace(s, filesep, "_");
s = replace(s, "/", "_");
s = replace(s, "\", "_");
s = strtrim(s);
end

%% ========================================================================
function res = standardizePTResult_(res)
%STANDARDIZEPTRESULT_ Force dGC_obs/dGC_perm into intended 3-D/4-D shapes.
%
% Handles:
%   dGC_obs  : nChanCmb x nFWin x nTWin, possibly displayed as 2-D
%   dGC_perm : nChanCmb x nFWin x nTWin x nPerm
%
% Also supports old/squeezed storage:
%   dGC_perm : nChanCmb x nFWin x nPerm, when nTWin = 1
%   dGC_perm : nChanCmb x nPerm, when nFWin = 1 and nTWin = 1

if ~isfield(res, "dGC_obs")
    error("Result has no dGC_obs field.");
end

if ~isfield(res, "dGC_perm")
    error("Result has no dGC_perm field. Daily combination needs permutation null.");
end

% Determine intended fwin/twin from metadata when possible
nChanCmb = size(res.dGC_obs, 1);

if isfield(res, "frange") && ~isempty(res.frange)
    nFWin = size(res.frange, 1);
else
    nFWin = size(res.dGC_obs, 2);
end

if isfield(res, "trange") && ~isempty(res.trange)
    nTWin = size(res.trange, 1);
else
    nTWin = size(res.dGC_obs, 3);
end

% Fallback, in case metadata are missing
if isempty(nFWin) || nFWin < 1
    nFWin = size(res.dGC_obs, 2);
end

if isempty(nTWin) || nTWin < 1
    nTWin = max(1, size(res.dGC_obs, 3));
end

sz0 = [nChanCmb, nFWin, nTWin];

if numel(res.dGC_obs) ~= prod(sz0)
    error("dGC_obs element number mismatch. Expected %d elements, got %d.", ...
        prod(sz0), numel(res.dGC_obs));
end

res.dGC_obs = reshape(res.dGC_obs, sz0);

nPerm = inferNPerm_(res.dGC_perm, sz0);
res.dGC_perm = reshapePerm_(res.dGC_perm, sz0, nPerm);

% Standardize p fields if present
pFields = ["p_right", "p_left", "p_both"];

for fn = pFields
    if isfield(res, fn)
        if numel(res.(fn)) == prod(sz0)
            res.(fn) = reshape(res.(fn), sz0);
        end
    end
end

res.outSize = sz0;
res.nperm = nPerm;
end

%% ========================================================================
function nPerm = inferNPerm_(P, sz0)

nChanCmb = sz0(1);
nFWin = sz0(2);
nTWin = sz0(3);

if size(P, 1) ~= nChanCmb
    error("dGC_perm channel dimension mismatch. Expected %d, got %d.", ...
        nChanCmb, size(P, 1));
end

% Standard 4-D
if ndims(P) >= 4
    if size(P, 2) ~= nFWin || size(P, 3) ~= nTWin
        error("dGC_perm size mismatch. Expected first 3 dims [%s], got [%s].", ...
            num2str(sz0), num2str([size(P,1), size(P,2), size(P,3)]));
    end
    nPerm = size(P, 4);
    return;
end

% Collapsed 3-D: nChanCmb x nFWin x nPerm, when nTWin = 1
if ndims(P) == 3 && nTWin == 1 && size(P, 2) == nFWin
    nPerm = size(P, 3);
    return;
end

% Extreme squeezed 2-D: nChanCmb x nPerm, when nFWin = 1 and nTWin = 1
if ismatrix(P) && nFWin == 1 && nTWin == 1
    nPerm = size(P, 2);
    return;
end

error("Cannot infer nPerm from dGC_perm size [%s] with obs size [%s].", ...
    num2str(size(P)), num2str(sz0));
end

%% ========================================================================
function P4 = reshapePerm_(P, sz0, nPerm)

nChanCmb = sz0(1);
nFWin = sz0(2);
nTWin = sz0(3);

if numel(P) ~= nChanCmb * nFWin * nTWin * nPerm
    error("dGC_perm element number mismatch. Expected %d, got %d.", ...
        nChanCmb * nFWin * nTWin * nPerm, numel(P));
end

P4 = reshape(P, [sz0, nPerm]);
end

%% ========================================================================
function resComb = combineDaysRobust_(resDays, opts)
%COMBINEDAYSROBUST_ Combine day-level permutation GC results.
%
% resDays{i}.dGC_obs  : nChanCmb x nFWin x nTWin
% resDays{i}.dGC_perm : nChanCmb x nFWin x nTWin x nPerm

arguments
    resDays cell
    opts.weights = "equal"
    opts.keepPerm (1,1) logical = true
end

valid = ~cellfun(@isempty, resDays);
resDays = resDays(valid);

nDay = numel(resDays);

if nDay < 1
    error("No valid day result to combine.");
end

% Ensure standardized shape
for iDay = 1:nDay
    resDays{iDay} = standardizePTResult_(resDays{iDay});
end

sz0 = resDays{1}.outSize;

%% Make nPerm compatible across days
% Different batches may have been computed with different nPerm values
% such as 1000 in earlier runs and 500 in later runs.  For a valid
% day-combined permutation null, all days must contribute the same number
% of permutation samples.  Here we use the minimum available nPerm and
% truncate larger permutation arrays to that value.
nPermEach = nan(nDay, 1);

for iDay = 1:nDay
    if ~isequal(resDays{iDay}.outSize, sz0)
        error("dGC size mismatch at day %d. Expected [%s], got [%s].", ...
            iDay, num2str(sz0), num2str(resDays{iDay}.outSize));
    end

    nPermEach(iDay) = resDays{iDay}.nperm;
end

nPermUse = min(nPermEach);

if numel(unique(nPermEach)) > 1
    warning( ...
        "combineDaysRobust_:nPermMismatch", ...
        "nPerm mismatch across days: [%s]. Using the minimum nPerm = %d and truncating larger permutation arrays.", ...
        strjoin(string(nPermEach(:).'), ", "), ...
        nPermUse ...
    );
end

for iDay = 1:nDay
    if nPermEach(iDay) > nPermUse
        warning( ...
            "combineDaysRobust_:nPermTruncated", ...
            "Day %d (%s): dGC_perm truncated from %d to %d permutations.", ...
            iDay, string(resDays{iDay}.day), nPermEach(iDay), nPermUse ...
        );

        resDays{iDay}.dGC_perm = resDays{iDay}.dGC_perm(:, :, :, 1:nPermUse);
        resDays{iDay}.nperm = nPermUse;
    elseif nPermEach(iDay) < nPermUse
        % This should not happen because nPermUse is the minimum, but keep a
        % defensive check so silent shape errors cannot creep in later.
        error("Internal nPerm error at day %d. nPermEach < nPermUse.", iDay);
    end
end

nPerm = nPermUse;

%% Weights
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

if any(~isfinite(w)) || all(w == 0)
    error("weights must be finite and nonzero.");
end

w = w ./ sum(w);

%% Combine observed dGC
dGC_obs_comb = zeros(sz0, "like", resDays{1}.dGC_obs);

for iDay = 1:nDay
    dGC_obs_comb = dGC_obs_comb + w(iDay) .* reshape(resDays{iDay}.dGC_obs, sz0);
end

dGC_obs_comb = reshape(dGC_obs_comb, sz0);

%% Combine permutation null
dGC_perm_comb = zeros([sz0, nPerm], "like", resDays{1}.dGC_perm);

for iperm = 1:nPerm

    tmp = zeros(sz0, "like", resDays{1}.dGC_obs);

    for iDay = 1:nDay
        tmpDay = resDays{iDay}.dGC_perm(:, :, :, iperm);
        tmpDay = reshape(tmpDay, sz0);

        tmp = tmp + w(iDay) .* tmpDay;
    end

    dGC_perm_comb(:, :, :, iperm) = reshape(tmp, sz0);
end

%% p values
p_right = (1 + sum(dGC_perm_comb >= dGC_obs_comb, 4)) ./ (nPerm + 1);
p_left  = (1 + sum(dGC_perm_comb <= dGC_obs_comb, 4)) ./ (nPerm + 1);
p_both  = min(1, 2 .* min(p_left, p_right));

p_right = reshape(p_right, sz0);
p_left  = reshape(p_left, sz0);
p_both  = reshape(p_both, sz0);

%% Output
resComb = struct();

resComb.dGC_obs = reshape(dGC_obs_comb, sz0);
resComb.p_right = p_right;
resComb.p_left = p_left;
resComb.p_both = p_both;

if opts.keepPerm
    resComb.dGC_perm = dGC_perm_comb;
end

resComb.weights = w;
resComb.nDay = nDay;
resComb.nperm = nPerm;
resComb.npermEachOriginal = nPermEach;
resComb.npermWasTruncated = any(nPermEach ~= nPerm);
resComb.outSize = sz0;

%% Copy metadata
fieldsToCopy = [
    "freq"
    "time"
    "frange"
    "trange"
    "dimord"
    "chancmbtype"
    "diffDefinition"
    "pRightDefinition"
    "pLeftDefinition"
    "pBothDefinition"
    "channelcmb"
];

for fn = fieldsToCopy(:)'
    if isfield(resDays{1}, fn)
        resComb.(fn) = resDays{1}.(fn);
    end
end
end

%% ========================================================================
function res = singlePTResult_(res)

fields = ["dGC_obs", "dGC_perm", "p_right", "p_left", "p_both"];

for fn = fields(:)'
    if isfield(res, fn)
        res.(fn) = single(res.(fn));
    end
end
end