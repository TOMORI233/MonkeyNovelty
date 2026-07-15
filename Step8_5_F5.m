%% Figure 5A-C
% Prediction-error GC during active task engagement.
% Structure:
%   1) Compute all data required for Figure 5A-C
%   2) Draw Figure 5A, Figure 5B, and Figure 5C
%   3) Save one independent MAT file for each final panel
%
% Notes:
%   - No local functions.
%   - No mixed upload MAT files.
%   - Supplementary Figure 8 and Supplementary Figure 9 are handled in separate scripts.

ccc;

%% Paths
GRANGERPATH_STD = '..\MAT Data\granger result minus base\PE\1\average\XX\7-10Freq Active\grangerres.mat';
GRANGERPATH_DEV = '..\MAT Data\granger result minus base\PE\1.08\average\XX\7-10Freq Active\grangerres.mat';

% Figure 5B differential topomap now uses the day-combined permutation
% test result computed in [0 100] ms theta band, instead of the older
% grangerstat diff-stat result.
PERMSTATROOT = "..\MAT Data\granger result stat\PE\[0-100] theta\day-combined";
PERMSTATPATHs = dir(fullfile(PERMSTATROOT, "**", "*.mat"));
PERMSTATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), PERMSTATPATHs, "UniformOutput", false);
PERMSTATPATHs = PERMSTATPATHs(:);

DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Active\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs(1:2) = []; % keep 1.04, 1.06 and 1.08

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Figure_05");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
MONKEY = 'XX';
alphaVal = 0.05;
selectIdx = 1; % [0, 100] ms
scaleFactorGC = 1e3;

run("private\plotConfig.m");

chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);
chs2AvgAC = chs2AvgAC(:);
chs2AvgPFC = chs2AvgPFC(:);

dpool = [1.04, 1.06, 1.08];

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% ------------------------------------------------------------------------
% Compute Figure 5A: STD, DEV and DEV-STD GC TFR maps
%% ------------------------------------------------------------------------
load(GRANGERPATH_STD, "channelcmb", "nChAC", "nChPFC", "f", "t", "tRanges");

load(GRANGERPATH_STD, "grangerspctrm");
clearvars -regexp "^grangerspctrm_.*_topo.*$";
run("private\section_granger_categorization.m");
dataSTD_A = mu.getVarsFromWorkspace("^grangerspctrm_.*_topo.*$");

load(GRANGERPATH_DEV, "grangerspctrm");
clearvars -regexp "^grangerspctrm_.*_topo.*$";
run("private\section_granger_categorization.m");
dataDEV_A = mu.getVarsFromWorkspace("^grangerspctrm_.*_topo.*$");

dirNames = fieldnames(dataSTD_A);
for dIndex = 1:numel(dirNames)
    dataDIFF_A.(dirNames{dIndex}) = squeeze(dataDEV_A.(dirNames{dIndex}) - dataSTD_A.(dirNames{dIndex}));
end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);
nDir = numel(dirNames);

fIdx_show = f >= 0.5 & f <= 70;
tIdx_show = t >= 0 & t <= 400;

Fig5A = struct();
Fig5A.conditionNames = ["STD", "DEV_1p08", "DEV_minus_STD"];
Fig5A.sourceFiles = [string(GRANGERPATH_STD), string(GRANGERPATH_DEV)];
Fig5A.dirNames = string(dirNames(:));
Fig5A.dirs = string(dirs(:));
Fig5A.f_Hz = f(:);
Fig5A.t_ms = t(:);
Fig5A.fIdx_show = fIdx_show(:);
Fig5A.tIdx_show = tIdx_show(:);
Fig5A.chs2AvgAC = chs2AvgAC;
Fig5A.chs2AvgPFC = chs2AvgPFC;

for cIndex = 1:3
    if cIndex == 1
        tempData = dataSTD_A;
    elseif cIndex == 2
        tempData = dataDEV_A;
    else
        tempData = dataDIFF_A;
    end

    tempAC = squeeze(mean(tempData.(dirNames{1})(chs2AvgAC, :, :), 1));
    tempPFC = squeeze(mean(tempData.(dirNames{3})(chs2AvgPFC, :, :), 1));

    Fig5A.condition(cIndex).name = Fig5A.conditionNames(cIndex);
    Fig5A.condition(cIndex).AC_to_PFC_AC_map = tempAC;
    Fig5A.condition(cIndex).PFC_to_AC_PFC_map = tempPFC;
end

%% ------------------------------------------------------------------------
% Compute Figure 5B: theta-band topographic GC maps for STD, DEV and DIFF
%% ------------------------------------------------------------------------
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

thetaBandIndex = 3;
timeWindowIndex = 1;

for dIndex = 1:numel(dirNames)
    Fig5B.STD.(dirNames{dIndex}) = squeeze(mean(dataSTD_A.(dirNames{dIndex})(:, fIdx{thetaBandIndex}, tIdx{timeWindowIndex}), [2, 3]));
    Fig5B.DEV.(dirNames{dIndex}) = squeeze(mean(dataDEV_A.(dirNames{dIndex})(:, fIdx{thetaBandIndex}, tIdx{timeWindowIndex}), [2, 3]));
end

%% Differential topographies and significance from [0 100] theta permutation test
% This replaces the older granger statistics - partial average result for
% Figure 5B-3. The permutation result is stored in day-combined files.
if isempty(PERMSTATPATHs)
    error("No permutation-test day-combined files found in %s.", PERMSTATROOT);
end

[~, ~, monkeyFromPermPath] = cellfun(@(x) mu.getlastpath(x, 1), PERMSTATPATHs, "UniformOutput", false);
permPathsXX = PERMSTATPATHs(strcmp(monkeyFromPermPath, MONKEY));

if isempty(permPathsXX)
    error("No [0 100] theta permutation-test files found for monkey %s in %s.", MONKEY, PERMSTATROOT);
end

% Build channel maps directly in the script, without local functions.
% Row convention in each day-combined file:
%   odd rows  : AC seed -> PFC target
%   even rows : PFC target -> AC seed
nAC_map = 64;
nPFC_map = 64;
fWinIndex_perm = 1;
tWinIndex_perm = 1;

pfcObs_AC2PFC = cell(nPFC_map, 1);
pfcObs_PFC2AC = cell(nPFC_map, 1);
pfcPerm_AC2PFC = cell(nPFC_map, 1);
pfcPerm_PFC2AC = cell(nPFC_map, 1);

acObs_AC2PFC = cell(nAC_map, 1);
acObs_PFC2AC = cell(nAC_map, 1);
acPerm_AC2PFC = cell(nAC_map, 1);
acPerm_PFC2AC = cell(nAC_map, 1);

sourcePermFiles = strings(numel(permPathsXX), 1);

for iFile = 1:numel(permPathsXX)
    sourcePermFiles(iFile) = string(permPathsXX{iFile});
    Sperm = load(permPathsXX{iFile}, "res");

    if ~isfield(Sperm, "res")
        error("No variable named res in %s.", permPathsXX{iFile});
    end

    res = Sperm.res;

    if ~isfield(res, "dGC_obs") || ~isfield(res, "dGC_perm")
        error("res in %s must contain dGC_obs and dGC_perm.", permPathsXX{iFile});
    end

    nChanCmb = size(res.dGC_obs, 1);

    if isfield(res, "frange") && ~isempty(res.frange)
        nFWin_perm = size(res.frange, 1);
    else
        nFWin_perm = max(1, size(res.dGC_obs, 2));
    end

    if isfield(res, "trange") && ~isempty(res.trange)
        nTWin_perm = size(res.trange, 1);
    else
        nTWin_perm = max(1, size(res.dGC_obs, 3));
    end

    szObs = [nChanCmb, nFWin_perm, nTWin_perm];
    if numel(res.dGC_obs) ~= prod(szObs)
        error("dGC_obs size mismatch in %s.", permPathsXX{iFile});
    end
    dGC_obs = reshape(res.dGC_obs, szObs);

    nPerm = numel(res.dGC_perm) / prod(szObs);
    if abs(nPerm - round(nPerm)) > eps || nPerm < 1
        error("Cannot infer nPerm from dGC_perm size in %s.", permPathsXX{iFile});
    end
    nPerm = round(nPerm);
    dGC_perm = reshape(res.dGC_perm, [szObs, nPerm]);

    if isfield(res, "seedChannel")
        seedCh = res.seedChannel;
    else
        [~, fileNameOnly] = fileparts(permPathsXX{iFile});
        seedTok = regexp(fileNameOnly, 'AC-CH(\d+)', 'tokens', 'once');
        if isempty(seedTok)
            error("Cannot parse AC seed channel from %s.", permPathsXX{iFile});
        end
        seedCh = str2double(seedTok{1});
    end

    if isfield(res, "targetChannels")
        targetChs = res.targetChannels(:)';
    else
        [~, fileNameOnly] = fileparts(permPathsXX{iFile});
        targetTok = regexp(fileNameOnly, 'PFC-CH(\d+)-CH(\d+)', 'tokens', 'once');
        if isempty(targetTok)
            targetChs = 1:nPFC_map;
        else
            targetChs = str2double(targetTok{1}):str2double(targetTok{2});
        end
    end

    for iTarget = 1:numel(targetChs)
        pfcCh = targetChs(iTarget);
        if pfcCh < 1 || pfcCh > nPFC_map || seedCh < 1 || seedCh > nAC_map
            continue;
        end

        rowAC2PFC = 2 * iTarget - 1;
        rowPFC2AC = 2 * iTarget;

        obsAC2PFC = double(dGC_obs(rowAC2PFC, fWinIndex_perm, tWinIndex_perm));
        obsPFC2AC = double(dGC_obs(rowPFC2AC, fWinIndex_perm, tWinIndex_perm));
        permAC2PFC = double(squeeze(dGC_perm(rowAC2PFC, fWinIndex_perm, tWinIndex_perm, :)));
        permPFC2AC = double(squeeze(dGC_perm(rowPFC2AC, fWinIndex_perm, tWinIndex_perm, :)));

        % PFC-centered maps: each PFC target averaged over AC seeds.
        pfcObs_AC2PFC{pfcCh}(end + 1, 1) = obsAC2PFC;
        pfcObs_PFC2AC{pfcCh}(end + 1, 1) = obsPFC2AC;
        pfcPerm_AC2PFC{pfcCh}(:, end + 1) = permAC2PFC(:);
        pfcPerm_PFC2AC{pfcCh}(:, end + 1) = permPFC2AC(:);

        % AC-centered maps: each AC seed averaged over PFC targets.
        acObs_AC2PFC{seedCh}(end + 1, 1) = obsAC2PFC;
        acObs_PFC2AC{seedCh}(end + 1, 1) = obsPFC2AC;
        acPerm_AC2PFC{seedCh}(:, end + 1) = permAC2PFC(:);
        acPerm_PFC2AC{seedCh}(:, end + 1) = permPFC2AC(:);
    end
end

pfc_AC2PFC = nan(nPFC_map, 1);
pfc_PFC2AC = nan(nPFC_map, 1);
ac_AC2PFC = nan(nAC_map, 1);
ac_PFC2AC = nan(nAC_map, 1);

pfc_AC2PFC_p = nan(nPFC_map, 1);
pfc_PFC2AC_p = nan(nPFC_map, 1);
ac_AC2PFC_p = nan(nAC_map, 1);
ac_PFC2AC_p = nan(nAC_map, 1);

for ch = 1:nPFC_map
    if ~isempty(pfcObs_AC2PFC{ch})
        obsVal = mean(pfcObs_AC2PFC{ch}, "omitnan");
        permVal = mean(pfcPerm_AC2PFC{ch}, 2, "omitnan");
        pfc_AC2PFC(ch) = obsVal;
        pfc_AC2PFC_p(ch) = (1 + sum(permVal >= obsVal)) / (numel(permVal) + 1);
    end
    if ~isempty(pfcObs_PFC2AC{ch})
        obsVal = mean(pfcObs_PFC2AC{ch}, "omitnan");
        permVal = mean(pfcPerm_PFC2AC{ch}, 2, "omitnan");
        pfc_PFC2AC(ch) = obsVal;
        pfc_PFC2AC_p(ch) = (1 + sum(permVal >= obsVal)) / (numel(permVal) + 1);
    end
end

for ch = 1:nAC_map
    if ~isempty(acObs_AC2PFC{ch})
        obsVal = mean(acObs_AC2PFC{ch}, "omitnan");
        permVal = mean(acPerm_AC2PFC{ch}, 2, "omitnan");
        ac_AC2PFC(ch) = obsVal;
        ac_AC2PFC_p(ch) = (1 + sum(permVal >= obsVal)) / (numel(permVal) + 1);
    end
    if ~isempty(acObs_PFC2AC{ch})
        obsVal = mean(acObs_PFC2AC{ch}, "omitnan");
        permVal = mean(acPerm_PFC2AC{ch}, 2, "omitnan");
        ac_PFC2AC(ch) = obsVal;
        ac_PFC2AC_p(ch) = (1 + sum(permVal >= obsVal)) / (numel(permVal) + 1);
    end
end

% BH-FDR across channels within each map.
pfc_AC2PFC_sig = false(size(pfc_AC2PFC_p));
pfc_PFC2AC_sig = false(size(pfc_PFC2AC_p));
ac_AC2PFC_sig = false(size(ac_AC2PFC_p));
ac_PFC2AC_sig = false(size(ac_PFC2AC_p));

valid = isfinite(pfc_AC2PFC_p);
if any(valid)
    [~, ~, ~, q] = mu.fdr(pfc_AC2PFC_p(valid), "method", "pdep");
    pfc_AC2PFC_sig(valid) = q < alphaVal;
end

valid = isfinite(pfc_PFC2AC_p);
if any(valid)
    [~, ~, ~, q] = mu.fdr(pfc_PFC2AC_p(valid), "method", "pdep");
    pfc_PFC2AC_sig(valid) = q < alphaVal;
end

valid = isfinite(ac_AC2PFC_p);
if any(valid)
    [~, ~, ~, q] = mu.fdr(ac_AC2PFC_p(valid), "method", "pdep");
    ac_AC2PFC_sig(valid) = q < alphaVal;
end

valid = isfinite(ac_PFC2AC_p);
if any(valid)
    [~, ~, ~, q] = mu.fdr(ac_PFC2AC_p(valid), "method", "pdep");
    ac_PFC2AC_sig(valid) = q < alphaVal;
end

% Attach permutation-test maps to the same field names used by Figure 5B.
dirNamesStat = dirNames;
Fig5B.DIFF = struct();
Fig5B.pTheta = struct();
Fig5B.pMaskTheta = struct();

for dIndex = 1:numel(dirNamesStat)
    nameThis = string(dirNamesStat{dIndex});

    if contains(nameThis, "AC2PFC") && contains(nameThis, "topoAC")
        Fig5B.DIFF.(dirNamesStat{dIndex}) = ac_AC2PFC;
        Fig5B.pTheta.(dirNamesStat{dIndex}) = ac_AC2PFC_p;
        Fig5B.pMaskTheta.(dirNamesStat{dIndex}) = ac_AC2PFC_sig;

    elseif contains(nameThis, "AC2PFC") && contains(nameThis, "topoPFC")
        Fig5B.DIFF.(dirNamesStat{dIndex}) = pfc_AC2PFC;
        Fig5B.pTheta.(dirNamesStat{dIndex}) = pfc_AC2PFC_p;
        Fig5B.pMaskTheta.(dirNamesStat{dIndex}) = pfc_AC2PFC_sig;

    elseif contains(nameThis, "PFC2AC") && contains(nameThis, "topoPFC")
        Fig5B.DIFF.(dirNamesStat{dIndex}) = pfc_PFC2AC;
        Fig5B.pTheta.(dirNamesStat{dIndex}) = pfc_PFC2AC_p;
        Fig5B.pMaskTheta.(dirNamesStat{dIndex}) = pfc_PFC2AC_sig;

    elseif contains(nameThis, "PFC2AC") && contains(nameThis, "topoAC")
        Fig5B.DIFF.(dirNamesStat{dIndex}) = ac_PFC2AC;
        Fig5B.pTheta.(dirNamesStat{dIndex}) = ac_PFC2AC_p;
        Fig5B.pMaskTheta.(dirNamesStat{dIndex}) = ac_PFC2AC_sig;

    else
        error("Cannot map permutation-test result to direction field: %s", nameThis);
    end
end

Fig5B.permutationStat.source = "day-combined [0 100] ms theta permutation test";
Fig5B.permutationStat.root = string(PERMSTATROOT);
Fig5B.permutationStat.sourceFiles = sourcePermFiles;
Fig5B.permutationStat.fWinIndex = fWinIndex_perm;
Fig5B.permutationStat.tWinIndex = tWinIndex_perm;
Fig5B.permutationStat.fdrMethod = "BH";

Fig5B.dirNames = string(dirNames(:));
Fig5B.dirNamesStat = string(dirNamesStat(:));
Fig5B.dirs = string(dirs(:));
Fig5B.thetaBandIndex = thetaBandIndex;
Fig5B.timeWindowIndex = timeWindowIndex;
Fig5B.thetaBand_Hz = fRanges{thetaBandIndex};
Fig5B.timeWindow_ms = tRanges{timeWindowIndex};
Fig5B.alpha = alphaVal;
Fig5B.dpool = dpool;
Fig5B.chs2AvgAC = chs2AvgAC;
Fig5B.chs2AvgPFC = chs2AvgPFC;

%% ------------------------------------------------------------------------
% Compute Figure 5C: cross-ratio temporal correlation matrices
%% ------------------------------------------------------------------------
load(DIFFPATHs{1}, "channelcmb", "nChAC", "nChPFC", "f", "t", "tRanges", "edges");

monkeyIDs = [];
for index = 1:numel(DIFFPATHs)
    [~, ~, MONKEY_tmp] = mu.getlastpath(DIFFPATHs{index}, 2);
    chs2AvgAC = eval([MONKEY_tmp, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY_tmp, '_chs2AvgPFC']);

    load(DIFFPATHs{index}, "grangerspctrm", "monkeyID");
    clearvars -regexp "^grangerspctrm_.*_topo.*$";
    run("private\section_granger_categorization.m");
    dataCorr(index, 1) = mu.getVarsFromWorkspace("^grangerspctrm_.*_topo.*$");
    monkeyIDs = [monkeyIDs; monkeyID];
end

dirNamesCorr = fieldnames(dataCorr(1));
dataCorr = mu.addfield(dataCorr, "monkeyID", monkeyIDs);
topos = cellfun(@(x) x(strfind(x, 'topo') + 4:end), dirNamesCorr, "UniformOutput", false);

tRangesCorr = tRanges(1:4);
edgesCorr = edges(1:4);
fRangesCorr = fRanges(2:end);
fBandsCorr = fBands(2:end);
tIdxCorr = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRangesCorr, "UniformOutput", false);
fIdxCorr = cellfun(@(x) unique(dsearchn(f, x')), fRangesCorr, "UniformOutput", false);
fIdxCorr = cellfun(@(x) x(1):x(end), fIdxCorr, "UniformOutput", false);

for index = 1:numel(dataCorr)
    for dIndex = 1:numel(dirNamesCorr)
        dataCorr(index).(dirNamesCorr{dIndex}) = cellfun(@(x) mean(dataCorr(index).(dirNamesCorr{dIndex})(:, :, x), 3), tIdxCorr, "UniformOutput", false);
        dataCorr(index).(dirNamesCorr{dIndex}) = cat(3, dataCorr(index).(dirNamesCorr{dIndex}){:});
        dataCorr(index).(dirNamesCorr{dIndex}) = cellfun(@(x) mean(dataCorr(index).(dirNamesCorr{dIndex})(:, x, :), 2), fIdxCorr, "UniformOutput", false);
        dataCorr(index).(dirNamesCorr{dIndex}) = cat(2, dataCorr(index).(dirNamesCorr{dIndex}){:});
    end
end

nTime = numel(tIdxCorr);
nFreq = numel(fIdxCorr);
nDirCorr = numel(dirNamesCorr);
MONKEYs_corr = {'CC'; 'XX'};
monkeyIDs_unique = unique([dataCorr.monkeyID])';

for mIndex = 1:numel(monkeyIDs_unique)
    dataTemp = dataCorr([dataCorr.monkeyID] == monkeyIDs_unique(mIndex));
    pairs = nchoosek(1:numel(dataTemp), 2);
    npair = size(pairs, 1);
    MONKEY_tmp = MONKEYs_corr{monkeyIDs_unique(mIndex)};
    chs2AvgAC = eval([MONKEY_tmp, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY_tmp, '_chs2AvgPFC']);
    chs2Avg = cellfun(@(x) evalin("caller", ['chs2Avg', x]), topos, "UniformOutput", false);

    if mIndex == 1
        rho = zeros(nTime, nTime, nFreq, nDirCorr, npair, numel(monkeyIDs_unique));
        p = zeros(nTime, nTime, nFreq, nDirCorr, npair, numel(monkeyIDs_unique));
    end

    for pIndex = 1:npair
        tempPair = dataTemp(pairs(pIndex, :));
        for dIndex = 1:nDirCorr
            grangerspctrmTemp = cat(4, tempPair.(dirNamesCorr{dIndex})); % chan_freq_time_dratio
            for fIndex = 1:nFreq
                [rho(:, :, fIndex, dIndex, pIndex, mIndex), ...
                 p(:, :, fIndex, dIndex, pIndex, mIndex)] = corr( ...
                    squeeze(grangerspctrmTemp(chs2Avg{dIndex}, fIndex, :, 1)), ...
                    squeeze(grangerspctrmTemp(chs2Avg{dIndex}, fIndex, :, 2)), ...
                    "type", "Spearman", "tail", "right");
            end
        end
    end
end

mask = p < alphaVal;
maskBoth = all(mask, [5, 6]);

Fig5C = struct();
Fig5C.rho = rho;
Fig5C.p = p;
Fig5C.mask = mask;
Fig5C.maskBoth = maskBoth;
Fig5C.monkeyIDs = monkeyIDs_unique;
Fig5C.MONKEYs = string(MONKEYs_corr(:));
Fig5C.dirNames = string(dirNamesCorr(:));
Fig5C.fBands = string(fBandsCorr(:));
Fig5C.fRanges = fRangesCorr;
Fig5C.tRanges_ms = tRangesCorr;
Fig5C.edges_ms = edgesCorr;
Fig5C.alpha = alphaVal;
Fig5C.sourceFiles = string(DIFFPATHs(:));

%% ------------------------------------------------------------------------
% Draw Figure 5A
%% ------------------------------------------------------------------------
condInfo = [
    struct("name", "STD", "data", dataSTD_A, "file", "Figure 5A-1.pdf", "clim", [4, 14] * 1e-3, "ylabel", "GC");
    struct("name", "DEV_1p08", "data", dataDEV_A, "file", "Figure 5A-2.pdf", "clim", [4, 14] * 1e-3, "ylabel", "GC");
    struct("name", "DEV_minus_STD", "data", dataDIFF_A, "file", "Figure 5A-3.pdf", "clim", [0, 5] * 1e-3, "ylabel", "Delta GC")
];

for cIndex = 1:numel(condInfo)
    figure;
    for dIndex = [1, 3]
        temp = condInfo(cIndex).data.(dirNames{dIndex});
        if dIndex == 1
            mu.subplot(1, 2, 1, [0.7, 0.6], "alignment", "right-center");
            temp = squeeze(mean(temp(Fig5A.chs2AvgAC, :, :), 1));
        else
            mu.subplot(1, 2, 2, [0.7, 0.6], "alignment", "left-center");
            temp = squeeze(mean(temp(Fig5A.chs2AvgPFC, :, :), 1));
        end
        imagesc("XData", t(tIdx_show), "YData", f(fIdx_show), "CData", temp(fIdx_show, tIdx_show));
        set(gca, "XLimitMethod", "tight");
        set(gca, "YLimitMethod", "tight");
        set(gca, "YScale", "log");
        set(gca, "YTick", 2.^(-1:nextpow2(max(f(fIdx_show)))));
        xticks(0:100:400);
        tempLabel = xticklabels(gca);
        tempLabel(2:2:end) = {''};
        xticklabels(tempLabel);
        tempLabel = yticklabels(gca);
        tempLabel(2:2:end) = {''};
        yticklabels(tempLabel);
        set(gca, "YMinorTick", "off");
        if dIndex > 1
            yticklabels('');
        else
            ylabel("F (Hz)");
        end
    end
    colormap('jet');
    mu.scaleAxes("c", condInfo(cIndex).clim);
    mu.setPlotMode(gcf, "pdf", ...
        "Axes.XTickLabelRotationMode", "manual", ...
        "Axes.YTickLabelRotationMode", "manual");
    mu.exportFigure2PDF(gcf, ...
        fullfile('..\Docs\Figures\pdf\single', condInfo(cIndex).file), ...
        80, 30, ...
        "expandMode", "keepratio-width", ...
        "adjustPositionType", "Position");
end

%% Draw Figure 5B: STD, DEV, and theta-band differential topo for monkey X
figure;
for dIndex = 1:numel(dirNames)
    axB1(dIndex) = mu.subplot(3, numel(dirNames), dIndex, "shape", "square-min");
    mu_topoplotArray(Fig5B.STD.(dirNames{dIndex}), [8, 8], "contourOpt", "off");
    set(gca, "LineWidth", 1);
end
colormap(flipud(slanCM('RdYlBu')));
mu.scaleAxes(axB1, "c", [5, 15] * 1e-3);
mu.setPlotMode(gcf, "Axes.Visible", "off");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-1.pdf', ...
    100, 20, ...
    "expandMode", "keepratio-height");

figure;
for dIndex = 1:numel(dirNames)
    axB2(dIndex) = mu.subplot(3, numel(dirNames), numel(dirNames) + dIndex, "shape", "square-min");
    mu_topoplotArray(Fig5B.DEV.(dirNames{dIndex}), [8, 8], "contourOpt", "off");
    set(gca, "LineWidth", 1);
end
colormap(flipud(slanCM('RdYlBu')));
mu.scaleAxes(axB2, "c", [5, 15] * 1e-3);
mu.setPlotMode(gcf, "Axes.Visible", "off");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-2.pdf', ...
    100, 20, ...
    "expandMode", "keepratio-height");

figure;
for dIndex = 1:nDir
    temp = Fig5B.DIFF.(dirNamesStat{dIndex});
    maskTemp = Fig5B.pMaskTheta.(dirNamesStat{dIndex});
    mu.subplot(3, numel(dirNamesStat), dIndex, "shape", "square-min");
    mu_topoplotArray(temp, [8, 8], ...
        "contourOpt", "on", "contourVal", maskTemp, ...
        "ContourLineWidth", 0.5, ...
        "marker", "o", ...
        "MarkerSize", 6, ...
        "MarkerLineWidth", 0.3);
    set(gca, "Visible", "off");
end
colormap(flipud(slanCM('RdYlBu')));
Fig5B.plot.diffTheta_cRange = mu.scaleAxes("c", "off", "symOpt", "max", "IgnoreInvisible", false);
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-3.pdf', ...
    100, 20, ...
    "expandMode", "keepratio-height");

%% Draw Figure 5C: monkey X
mIndexXX = find(monkeyIDs_unique == 2, 1);
F5C = figure;
for dIndex = 1:nDirCorr
    for fIndex = 1:nFreq
        axC(fIndex, dIndex) = mu.subplot(F5C, nDirCorr, nFreq, nFreq * (dIndex - 1) + fIndex, "shape", "square-min", "margin_top", 0.2);
        hold(axC(fIndex, dIndex), "on");
        temp = squeeze(mean(rho(:, :, fIndex, dIndex, :, mIndexXX), 5));
        imagesc("XData", edgesCorr, "YData", edgesCorr, "CData", temp);

        [Y, X] = find(squeeze(all(mask(:, :, fIndex, dIndex, :, mIndexXX), 5)) & ~maskBoth(:, :, fIndex, dIndex));
        arrayfun(@(x, y) plot(edgesCorr(x), edgesCorr(y), "Marker", "o", ...
            "MarkerFaceColor", "w", "MarkerEdgeColor", "k", ...
            "MarkerSize", 2, "LineWidth", 0.3, "Tag", "setPlotModeExclusion"), X, Y);

        [Y, X] = find(maskBoth(:, :, fIndex, dIndex));
        arrayfun(@(x, y) plot(edgesCorr(x), edgesCorr(y), "Marker", "pentagram", ...
            "MarkerFaceColor", "w", "MarkerEdgeColor", "k", ...
            "MarkerSize", 5, "LineWidth", 0.3, "Tag", "setPlotModeExclusion"), X, Y);

        axis(axC(fIndex, dIndex), "tight");
        xticklabels('');
        yticklabels('');
    end
end
cRange5C = mu.scaleAxes("c", [0, inf]);
cRange5C = ceil(cRange5C * 10) / 10;
mu.scaleAxes("c", cRange5C);
colormap(slanCM('YlOrRd'));
mu.setPlotMode(gcf, "pdf", "Axes.Visible", "off");
mu.exportFigure2PDF(F5C, '..\Docs\Figures\pdf\single\Figure 5C.pdf', ...
    150, 75, "expandMode", "keepratio-height");

%% Save Figure 5 panel data
D = struct();
D.meta.figure = "Figure 5";
D.meta.panel = "A";
D.meta.description = "GC time-frequency maps for standard, deviant 1.08, and deviant-minus-standard conditions in monkey X.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.meta.sourceFiles = Fig5A.sourceFiles;
D.f_Hz = Fig5A.f_Hz;
D.t_ms = Fig5A.t_ms;
D.fIdx_show = Fig5A.fIdx_show;
D.tIdx_show = Fig5A.tIdx_show;
D.dirNames = Fig5A.dirNames;
D.dirs = Fig5A.dirs;
D.chs2AvgAC = Fig5A.chs2AvgAC;
D.chs2AvgPFC = Fig5A.chs2AvgPFC;
D.condition = Fig5A.condition;
D.plot.cLim_STD_DEV = [4, 14] * 1e-3;
D.plot.cLim_DIFF = [0, 5] * 1e-3;
D.plot.colormap = "jet";
save(fullfile(figDir, "Fig5A_GC_TFR_XX.mat"), "D", "-v7.3");

D = struct();
D.meta.figure = "Figure 5";
D.meta.panel = "B";
D.meta.description = "Theta-band GC topographic maps for standard, deviant 1.08, and deviant-minus-standard conditions in monkey X. The deviant-minus-standard significance mask is from the [0 100] ms theta day-combined permutation test.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.dirNames = Fig5B.dirNames;
D.dirNamesStat = Fig5B.dirNamesStat;
D.dirs = Fig5B.dirs;
D.thetaBandIndex = Fig5B.thetaBandIndex;
D.thetaBand_Hz = Fig5B.thetaBand_Hz;
D.timeWindowIndex = Fig5B.timeWindowIndex;
D.timeWindow_ms = Fig5B.timeWindow_ms;
D.alpha = Fig5B.alpha;
D.STD = Fig5B.STD;
D.DEV = Fig5B.DEV;
D.DIFF = Fig5B.DIFF;
D.pTheta = Fig5B.pTheta;
D.pMaskTheta = Fig5B.pMaskTheta;
D.permutationStat = Fig5B.permutationStat;
D.plot.cLim_STD_DEV = [5, 15] * 1e-3;
D.plot.diffTheta_cRange = Fig5B.plot.diffTheta_cRange;
D.plot.colormap = "flipud(slanCM('RdYlBu'))";
save(fullfile(figDir, "Fig5B_theta_GC_topomap_XX.mat"), "D", "-v7.3");

D = struct();
D.meta.figure = "Figure 5";
D.meta.panel = "C";
D.meta.description = "Cross-ratio Spearman correlation matrices of deviance-related differential GC topographies for monkey X.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.sourceFiles = Fig5C.sourceFiles;
D.rho = Fig5C.rho(:, :, :, :, :, mIndexXX);
D.p = Fig5C.p(:, :, :, :, :, mIndexXX);
D.maskOneMonkey = Fig5C.mask(:, :, :, :, :, mIndexXX);
D.maskBothMonkeys = Fig5C.maskBoth;
D.dirNames = Fig5C.dirNames;
D.fBands = Fig5C.fBands;
D.fRanges = Fig5C.fRanges;
D.tRanges_ms = Fig5C.tRanges_ms;
D.edges_ms = Fig5C.edges_ms;
D.alpha = Fig5C.alpha;
D.plot.cRange = cRange5C;
D.plot.colormap = "slanCM('YlOrRd')";
save(fullfile(figDir, "Fig5C_cross_ratio_GC_correlation_XX.mat"), "D", "-v7.3");

fprintf("Saved Figure 5 panel data to:\n%s\n", figDir);
