%%% Supplementary Figure 8
% Multi-band deviant-minus-standard GC topographic maps in active condition.
%
% Updated STAT source:
%   This version no longer reads the old:
%       ..\MAT Data\granger statistics\PE\**\average\**\*Active\grangerstat.mat
%
%   Instead, each frequency band uses the day-combined permutation-test
%   results stored in:
%       ..\MAT Data\granger result stat\PE\[0-100] delta\day-combined\<MONKEY>\*.mat
%       ..\MAT Data\granger result stat\PE\[0-100] theta\day-combined\<MONKEY>\*.mat
%       ..\MAT Data\granger result stat\PE\[0-100] alpha\day-combined\<MONKEY>\*.mat
%       ..\MAT Data\granger result stat\PE\[0-100] beta\day-combined\<MONKEY>\*.mat
%       ..\MAT Data\granger result stat\PE\[0-100] gamma\day-combined\<MONKEY>\*.mat
%
% Structure:
%   1) Load day-combined permutation-test files for each monkey and band
%   2) Reconstruct AC/PFC topographic maps from res.dGC_obs and res.dGC_perm
%   3) Compute one-tailed permutation p values and BH-FDR masks per map
%   4) Draw SFigure 8 for each monkey
%   5) Save one independent MAT file per panel/monkey
%
% Notes:
%   - No local functions.
%   - Same day-combined permutation logic as Figure 5B-3.
%   - Row convention in each day-combined file:
%       odd rows  : AC seed -> PFC target
%       even rows : PFC target -> AC seed

ccc;

%% Paths
ROOTPATH = "..\MAT Data\granger result stat\PE";

bandNames = ["delta", "theta", "alpha", "beta", "gamma"];
bandFolders = "[0-100] " + bandNames;

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_08");

if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;
selectIdx = 1; % [0, 100] ms
selectTimeWindow_ms = [0, 100];

MONKEYs = ["XX", "CC"];
monkeyLabels = ["X", "C"];
panels = ["A", "B"];

nAC_map = 64;
nPFC_map = 64;

fWinIndex_perm = 1;
tWinIndex_perm = 1;

% Keep field names compatible with Figure 5B/SFigure 8 scripts.
dirNames = { ...
    'grangerspctrm_AC2PFC_topoAC'; ...
    'grangerspctrm_AC2PFC_topoPFC'; ...
    'grangerspctrm_PFC2AC_topoAC'; ...
    'grangerspctrm_PFC2AC_topoPFC' ...
};

% Plot order inherited from the old SFigure 8:
%   AC->PFC|AC, AC->PFC|PFC, PFC->AC|PFC, PFC->AC|AC
dpool = [1, 2, 4, 3];

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = numel(dirNames);
nBand = numel(bandNames);

% Prefer plotConfig labels when available.
if exist("fBands", "var") && numel(fBands) >= 6
    fBandsPlot = string(fBands(2:end));
else
    fBandsPlot = bandNames;
end

if exist("fRanges", "var") && numel(fRanges) >= 6
    fRangesPlot = fRanges(2:end);
else
    fRangesPlot = cell(nBand, 1);
end

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Load and compute all data
SFig8 = struct([]);

for mIndex = 1:numel(MONKEYs)

    MONKEY = MONKEYs(mIndex);

    fprintf("\n========================================================\n");
    fprintf("Current monkey: %s\n", MONKEY);

    SFig8(mIndex).MONKEY = MONKEY;
    SFig8(mIndex).monkeyLabel = monkeyLabels(mIndex);
    SFig8(mIndex).panel = panels(mIndex);
    SFig8(mIndex).condition = "Active";
    SFig8(mIndex).sourceFilesByBand = cell(nBand, 1);
    SFig8(mIndex).sourceRootByBand = strings(nBand, 1);
    SFig8(mIndex).nPermEachOriginal = cell(nBand, 1);
    SFig8(mIndex).nPermUse = nan(nBand, 1);
    SFig8(mIndex).nPermWasTruncated = false(nBand, 1);

    for dIndex = 1:nDir
        SFig8(mIndex).map.(dirNames{dIndex}) = nan(64, nBand);
        SFig8(mIndex).p.(dirNames{dIndex}) = nan(64, nBand);
        SFig8(mIndex).pMaskFDR.(dirNames{dIndex}) = false(64, nBand);
    end

    for bIndex = 1:nBand

        statRoot = fullfile(ROOTPATH, bandFolders(bIndex), "day-combined", MONKEY);
        PERMSTATPATHs = dir(fullfile(statRoot, "*.mat"));
        PERMSTATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), PERMSTATPATHs, "UniformOutput", false);
        PERMSTATPATHs = PERMSTATPATHs(:);

        fprintf("\n--------------------------------------------------------\n");
        fprintf("Band: %s\n", bandNames(bIndex));
        fprintf("STAT root: %s\n", statRoot);
        fprintf("nFile = %d\n", numel(PERMSTATPATHs));

        if isempty(PERMSTATPATHs)
            error("No day-combined permutation-test files found for monkey %s, band %s in %s.", ...
                MONKEY, bandNames(bIndex), statRoot);
        end

        SFig8(mIndex).sourceRootByBand(bIndex) = string(statRoot);
        SFig8(mIndex).sourceFilesByBand{bIndex} = string(PERMSTATPATHs(:));

        %% First pass: infer nPerm for all files in this band/monkey
        nPermEach = nan(numel(PERMSTATPATHs), 1);

        for iFile = 1:numel(PERMSTATPATHs)

            Sperm = load(PERMSTATPATHs{iFile}, "res");

            if ~isfield(Sperm, "res")
                error("No variable named res in %s.", PERMSTATPATHs{iFile});
            end

            res = Sperm.res;

            if ~isfield(res, "dGC_obs") || ~isfield(res, "dGC_perm")
                error("res in %s must contain dGC_obs and dGC_perm.", PERMSTATPATHs{iFile});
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

            nPerm = numel(res.dGC_perm) / prod(szObs);

            if abs(nPerm - round(nPerm)) > eps || nPerm < 1
                error("Cannot infer nPerm from dGC_perm size in %s.", PERMSTATPATHs{iFile});
            end

            nPermEach(iFile) = round(nPerm);
        end

        nPermUse = min(nPermEach);

        if numel(unique(nPermEach)) > 1
            warning( ...
                "SFig8:nPermMismatch", ...
                "nPerm mismatch in monkey %s, band %s: [%s]. Using minimum nPerm = %d and truncating larger permutation arrays.", ...
                MONKEY, bandNames(bIndex), strjoin(string(nPermEach(:).'), ", "), nPermUse ...
            );
        end

        SFig8(mIndex).nPermEachOriginal{bIndex} = nPermEach;
        SFig8(mIndex).nPermUse(bIndex) = nPermUse;
        SFig8(mIndex).nPermWasTruncated(bIndex) = any(nPermEach ~= nPermUse);

        %% Containers for this band
        pfcObs_AC2PFC = cell(nPFC_map, 1);
        pfcObs_PFC2AC = cell(nPFC_map, 1);
        pfcPerm_AC2PFC = cell(nPFC_map, 1);
        pfcPerm_PFC2AC = cell(nPFC_map, 1);

        acObs_AC2PFC = cell(nAC_map, 1);
        acObs_PFC2AC = cell(nAC_map, 1);
        acPerm_AC2PFC = cell(nAC_map, 1);
        acPerm_PFC2AC = cell(nAC_map, 1);

        %% Second pass: aggregate observed and permutation values
        for iFile = 1:numel(PERMSTATPATHs)

            Sperm = load(PERMSTATPATHs{iFile}, "res");
            res = Sperm.res;

            nChanCmb = size(res.dGC_obs, 1);

            if isfield(res, "frange") && ~isempty(res.frange)
                nFWin_perm = size(res.frange, 1);
                if isempty(fRangesPlot{bIndex})
                    fRangesPlot{bIndex} = res.frange(1, :);
                end
            else
                nFWin_perm = max(1, size(res.dGC_obs, 2));
            end

            if isfield(res, "trange") && ~isempty(res.trange)
                nTWin_perm = size(res.trange, 1);
                if ~isfield(SFig8(mIndex), "trangeByBand")
                    SFig8(mIndex).trangeByBand = cell(nBand, 1);
                end
                SFig8(mIndex).trangeByBand{bIndex} = res.trange(1, :);
            else
                nTWin_perm = max(1, size(res.dGC_obs, 3));
            end

            szObs = [nChanCmb, nFWin_perm, nTWin_perm];

            if numel(res.dGC_obs) ~= prod(szObs)
                error("dGC_obs size mismatch in %s.", PERMSTATPATHs{iFile});
            end

            dGC_obs = reshape(res.dGC_obs, szObs);

            nPerm = round(numel(res.dGC_perm) / prod(szObs));
            dGC_perm = reshape(res.dGC_perm, [szObs, nPerm]);

            if nPerm > nPermUse
                dGC_perm = dGC_perm(:, :, :, 1:nPermUse);
            elseif nPerm < nPermUse
                error("Internal nPerm error in %s.", PERMSTATPATHs{iFile});
            end

            if isfield(res, "seedChannel")
                seedCh = double(res.seedChannel);
            else
                [~, fileNameOnly] = fileparts(PERMSTATPATHs{iFile});
                seedTok = regexp(fileNameOnly, 'AC-CH(\d+)', 'tokens', 'once');
                if isempty(seedTok)
                    error("Cannot parse AC seed channel from %s.", PERMSTATPATHs{iFile});
                end
                seedCh = str2double(seedTok{1});
            end

            if isfield(res, "targetChannels")
                targetChs = double(res.targetChannels(:)');
            else
                [~, fileNameOnly] = fileparts(PERMSTATPATHs{iFile});
                targetTok = regexp(fileNameOnly, 'PFC-CH(\d+)-CH(\d+)', 'tokens', 'once');
                if isempty(targetTok)
                    targetChs = 1:nPFC_map;
                else
                    targetChs = str2double(targetTok{1}):str2double(targetTok{2});
                end
            end

            if numel(targetChs) * 2 > size(dGC_obs, 1)
                error("Row number mismatch in %s. Expected at least %d rows for %d target channels, got %d.", ...
                    PERMSTATPATHs{iFile}, numel(targetChs) * 2, numel(targetChs), size(dGC_obs, 1));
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

        %% Compute map values and one-tailed p values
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

        %% BH-FDR across channels within each map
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

        %% Attach to SFig8 with Figure 5B-compatible field names
        SFig8(mIndex).map.grangerspctrm_AC2PFC_topoAC(:, bIndex) = ac_AC2PFC;
        SFig8(mIndex).p.grangerspctrm_AC2PFC_topoAC(:, bIndex) = ac_AC2PFC_p;
        SFig8(mIndex).pMaskFDR.grangerspctrm_AC2PFC_topoAC(:, bIndex) = ac_AC2PFC_sig;

        SFig8(mIndex).map.grangerspctrm_AC2PFC_topoPFC(:, bIndex) = pfc_AC2PFC;
        SFig8(mIndex).p.grangerspctrm_AC2PFC_topoPFC(:, bIndex) = pfc_AC2PFC_p;
        SFig8(mIndex).pMaskFDR.grangerspctrm_AC2PFC_topoPFC(:, bIndex) = pfc_AC2PFC_sig;

        SFig8(mIndex).map.grangerspctrm_PFC2AC_topoPFC(:, bIndex) = pfc_PFC2AC;
        SFig8(mIndex).p.grangerspctrm_PFC2AC_topoPFC(:, bIndex) = pfc_PFC2AC_p;
        SFig8(mIndex).pMaskFDR.grangerspctrm_PFC2AC_topoPFC(:, bIndex) = pfc_PFC2AC_sig;

        SFig8(mIndex).map.grangerspctrm_PFC2AC_topoAC(:, bIndex) = ac_PFC2AC;
        SFig8(mIndex).p.grangerspctrm_PFC2AC_topoAC(:, bIndex) = ac_PFC2AC_p;
        SFig8(mIndex).pMaskFDR.grangerspctrm_PFC2AC_topoAC(:, bIndex) = ac_PFC2AC_sig;
    end
end

%% Plot and save
for mIndex = 1:numel(SFig8)

    Fig = figure;
    clearvars ax

    for dIndex = 1:nDir
        for bIndex = 1:nBand

            fieldThis = dirNames{dpool(dIndex)};

            ax(dIndex, bIndex) = mu.subplot(nDir, nBand, ...
                nBand * (dIndex - 1) + bIndex, ...
                "shape", "square-min");

            temp = SFig8(mIndex).map.(fieldThis)(:, bIndex);
            maskTemp = SFig8(mIndex).pMaskFDR.(fieldThis)(:, bIndex);

            SFig8(mIndex).plotMask{dIndex, bIndex} = maskTemp(:);

            mu_topoplotArray(temp, [8, 8], ...
                "contourOpt", "on", ...
                "contourVal", maskTemp, ...
                "ContourLineWidth", 0.5, ...
                "ContourTh", 0.4, ...
                "marker", "o", ...
                "MarkerSize", 6, ...
                "MarkerLineWidth", 0.3);
        end
    end

    colormap(flipud(slanCM('RdYlBu')));
    cRange = mu.scaleAxes(ax, "c", "off", "symOpt", "max");
    cb = mu.colorbar("Interval", 0.05, "ShowLimOnly", true, "ScaleFactor", 1e3, "Format", '%.1f');
    set(ax, "LineWidth", 1.5);

    mu.setPlotMode(Fig, "Axes.Visible", "off");
    delete(cb);
    mu.exportFigure2PDF(Fig, ...
        ['..\Docs\Figures\pdf\single\SFigure 8-', char(SFig8(mIndex).MONKEY), '.pdf'], ...
        160, 80, "expandMode", "keepratio-height");

    %% Save one independent MAT file per panel/monkey
    D = struct();

    D.meta.figure = "Supplementary Figure 8";
    D.meta.panel = SFig8(mIndex).panel;
    D.meta.description = "Multi-band deviant-minus-standard GC topographic maps during active deviant processing. Maps and significance masks are reconstructed from [0 100] ms day-combined permutation-test results for each frequency band.";
    D.meta.monkeyCode = SFig8(mIndex).MONKEY;
    D.meta.monkeyLabel = SFig8(mIndex).monkeyLabel;
    D.meta.condition = "Active";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceRootByBand = SFig8(mIndex).sourceRootByBand;
    D.meta.sourceFilesByBand = SFig8(mIndex).sourceFilesByBand;

    D.dirNames = string(dirNames(:));
    D.dirs = string(dirs(:));
    D.dpool = dpool;
    D.bandNames = bandNames(:);
    D.bandFolders = bandFolders(:);
    D.fBands = fBandsPlot(:);
    D.fRanges = fRangesPlot;
    D.selectIdx = selectIdx;
    D.timeWindow_ms = selectTimeWindow_ms;
    D.alpha = alphaVal;

    D.map = SFig8(mIndex).map;
    D.p = SFig8(mIndex).p;
    D.pMaskFDR = SFig8(mIndex).pMaskFDR;
    D.plotMaskFDR = SFig8(mIndex).plotMask;

    D.permutationStat.source = "day-combined [0 100] ms band-specific permutation test";
    D.permutationStat.root = string(ROOTPATH);
    D.permutationStat.bandFolders = bandFolders(:);
    D.permutationStat.fWinIndex = fWinIndex_perm;
    D.permutationStat.tWinIndex = tWinIndex_perm;
    D.permutationStat.pDefinition = "one-tailed permutation p = (1 + sum(perm >= obs)) / (nPerm + 1)";
    D.permutationStat.fdrMethod = "BH/pdep across valid channels within each map";
    D.permutationStat.nPermEachOriginal = SFig8(mIndex).nPermEachOriginal;
    D.permutationStat.nPermUse = SFig8(mIndex).nPermUse;
    D.permutationStat.nPermWasTruncated = SFig8(mIndex).nPermWasTruncated;
    if isfield(SFig8(mIndex), "trangeByBand")
        D.permutationStat.trangeByBand = SFig8(mIndex).trangeByBand;
    end

    D.plot.cRange = cRange;
    D.plot.colormap = "flipud(slanCM('RdYlBu'))";
    D.plot.marker = "x";

    save(fullfile(figDir, sprintf("SFig8%s_%s_multiband_GC_topomap.mat", ...
        SFig8(mIndex).panel, SFig8(mIndex).MONKEY)), "D", "-v7.3");
end

fprintf("Saved Supplementary Figure 8 panel data to:\n%s\n", figDir);
