%%% Supplementary Figure 9
% Cross-ratio Spearman correlation matrices of deviance-related differential GC
% topographies for monkey C.
% Structure:
%   1) Compute correlation matrices across monkeys, because the marker for
%      significance in both monkeys depends on both animals
%   2) Draw Supplementary Figure 9 for monkey C
%   3) Save one independent MAT file for SFig. 9
%
% Notes:
%   - No local functions.
%   - Figure 5C for monkey X is handled in Step8_5_F5.m.

ccc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Active\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs(1:2) = []; % keep 1.04, 1.06 and 1.08

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_09");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
alphaVal = 0.05;
MONKEYs = {'CC'; 'XX'};

run("private\plotConfig.m");
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Load and reduce data into frequency bands and time windows
load(DIFFPATHs{1}, "channelcmb", "nChAC", "nChPFC", "f", "t", "tRanges", "edges");

monkeyIDs = [];
for index = 1:numel(DIFFPATHs)
    [~, ~, MONKEY] = mu.getlastpath(DIFFPATHs{index}, 2);
    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);

    load(DIFFPATHs{index}, "grangerspctrm", "monkeyID");
    clearvars -regexp "^grangerspctrm_.*_topo.*$";
    run("private\section_granger_categorization.m");
    data(index, 1) = mu.getVarsFromWorkspace("^grangerspctrm_.*_topo.*$");
    monkeyIDs = [monkeyIDs; monkeyID];
end

dirNames = fieldnames(data(1));
data = mu.addfield(data, "monkeyID", monkeyIDs);
topos = cellfun(@(x) x(strfind(x, 'topo') + 4:end), dirNames, "UniformOutput", false);

tRangesShow = tRanges(1:4);
edgesShow = edges(1:4);
fRangesShow = fRanges(2:end);
fBandsShow = fBands(2:end);
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRangesShow, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRangesShow, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

for index = 1:numel(data)
    for dIndex = 1:numel(dirNames)
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(3, data(index).(dirNames{dIndex}){:});
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, x, :), 2), fIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(2, data(index).(dirNames{dIndex}){:});
    end
end

nTime = numel(tIdx);
nFreq = numel(fIdx);
nDir = numel(dirNames);

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

%% Compute cross-ratio temporal correlations
monkeyIDs_unique = unique([data.monkeyID])';
for mIndex = 1:numel(monkeyIDs_unique)
    dataTemp = data([data.monkeyID] == monkeyIDs_unique(mIndex));
    pairs = nchoosek(1:numel(dataTemp), 2);
    npair = size(pairs, 1);
    MONKEY = MONKEYs{monkeyIDs_unique(mIndex)};
    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);
    chs2Avg = cellfun(@(x) evalin("caller", ['chs2Avg', x]), topos, "UniformOutput", false);

    if mIndex == 1
        rho = zeros(nTime, nTime, nFreq, nDir, npair, numel(monkeyIDs_unique));
        p = zeros(nTime, nTime, nFreq, nDir, npair, numel(monkeyIDs_unique));
    end

    for pIndex = 1:npair
        tempPair = dataTemp(pairs(pIndex, :));
        for dIndex = 1:nDir
            grangerspctrmTemp = cat(4, tempPair.(dirNames{dIndex})); % chan_freq_time_dratio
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

%% Plot Supplementary Figure 9: monkey C
mIndexC = find(monkeyIDs_unique == 1, 1);
Fig = figure;

for dIndex = 1:nDir
    for fIndex = 1:nFreq
        ax(fIndex, dIndex) = mu.subplot(Fig, nDir, nFreq, nFreq * (dIndex - 1) + fIndex, "shape", "square-min", "margin_top", 0.2);
        hold(ax(fIndex, dIndex), "on");
        temp = squeeze(mean(rho(:, :, fIndex, dIndex, :, mIndexC), 5));
        imagesc("XData", edgesShow, "YData", edgesShow, "CData", temp);

        [Y, X] = find(squeeze(all(mask(:, :, fIndex, dIndex, :, mIndexC), 5)) & ~maskBoth(:, :, fIndex, dIndex));
        arrayfun(@(x, y) plot(edgesShow(x), edgesShow(y), "Marker", "o", ...
            "MarkerFaceColor", "w", "MarkerEdgeColor", "k", ...
            "MarkerSize", 2, "LineWidth", 0.3, "Tag", "setPlotModeExclusion"), X, Y);

        [Y, X] = find(maskBoth(:, :, fIndex, dIndex));
        arrayfun(@(x, y) plot(edgesShow(x), edgesShow(y), "Marker", "pentagram", ...
            "MarkerFaceColor", "w", "MarkerEdgeColor", "k", ...
            "MarkerSize", 5, "LineWidth", 0.3, "Tag", "setPlotModeExclusion"), X, Y);

        axis(ax(fIndex, dIndex), "tight");
        xticklabels('');
        yticklabels('');
    end
end

cRange = mu.scaleAxes("c", [0, inf]);
cRange = ceil(cRange * 10) / 10;
mu.scaleAxes("c", cRange);
colormap(slanCM('YlOrRd'));
mu.setPlotMode(gcf, "pdf", "Axes.Visible", "off");
mu.exportFigure2PDF(Fig, '..\Docs\Figures\pdf\single\SFigure 9.pdf', 150, 75, "expandMode", "keepratio-height");

%% Save Supplementary Figure 9 data
D = struct();
D.meta.figure = "Supplementary Figure 9";
D.meta.panel = "A";
D.meta.description = "Cross-ratio Spearman correlation matrices of deviance-related differential GC topographies for monkey C.";
D.meta.monkeyCode = "CC";
D.meta.monkeyLabel = "C";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.meta.sourceFiles = string(DIFFPATHs(:));

D.rho = rho(:, :, :, :, :, mIndexC);
D.p = p(:, :, :, :, :, mIndexC);
D.maskOneMonkey = mask(:, :, :, :, :, mIndexC);
D.maskBothMonkeys = maskBoth;
D.dirNames = string(dirNames(:));
D.dirs = string(dirs(:));
D.fBands = string(fBandsShow(:));
D.fRanges = fRangesShow;
D.tRanges_ms = tRangesShow;
D.edges_ms = edgesShow;
D.alpha = alphaVal;
D.plot.cRange = cRange;
D.plot.colormap = "slanCM('YlOrRd')";
D.plot.markerOneMonkey = "o";
D.plot.markerBothMonkeys = "pentagram";

save(fullfile(figDir, "SFig9_cross_ratio_GC_correlation_CC.mat"), "D", "-v7.3");

fprintf("Saved Supplementary Figure 9 panel data to:\n%s\n", figDir);
