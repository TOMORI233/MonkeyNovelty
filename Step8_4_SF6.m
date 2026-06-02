%% Step8_6_SF6
% Supplementary Figure 6A-B
% Sorted channel-by-time F-value maps for deviance-related responses.
% Structure:
%   1) Load and compute all panel data
%   2) Plot SFigure 6A-B
%   3) Save one MAT file per panel for Zenodo
%
% Notes:
%   - No local functions.
%   - No mixed upload MAT files.
%   - Only final panel-level MAT files are saved.

ccc;

%% Paths
MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\**\7-10Freq Active\*\PE Data_*.mat");
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_06");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 350];
windowPlot = [0, 600];

colors = cellfun(@(x) x / 255, ...
    {[128 128 128], [0 0 0], [40 90 169], [255 128 0], [255 0 0]}, ...
    "UniformOutput", false);

monkeyCodes = ["XX", "CC"];
monkeyLabels = ["X", "C"];
panelLabels = ["A", "B"];

%% Load time axis from the first PE data file only
data0 = load(MATPATHs{1}, "windowPE", "fs", "trialsECOG");
window = data0.windowPE;
fs = data0.fs;
t = linspace(window(1), window(2), size(data0.trialsECOG{1}, 2));

%% Compute all panel data first
Res = struct([]);

for mIndex = 1:numel(monkeyCodes)
    MONKEY = monkeyCodes(mIndex);
    monkeyLabel = monkeyLabels(mIndex);

    idxPath = find(contains(SAVEPATHs, ['\', char(MONKEY), '\']), 1);
    if isempty(idxPath)
        warning("No population stat path found for monkey %s. Skipped.", MONKEY);
        continue;
    end

    statPath = SAVEPATHs{idxPath};

    chs2AvgAC = eval([char(MONKEY), '_chs2AvgAC']);
    chs2AvgPFC = eval([char(MONKEY), '_chs2AvgPFC']);
    chs2AvgAC = chs2AvgAC(:);
    chs2AvgPFC = chs2AvgPFC(:);

    statAC = load(fullfile(statPath, 'PE stat_AC.mat')).stat;
    statPFC = load(fullfile(statPath, 'PE stat_PFC.mat')).stat;

    %% AC F-value map
    maskAC = statAC.mask;
    fAC = statAC.stat .* maskAC;

    firstSigIdxAC_all = nan(size(fAC, 1), 1);
    firstSigTimeAC_all = nan(size(fAC, 1), 1);
    for ch = 1:size(fAC, 1)
        idx = find(fAC(ch, :) > 0, 1, "first");
        if ~isempty(idx)
            firstSigIdxAC_all(ch) = idx;
            firstSigTimeAC_all(ch) = t(idx);
        end
    end

    sortKeyAC = firstSigIdxAC_all(chs2AvgAC);
    sortKeyAC(isnan(sortKeyAC)) = inf;
    [~, orderAC] = sort(sortKeyAC, "ascend");
    chOrderAC = chs2AvgAC(orderAC);
    firstSigIdxAC = firstSigIdxAC_all(chOrderAC);
    firstSigTimeAC = firstSigTimeAC_all(chOrderAC);
    fAC_sorted = fAC(chOrderAC, :);

    %% PFC F-value map
    maskPFC = statPFC.mask;
    fPFC = statPFC.stat .* maskPFC;

    firstSigIdxPFC_all = nan(size(fPFC, 1), 1);
    firstSigTimePFC_all = nan(size(fPFC, 1), 1);
    for ch = 1:size(fPFC, 1)
        idx = find(fPFC(ch, :) > 0, 1, "first");
        if ~isempty(idx)
            firstSigIdxPFC_all(ch) = idx;
            firstSigTimePFC_all(ch) = t(idx);
        end
    end

    sortKeyPFC = firstSigIdxPFC_all(chs2AvgPFC);
    sortKeyPFC(isnan(sortKeyPFC)) = inf;
    [~, orderPFC] = sort(sortKeyPFC, "ascend");
    chOrderPFC = chs2AvgPFC(orderPFC);
    firstSigIdxPFC = firstSigIdxPFC_all(chOrderPFC);
    firstSigTimePFC = firstSigTimePFC_all(chOrderPFC);
    fPFC_sorted = fPFC(chOrderPFC, :);

    %% Store computed data
    Res(mIndex).MONKEY = MONKEY;
    Res(mIndex).monkeyLabel = monkeyLabel;
    Res(mIndex).panel = panelLabels(mIndex);
    Res(mIndex).statPath = string(statPath);

    Res(mIndex).AC.channelsIncluded = chs2AvgAC;
    Res(mIndex).AC.channelOrderSorted = chOrderAC;
    Res(mIndex).AC.firstSigIdx_sorted = firstSigIdxAC;
    Res(mIndex).AC.firstSigTime_ms_sorted = firstSigTimeAC;
    Res(mIndex).AC.fValue_sorted = fAC_sorted;
    Res(mIndex).AC.fValue_full = fAC;
    Res(mIndex).AC.mask_full = maskAC;

    Res(mIndex).PFC.channelsIncluded = chs2AvgPFC;
    Res(mIndex).PFC.channelOrderSorted = chOrderPFC;
    Res(mIndex).PFC.firstSigIdx_sorted = firstSigIdxPFC;
    Res(mIndex).PFC.firstSigTime_ms_sorted = firstSigTimePFC;
    Res(mIndex).PFC.fValue_sorted = fPFC_sorted;
    Res(mIndex).PFC.fValue_full = fPFC;
    Res(mIndex).PFC.mask_full = maskPFC;
end

%% Plot SFigure 6A-B
FigFVal = figure;
axAll = gobjects(2, numel(monkeyCodes));

cm = slanCM('YlOrRd');
cm(1, :, :) = [1, 1, 1];

for mIndex = 1:numel(Res)
    ax = gobjects(2, 1);

    %% AC
    ax(1) = mu.subplot(FigFVal, 2, 2, mIndex, [0.5, 1], ...
        "alignment", "right-bottom", ...
        "margins", [.05, .05, 0, .05]);
    hold(ax(1), "on");

    imagesc(ax(1), ...
        "XData", t, ...
        "YData", 1:numel(Res(mIndex).AC.channelOrderSorted), ...
        "CData", Res(mIndex).AC.fValue_sorted);

    plot(ax(1), ...
        Res(mIndex).AC.firstSigTime_ms_sorted, ...
        1:numel(Res(mIndex).AC.channelOrderSorted), ...
        "Color", [0, 0, 0], ...
        "LineWidth", 1);

    ylim(ax(1), [0, numel(Res(mIndex).AC.channelOrderSorted) + 1]);
    xticklabels(ax(1), '');
    yticklabels(ax(1), '');

    %% PFC
    ax(2) = mu.subplot(FigFVal, 2, 2, mIndex + 2, [0.5, 1], ...
        "alignment", "right-top", ...
        "margins", [.05, .05, .05, 0]);
    hold(ax(2), "on");

    imagesc(ax(2), ...
        "XData", t, ...
        "YData", 1:numel(Res(mIndex).PFC.channelOrderSorted), ...
        "CData", flipud(Res(mIndex).PFC.fValue_sorted));

    plot(ax(2), ...
        flip(Res(mIndex).PFC.firstSigTime_ms_sorted), ...
        1:numel(Res(mIndex).PFC.channelOrderSorted), ...
        "Color", [0, 0, 0], ...
        "LineWidth", 1);

    ylim(ax(2), [0, numel(Res(mIndex).PFC.channelOrderSorted) + 1]);
    yticklabels(ax(2), '');

    mu.scaleAxes(ax, "x", windowPlot);
    set(ax, "XTick", 0:200:600);
    mu.scaleAxes(ax, "c", [0, inf]);
    arrayfun(@(x) colormap(x, cm), ax);

    Res(mIndex).plot.cLim = get(ax(1), "CLim");
    Res(mIndex).plot.windowPlot_ms = windowPlot;
    Res(mIndex).plot.xTick_ms = 0:200:600;
    Res(mIndex).plot.colormap = "slanCM('YlOrRd') with first color set to white";

    axAll(:, mIndex) = ax;
end

mu.setPlotMode(FigFVal, "pdf", "Axes.YAxis.Visible", "off");
mu.exportFigure2PDF(FigFVal, '..\Docs\Figures\pdf\single\SFigure 6AB.pdf', 160, 80, "expandMode", "keepratio-width");

%% Save one independent MAT file per panel
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

for mIndex = 1:numel(Res)
    D = struct();

    D.meta.figure = "Supplementary Figure 6";
    D.meta.panel = Res(mIndex).panel;
    D.meta.description = "Sorted channel-by-time F-value maps for deviance-related responses in AC and PFC.";
    D.meta.monkeyCode = Res(mIndex).MONKEY;
    D.meta.monkeyLabel = Res(mIndex).monkeyLabel;
    D.meta.condition = "Active";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceStatPath = Res(mIndex).statPath;
    D.meta.note = "Channels were sorted by first significant time. F-values outside the significant mask were set to zero.";

    D.time_ms = t(:);
    D.window_ms = window;
    D.windowStat_ms = windowStat;
    D.alpha = alphaVal;

    D.AC.channelsIncluded = Res(mIndex).AC.channelsIncluded;
    D.AC.channelOrderSorted = Res(mIndex).AC.channelOrderSorted;
    D.AC.fValue_sorted = Res(mIndex).AC.fValue_sorted;
    D.AC.firstSigIdx_sorted = Res(mIndex).AC.firstSigIdx_sorted;
    D.AC.firstSigTime_ms_sorted = Res(mIndex).AC.firstSigTime_ms_sorted;
    D.AC.fValue_full = Res(mIndex).AC.fValue_full;
    D.AC.mask_full = Res(mIndex).AC.mask_full;

    D.PFC.channelsIncluded = Res(mIndex).PFC.channelsIncluded;
    D.PFC.channelOrderSorted = Res(mIndex).PFC.channelOrderSorted;
    D.PFC.fValue_sorted = Res(mIndex).PFC.fValue_sorted;
    D.PFC.firstSigIdx_sorted = Res(mIndex).PFC.firstSigIdx_sorted;
    D.PFC.firstSigTime_ms_sorted = Res(mIndex).PFC.firstSigTime_ms_sorted;
    D.PFC.fValue_full = Res(mIndex).PFC.fValue_full;
    D.PFC.mask_full = Res(mIndex).PFC.mask_full;

    D.plot = Res(mIndex).plot;

    save(fullfile(figDir, sprintf("SFig6%s_%s_deviance_Fvalue_sorted_map.mat", ...
        Res(mIndex).panel, Res(mIndex).MONKEY)), "D", "-v7.3");
end

fprintf("Saved Supplementary Figure 6 panel data to:\n%s\n", figDir);
