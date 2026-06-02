%%% Supplementary Figure 3A-F
% Structure:
%   1) Compute all 400-ms ISI data for monkey X and C
%   2) Plot Supplementary Fig. 3A-F
%   3) Save only Prediction XX ext.mat / Prediction CC ext.mat as intermediate files
%   4) Save final panel-level Zenodo MAT files at the end
%
% Notes:
%   - No local functions are used.
%   - Bootstrap slopes are cached inside Prediction XX ext.mat / Prediction CC ext.mat.
%   - No per-monkey SFig3D/F source MAT files are saved.

ccc;

%% Settings
run("private\plotConfig.m");

alphaVal = 0.05;
scaleFactor = 1e2;

fRange = [0, 70]; % Hz
T = 10e3; % ms

order_selected = 5:9;
ncmb = 20;
nbootstrap = 1e3;

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_03");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

colorsOrder = {[0 0 0], [0.5, 0.5, 0.5], ...
               [0.96 0.5 0.2], [0.98 0.64 0.39], [0.99 0.76 0.58], [1 0.89 0.81], ...
               [0.98 0.8 0.81], [0.96 0.58 0.6], [0.95 0.42 0.44], [0.93 0.17 0.18]}';

colorsSlope = {'#84348C', '#84348C', '#4FB352', '#4FB352'};
colorsTrace = {'#0072B2', '#D55E00', '#CC79A7'};

% Example channels for 400-ms ISI, monkey X
exampleChAC_pos  = 52; % SFig. 3A/C
exampleChPFC_pos = 30; % SFig. 3B/C
exampleChAC_neg  = 25; % SFig. 3C

%% Compute all required data
R = struct();

for mIndex = 1:2

    if mIndex == 1
        MONKEY = 'XX';
        monkeyLabel = "X";
        needExamplePanels = true;
        RAWPATHsAC = dir("..\MAT Data\pre (re-referenced ext)\single\XX\7-10Freq Active\**\Prediction Data_AC.mat");
        RAWPATHsPFC = dir("..\MAT Data\pre (re-referenced ext)\single\XX\7-10Freq Active\**\Prediction Data_PFC.mat");
    else
        MONKEY = 'CC';
        monkeyLabel = "C";
        needExamplePanels = false;
        dayStr = 'cc20221019'; % 400-ms ISI session
        RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced ext)\single\', MONKEY, '\7-10Freq Active\', dayStr, '\Prediction Data_AC.mat' ]);
        RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced ext)\single\', MONKEY, '\7-10Freq Active\', dayStr, '\Prediction Data_PFC.mat']);
    end

    %% Paths
    RAWPATHsAC  = sort(arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false));
    RAWPATHsPFC = sort(arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false));

    %% Load
    dataRawAC  = cellfun(@load, RAWPATHsAC);
    dataRawPFC = cellfun(@load, RAWPATHsPFC);

    load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
    nSTDs = unique([trialAll.stdNum])';
    window = [0, max(nSTDs) * ISI];
    t = window(1):1 / fs * 1000:window(2);
    windowSlope = [order_selected(1) - 1, order_selected(end)] * ISI;

    fRangesExt = fRanges;
    fRangesExt{1} = [-0.2, 0.2] + 1e3 / ISI; % 2.3-2.7 Hz for 400-ms ISI

    trialAll = cat(1, dataRawAC.trialAll);
    trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
    trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
    channelsAC = 1:size(trialsECOG_AC{1}, 1);
    channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

    %% Bootstrap trial groups
    [trialsECOG_AC_bs, trialsECOG_PFC_bs] = deal(cell(numel(nSTDs), 1));
    for nIndex = 1:numel(nSTDs)
        trialsECOG_AC_bs{nIndex} = mu.cutdata(trialsECOG_AC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
        trialsECOG_PFC_bs{nIndex} = mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
    end

    %% Grand average and CWT
    temp = arrayfun(@(x) mu.cutdata(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
    temp = cat(1, temp{:});
    chMeanAC = mu.calchMean(temp, "tail");
    chErrAC = mu.calchFunc(@mu.se, temp, "tail");
    [cwtresAC0, f, ~] = mu.cwt(chMeanAC, fs, "outType", "amp", "tPad", T / 1e3, "mode", "GPU");
    cwtresAC0 = squeeze(cwtresAC0);

    temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
    temp = cat(1, temp{:});
    chMeanPFC = mu.calchMean(temp, "tail");
    chErrPFC = mu.calchFunc(@mu.se, temp, "tail");
    [cwtresPFC0, ~, ~] = mu.cwt(chMeanPFC, fs, "outType", "amp", "tPad", T / 1e3, "mode", "GPU");
    cwtresPFC0 = squeeze(cwtresPFC0);

    %% Prediction tuning, 400-ms repetition-rate magnitude slopes
    tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;
    [p_fit_AC, p_fit_PFC] = deal(cell(length(fRangesExt), 1));

    for fIndex = 1:length(fRangesExt)
        fIdx = arrayfun(@(x) dsearchn(f, x), fRangesExt{fIndex});
        fIdx = fIdx(2):fIdx(1);

        cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
        cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

        p_fit_AC{fIndex, 1}  = mu.rowfun(@(x) polyfit(t(tIdx) * 1e-3, x(tIdx), 1), cwtresAC, "UniformOutput", false);
        p_fit_PFC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx) * 1e-3, x(tIdx), 1), cwtresPFC, "UniformOutput", false);

        if fIndex == 1
            pwAC = cwtresAC;
            pwPFC = cwtresPFC;
        end
    end

    %% Bootstrap slope significance, cached in Prediction XX/CC ext.mat
    predictionCachePath = fullfile("..", "MAT Data", "figure data", sprintf("Prediction %s ext.mat", MONKEY));
    useBootstrapCache = true;

    if exist(predictionCachePath, "file")
        cacheData = load(predictionCachePath, "slopeAC_bs", "slopePFC_bs", "slopeInfo");

        hasBootstrap = isfield(cacheData, "slopeAC_bs") && isfield(cacheData, "slopePFC_bs");
        sizeOK = hasBootstrap && ...
                 isequal(size(cacheData.slopeAC_bs), [numel(channelsAC), nbootstrap]) && ...
                 isequal(size(cacheData.slopePFC_bs), [numel(channelsPFC), nbootstrap]);

        infoOK = false;
        if isfield(cacheData, "slopeInfo")
            infoOK = isequal(cacheData.slopeInfo.orderSelected, order_selected) && ...
                     isequal(cacheData.slopeInfo.freqBand_Hz, fRangesExt{1}) && ...
                     isequal(cacheData.slopeInfo.windowSlope_ms, windowSlope) && ...
                     cacheData.slopeInfo.nbootstrap == nbootstrap;
        end

        if sizeOK && infoOK
            slopeAC_bs = cacheData.slopeAC_bs;
            slopePFC_bs = cacheData.slopePFC_bs;
            useBootstrapCache = true;
            fprintf("Loaded cached 400-ms bootstrap slopes from %s\n", predictionCachePath);
        end

        clear cacheData
    end

    if ~useBootstrapCache
        fprintf("Computing 400-ms bootstrap slopes for monkey %s ...\n", MONKEY);
        [slopeAC_bs, slopePFC_bs] = deal(nan(numel(channelsAC), nbootstrap));

        for bIndex = 1:nbootstrap
            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_AC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopeAC_bs(:, bIndex) = calSlope(temp, fs, t, fRangesExt{1}, windowSlope);

            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_PFC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopePFC_bs(:, bIndex) = calSlope(temp, fs, t, fRangesExt{1}, windowSlope);
        end
    end

    slopeAC  = cellfun(@(x) x(1), p_fit_AC{1});
    slopePFC = cellfun(@(x) x(1), p_fit_PFC{1});

    pSlopeAC = min(1, 2 * min(sum(slopeAC_bs > 0, 2), ...
                              sum(slopeAC_bs < 0, 2)) / size(slopeAC_bs, 2));

    pSlopePFC = min(1, 2 * min(sum(slopePFC_bs > 0, 2), ...
                               sum(slopePFC_bs < 0, 2)) / size(slopePFC_bs, 2));

    isSigSlopeAC  = pSlopeAC  < alphaVal;
    isSigSlopePFC = pSlopePFC < alphaVal;

    %% Store results
    R.(MONKEY).monkeyLabel = monkeyLabel;
    R.(MONKEY).RAWPATHsAC = RAWPATHsAC;
    R.(MONKEY).RAWPATHsPFC = RAWPATHsPFC;
    R.(MONKEY).ISI = ISI;
    R.(MONKEY).repeatRate_Hz = 1000 / ISI;
    R.(MONKEY).fs = fs;
    R.(MONKEY).nSTDs = nSTDs;
    R.(MONKEY).window = window;
    R.(MONKEY).windowSlope = windowSlope;
    R.(MONKEY).freqBand_Hz = fRangesExt{1};
    R.(MONKEY).t = t;
    R.(MONKEY).f = f;
    R.(MONKEY).tIdx = tIdx;
    R.(MONKEY).channelsAC = channelsAC(:);
    R.(MONKEY).channelsPFC = channelsPFC(:);
    R.(MONKEY).slopeAC = slopeAC(:);
    R.(MONKEY).slopePFC = slopePFC(:);
    R.(MONKEY).pSlopeAC = pSlopeAC(:);
    R.(MONKEY).pSlopePFC = pSlopePFC(:);
    R.(MONKEY).isSigSlopeAC = isSigSlopeAC(:);
    R.(MONKEY).isSigSlopePFC = isSigSlopePFC(:);
    R.(MONKEY).slopeAC_bs = slopeAC_bs;
    R.(MONKEY).slopePFC_bs = slopePFC_bs;
    R.(MONKEY).p_fit_AC = p_fit_AC;
    R.(MONKEY).p_fit_PFC = p_fit_PFC;
    R.(MONKEY).pwAC = pwAC;
    R.(MONKEY).pwPFC = pwPFC;

    if needExamplePanels
        R.(MONKEY).chMeanAC = chMeanAC;
        R.(MONKEY).chErrAC = chErrAC;
        R.(MONKEY).chMeanPFC = chMeanPFC;
        R.(MONKEY).chErrPFC = chErrPFC;
        R.(MONKEY).cwtresAC0 = cwtresAC0;
        R.(MONKEY).cwtresPFC0 = cwtresPFC0;
    end

    clear dataRawAC dataRawPFC trialAll trialsECOG_AC trialsECOG_PFC trialsECOG_AC_bs trialsECOG_PFC_bs
    clear chMeanAC chErrAC chMeanPFC chErrPFC cwtresAC0 cwtresPFC0 p_fit_AC p_fit_PFC pwAC pwPFC
    clear slopeAC slopePFC pSlopeAC pSlopePFC slopeAC_bs slopePFC_bs
end

%% Load 500-ms slope data for Supplementary Figure 3E
prediction500_CC = load("..\MAT Data\figure data\Prediction CC.mat");
prediction500_XX = load("..\MAT Data\figure data\Prediction XX.mat");

if isfield(prediction500_CC, "slopeAC")
    AC_C_500 = prediction500_CC.slopeAC(:);
else
    AC_C_500 = cellfun(@(x) x(1), prediction500_CC.p_fit_AC{1});
end

if isfield(prediction500_CC, "slopePFC")
    PFC_C_500 = prediction500_CC.slopePFC(:);
else
    PFC_C_500 = cellfun(@(x) x(1), prediction500_CC.p_fit_PFC{1});
end

if isfield(prediction500_XX, "slopeAC")
    AC_X_500 = prediction500_XX.slopeAC(:);
else
    AC_X_500 = cellfun(@(x) x(1), prediction500_XX.p_fit_AC{1});
end

if isfield(prediction500_XX, "slopePFC")
    PFC_X_500 = prediction500_XX.slopePFC(:);
else
    PFC_X_500 = cellfun(@(x) x(1), prediction500_XX.p_fit_PFC{1});
end

%% Aliases for 400-ms data
AC_X_400 = R.XX.slopeAC(:);
AC_C_400 = R.CC.slopeAC(:);
PFC_X_400 = R.XX.slopePFC(:);
PFC_C_400 = R.CC.slopePFC(:);

pAC_X_400 = R.XX.pSlopeAC(:);
pAC_C_400 = R.CC.pSlopeAC(:);
pPFC_X_400 = R.XX.pSlopePFC(:);
pPFC_C_400 = R.CC.pSlopePFC(:);

%% Statistics
% 400-ms slope comparison across area and monkey, using displayed units.
Areas_400 = [repmat({'AC'},  [numel(XX_chs2AvgAC) + numel(CC_chs2AvgAC), 1]); ...
             repmat({'PFC'}, [numel(XX_chs2AvgPFC) + numel(CC_chs2AvgPFC), 1])];
Monkeys_400 = [repmat({'X'}, [numel(XX_chs2AvgAC), 1]); ...
               repmat({'C'}, [numel(CC_chs2AvgAC), 1]); ...
               repmat({'X'}, [numel(XX_chs2AvgPFC), 1]); ...
               repmat({'C'}, [numel(CC_chs2AvgPFC), 1])];
Slope_400 = scaleFactor * [AC_X_400(XX_chs2AvgAC); ...
                           AC_C_400(CC_chs2AvgAC); ...
                           PFC_X_400(XX_chs2AvgPFC); ...
                           PFC_C_400(CC_chs2AvgPFC)];
[p400, stats400, effectSize400, bf10_400, tbl400] = mu.anovan(Slope_400, {Areas_400, Monkeys_400}, 'model', 'interaction');

% 400-ms vs 500-ms comparison, following the original three-factor ANOVA logic.
Slope_500_display = scaleFactor * [AC_C_500; AC_X_500; PFC_C_500; PFC_X_500];
Slope_400_display_all = scaleFactor * [AC_C_400; AC_X_400; PFC_C_400; PFC_X_400];

Monkeys_ISI = [repmat({'C'}, [numel(AC_C_500), 1]); ...
               repmat({'X'}, [numel(AC_X_500), 1]); ...
               repmat({'C'}, [numel(AC_C_400), 1]); ...
               repmat({'X'}, [numel(AC_X_400), 1]); ...
               repmat({'C'}, [numel(PFC_C_500), 1]); ...
               repmat({'X'}, [numel(PFC_X_500), 1]); ...
               repmat({'C'}, [numel(PFC_C_400), 1]); ...
               repmat({'X'}, [numel(PFC_X_400), 1])];

ISIs = [repmat({'500 ms'}, [numel(AC_C_500) + numel(AC_X_500), 1]); ...
        repmat({'400 ms'}, [numel(AC_C_400) + numel(AC_X_400), 1]); ...
        repmat({'500 ms'}, [numel(PFC_C_500) + numel(PFC_X_500), 1]); ...
        repmat({'400 ms'}, [numel(PFC_C_400) + numel(PFC_X_400), 1])];

Areas_ISI = [repmat({'AC'}, [numel(AC_C_500) + numel(AC_X_500) + numel(AC_C_400) + numel(AC_X_400), 1]); ...
             repmat({'PFC'}, [numel(PFC_C_500) + numel(PFC_X_500) + numel(PFC_C_400) + numel(PFC_X_400), 1])];

Slope_ISI = [scaleFactor * AC_C_500; scaleFactor * AC_X_500; scaleFactor * AC_C_400; scaleFactor * AC_X_400; ...
             scaleFactor * PFC_C_500; scaleFactor * PFC_X_500; scaleFactor * PFC_C_400; scaleFactor * PFC_X_400];

set(0, "DefaultFigureWindowState", "normal");
pANOVA_ISI = anovan(Slope_ISI, {ISIs, Monkeys_ISI, Areas_ISI});
set(0, "DefaultFigureWindowState", "maximized");
% X1 ~ ISI
% X2 ~ Monkey
% X3 ~ Area

%% Plot Supplementary Figure 3A, monkey X AC example
FigTFR = mu_plotTFR(R.XX.cwtresAC0, R.XX.f, R.XX.window, "Channels", exampleChAC_pos, "GridSize", [1, 1]);
mu.addLines(FigTFR, struct("X", num2cell(R.XX.ISI * (1:max(R.XX.nSTDs) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(FigTFR, struct("Y", 1000 / R.XX.ISI, "linewidth", 1, "color", "w", "linestyle", "--"));
mu.scaleAxes(FigTFR, "y", [-inf, fRange(2)]);
axTFR = gca;
FigInt = figure;
ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
ax = mu.copyaxes(axTFR, ax);
colormap(FigInt, 'jet');
set(ax, "CLim", [0, 0.14]);
xticks(ax, 0:2 * R.XX.ISI:max(R.XX.nSTDs) * R.XX.ISI);
temp = compose('%g', (0:2 * R.XX.ISI:max(R.XX.nSTDs) * R.XX.ISI) / 1e3);
xticklabels(ax, temp);
yticks(ax, 2.^(-1:2:5));
title(ax, '');
ylabel(ax, "F (Hz)");
xlabel(ax, "Time (s)");
set(ax, "YMinorTick", "off");
close(FigTFR);

ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(ax, R.XX.t, R.XX.chMeanAC(exampleChAC_pos, :), R.XX.chErrAC(exampleChAC_pos, :), "Color", [0, 0, 0]);
plot(ax, R.XX.t, R.XX.chMeanAC(exampleChAC_pos, :), "Color", [0, 0, 0], "LineWidth", 0.75, "Tag", "setPlotModeExclusion");
ylim(ax, [-1, 1]);
yticks(ax, -1:1);
ylabel(ax, "Norm Resp");
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(R.XX.ISI * (1:max(R.XX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0, 0, 0], "linestyle", "--"));
mu.setPlotMode(FigInt, "pdf");
mu.exportFigure2PDF(FigInt, '..\Docs\Figures\pdf\single\SFigure 3A.pdf', 85, 60);

%% Plot Supplementary Figure 3B, monkey X PFC example
FigTFR = mu_plotTFR(R.XX.cwtresPFC0, R.XX.f, R.XX.window, "Channels", exampleChPFC_pos, "GridSize", [1, 1]);
mu.addLines(FigTFR, struct("X", num2cell(R.XX.ISI * (1:max(R.XX.nSTDs) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(FigTFR, struct("Y", 1000 / R.XX.ISI, "linewidth", 1, "color", "w", "linestyle", "--"));
mu.scaleAxes(FigTFR, "y", [-inf, fRange(2)]);
axTFR = gca;
FigInt = figure;
ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
ax = mu.copyaxes(axTFR, ax);
colormap(FigInt, 'jet');
set(ax, "CLim", [0, 0.11]);
xticks(ax, 0:2 * R.XX.ISI:max(R.XX.nSTDs) * R.XX.ISI);
temp = compose('%g', (0:2 * R.XX.ISI:max(R.XX.nSTDs) * R.XX.ISI) / 1e3);
xticklabels(ax, temp);
yticks(ax, 2.^(-1:2:5));
title(ax, '');
ylabel(ax, "F (Hz)");
xlabel(ax, "Time (s)");
set(ax, "YMinorTick", "off");
close(FigTFR);

ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(ax, R.XX.t, R.XX.chMeanPFC(exampleChPFC_pos, :), R.XX.chErrPFC(exampleChPFC_pos, :), "Color", [0, 0, 0]);
plot(ax, R.XX.t, R.XX.chMeanPFC(exampleChPFC_pos, :), "Color", [0, 0, 0], "LineWidth", 0.75, "Tag", "setPlotModeExclusion");
ylim(ax, [-0.4, 0.4]);
yticks(ax, [-0.4, 0, 0.4]);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(R.XX.ISI * (1:max(R.XX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0, 0, 0], "linestyle", "--"));
mu.setPlotMode(FigInt, "pdf");
mu.exportFigure2PDF(FigInt, '..\Docs\Figures\pdf\single\SFigure 3B.pdf', 85, 60);

%% Plot Supplementary Figure 3C
FigC = figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
hold on;
plot(R.XX.t * 1e-3, scaleFactor * R.XX.pwAC(exampleChAC_neg, :)  , "Color", colorsTrace{1}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
plot(R.XX.t * 1e-3, scaleFactor * R.XX.pwAC(exampleChAC_pos, :)  , "Color", colorsTrace{2}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
plot(R.XX.t * 1e-3, scaleFactor * R.XX.pwPFC(exampleChPFC_pos, :), "Color", colorsTrace{3}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
tTemp = R.XX.t(R.XX.tIdx) * 1e-3;
plot(tTemp, scaleFactor * polyval(R.XX.p_fit_AC{1}{exampleChAC_neg}, tTemp)  , "Color", colorsTrace{1}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
plot(tTemp, scaleFactor * polyval(R.XX.p_fit_AC{1}{exampleChAC_pos}, tTemp)  , "Color", colorsTrace{2}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
plot(tTemp, scaleFactor * polyval(R.XX.p_fit_PFC{1}{exampleChPFC_pos}, tTemp), "Color", colorsTrace{3}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
yRange = ylim(gca);
plot(R.XX.ISI * [order_selected(1) - 1, order_selected(end)] * 1e-3, ones(1, 2) * yRange(1) + diff(yRange) * 0.01, "Color", [0.99 0.73 0.2], "LineWidth", 2, "Tag", "setPlotModeExclusion");
mu.addLines(struct("X", num2cell(R.XX.ISI * 1e-3 * (0:max(R.XX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0.5, 0.5, 0.5], "linestyle", "--"));
xlim([0, R.XX.ISI * max(R.XX.nSTDs) * 1e-3]);
xticks((0:R.XX.ISI * 2:R.XX.ISI * max(R.XX.nSTDs)) * 1e-3);
ylim([0, 10]);
yticks(0:5:10);
temp = compose("%g", (0:R.XX.ISI * 2:R.XX.ISI * max(R.XX.nSTDs)) * 1e-3);
xticklabels(temp);
xlabel("Time (s)");
ylabel(sprintf("Magnitude (×10^{-%d})", log10(scaleFactor)));
mu.setPlotMode(FigC, "pdf");
mu.exportFigure2PDF(FigC, '..\Docs\Figures\pdf\single\SFigure 3C.pdf', 85, 40);

%% Plot Supplementary Figure 3D
FigDot = figure;
ax = mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
tempPlot = {scaleFactor * AC_X_400(XX_chs2AvgAC), ...
            scaleFactor * AC_C_400(CC_chs2AvgAC), ...
            scaleFactor * PFC_X_400(XX_chs2AvgPFC), ...
            scaleFactor * PFC_C_400(CC_chs2AvgPFC)};
mu.dotplot(ax, tempPlot, ...
    "Colors", colorsSlope, ...
    "GroupSpace", 0.2, ...
    "GroupLabels", {'X', 'C', 'X', 'C'}, ...
    "Positions", [1, 2, 3.3, 4.3], ...
    "SpreadParameters", {'plottype', 'patch', 'metric', 'IQR', 'range', [25, 75]}, ...
    "CI", "hide", ...
    "DotParameters", {'sizedata', 6, 'linewidth', 0.01, 'tag', "setPlotModeExclusion"});
yline(0, "Color", [0.4, 0.4, 0.4], "LineStyle", "-");
ylim([-4, 4]);
yticks(-4:2:4);
xlabel("Cortical area and monkey");
ylabel(sprintf("Magnitude slope (×10^{-%d} s^{-1})", log10(scaleFactor)));
objs = findobj(ax, "Type", "scatter");
set(objs([2, 4]), "Marker", "^", "SizeData", 10, "LineWidth", 0.005);
mu.setPlotMode(FigDot, "pdf", ...
    "-except", "Type", "Scatter", ...
    "Line.LineWidth", 1);
mu.exportFigure2PDF(FigDot, '..\Docs\Figures\pdf\single\SFigure 3D.pdf', 40, 40);

%% Plot Supplementary Figure 3E
FigScatter = figure;
mu.subplot(1, 1, 1, "shape", "square-min");
hold on;
scatter(scaleFactor * AC_C_500(CC_chs2AvgAC), scaleFactor * AC_C_400(CC_chs2AvgAC), 12, ...
        "Marker", "o", "MarkerFaceColor", colorsSlope{1}, "MarkerEdgeColor", "w", "MarkerFaceAlpha", 0.6, "LineWidth", 0.1);
scatter(scaleFactor * AC_X_500(XX_chs2AvgAC), scaleFactor * AC_X_400(XX_chs2AvgAC), 16, ...
        "Marker", "^", "MarkerFaceColor", colorsSlope{2}, "MarkerEdgeColor", "w", "MarkerFaceAlpha", 0.6, "LineWidth", 0.1);
scatter(scaleFactor * PFC_C_500(CC_chs2AvgPFC), scaleFactor * PFC_C_400(CC_chs2AvgPFC), 12, ...
        "Marker", "o", "MarkerFaceColor", colorsSlope{3}, "MarkerEdgeColor", "w", "MarkerFaceAlpha", 0.6, "LineWidth", 0.1);
scatter(scaleFactor * PFC_X_500(XX_chs2AvgPFC), scaleFactor * PFC_X_400(XX_chs2AvgPFC), 16, ...
        "Marker", "^", "MarkerFaceColor", colorsSlope{4}, "MarkerEdgeColor", "w", "MarkerFaceAlpha", 0.6, "LineWidth", 0.1);
xlim([-4, 4]);
xticks(-4:2:4);
ylim([-4, 4]);
yticks(-4:2:4);
xlabel(sprintf("Slope_{500 ms} (×10^{-%d} s^{-1})", log10(scaleFactor)));
ylabel(sprintf("Slope_{400 ms} (×10^{-%d} s^{-1})", log10(scaleFactor)));
mu.addLines(struct("Color", [0.4, 0.4, 0.4], "LineStyle", "--"));
mu.setPlotMode(FigScatter, "pdf", ...
    "-except", "Type", "Scatter", ...
    "Line.LineWidth", 1);
mu.exportFigure2PDF(FigScatter, '..\Docs\Figures\pdf\single\SFigure 3E.pdf', 50, 40, "expandMode", "keepratio-height");

%% Plot Supplementary Figure 3F
FigTopo = figure;
axTopo = gobjects(4, 1);
axTopo(1) = mu.subplot(FigTopo, 1, 4, 2, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(1), scaleFactor * AC_C_400, topoSizeAC, "ContourVal", pAC_C_400 < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);
axTopo(2) = mu.subplot(FigTopo, 1, 4, 1, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(2), scaleFactor * AC_X_400, topoSizeAC, "ContourVal", pAC_X_400 < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);
axTopo(3) = mu.subplot(FigTopo, 1, 4, 4, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(3), scaleFactor * PFC_C_400, topoSizePFC, "ContourVal", pPFC_C_400 < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);
axTopo(4) = mu.subplot(FigTopo, 1, 4, 3, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(4), scaleFactor * PFC_X_400, topoSizePFC, "ContourVal", pPFC_X_400 < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);
colormap(FigTopo, flipud(slanCM('RdYlBu')));
mu.scaleAxes(axTopo, "c", [-3, 3]);
mu.setPlotMode(FigTopo, "pdf", ...
    "*.LineWidth", 0.3, ...
    "Scatter.SizeData", 6, ...
    "Scatter.LineWidth", 0.1, ...
    "Axes.Visible", "off");
mu.exportFigure2PDF(FigTopo, "..\Docs\Figures\pdf\single\SFigure 3F.pdf", 80, 15);

%% Final save
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

% Only retained intermediate files
for mIndex = 1:2
    if mIndex == 1
        MONKEY = 'XX';
    else
        MONKEY = 'CC';
    end

    t = R.(MONKEY).t;
    f = R.(MONKEY).f;
    tIdx = R.(MONKEY).tIdx;
    slopeAC = R.(MONKEY).slopeAC;
    slopePFC = R.(MONKEY).slopePFC;
    pSlopeAC = R.(MONKEY).pSlopeAC;
    pSlopePFC = R.(MONKEY).pSlopePFC;
    isSigSlopeAC = R.(MONKEY).isSigSlopeAC;
    isSigSlopePFC = R.(MONKEY).isSigSlopePFC;
    slopeAC_bs = R.(MONKEY).slopeAC_bs;
    slopePFC_bs = R.(MONKEY).slopePFC_bs;
    p_fit_AC = R.(MONKEY).p_fit_AC;
    p_fit_PFC = R.(MONKEY).p_fit_PFC;
    pwAC = R.(MONKEY).pwAC;
    pwPFC = R.(MONKEY).pwPFC;

    slopeInfo = struct();
    slopeInfo.figure = "Supplementary Figure 3";
    slopeInfo.panels = ["D", "E", "F"];
    slopeInfo.monkeyCode = string(MONKEY);
    slopeInfo.monkeyLabel = R.(MONKEY).monkeyLabel;
    slopeInfo.condition = "Active";
    slopeInfo.ISI_ms = R.(MONKEY).ISI;
    slopeInfo.repeatRate_Hz = R.(MONKEY).repeatRate_Hz;
    slopeInfo.freqBand_Hz = R.(MONKEY).freqBand_Hz;
    slopeInfo.orderSelected = order_selected;
    slopeInfo.windowSlope_ms = R.(MONKEY).windowSlope;
    slopeInfo.nbootstrap = nbootstrap;
    slopeInfo.alpha = alphaVal;
    slopeInfo.pValueType = "two-tailed bootstrap p = 2 * min(P(slope <= 0), P(slope >= 0))";
    slopeInfo.rawUnit = "magnitude slope, s^-1";
    slopeInfo.displayUnit = "magnitude slope, x10^-2 s^-1";

    save(fullfile("..", "MAT Data", "figure data", sprintf("Prediction %s ext.mat", MONKEY)), ...
        "t", "f", "tIdx", ...
        "slopeAC", "slopePFC", ...
        "pSlopeAC", "pSlopePFC", ...
        "isSigSlopeAC", "isSigSlopePFC", ...
        "slopeAC_bs", "slopePFC_bs", ...
        "p_fit_AC", "p_fit_PFC", ...
        "pwAC", "pwPFC", ...
        "slopeInfo", "-v7.3");
end

%% Save SFig. 3A panel data
D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "A";
D.meta.description = "Example AC channel showing repetition-related enhancement under the 400-ms ISI condition.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.ISI_ms = R.XX.ISI;
D.repeatRate_Hz = R.XX.repeatRate_Hz;
D.freqBand_Hz = R.XX.freqBand_Hz;
D.area = "AC";
D.channel = exampleChAC_pos;
D.response.time_ms = R.XX.t(:);
D.response.mean = R.XX.chMeanAC(exampleChAC_pos, :).';
D.response.se = R.XX.chErrAC(exampleChAC_pos, :).';
D.response.unit = "normalized response";
D.tfr.time_ms = R.XX.t(:);
D.tfr.freq_Hz = R.XX.f(:);
D.tfr.magnitude = squeeze(R.XX.cwtresAC0(exampleChAC_pos, :, :));
D.tfr.unit = "CWT magnitude";
D.plot.cLim = [0, 0.14];
D.plot.freqRangeShown_Hz = fRange;
D.plot.soundOnset_ms = (0:R.XX.nSTDs(end) - 1)' * R.XX.ISI;
D.plot.repeatRateLine_Hz = R.XX.repeatRate_Hz;
D.plot.colormap = "jet";
save(fullfile(figDir, "SFig3A_XX_example_AC52_400ms.mat"), "D", "-v7.3");

%% Save SFig. 3B panel data
D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "B";
D.meta.description = "Example PFC channel showing repetition-related enhancement under the 400-ms ISI condition.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.ISI_ms = R.XX.ISI;
D.repeatRate_Hz = R.XX.repeatRate_Hz;
D.freqBand_Hz = R.XX.freqBand_Hz;
D.area = "PFC";
D.channel = exampleChPFC_pos;
D.response.time_ms = R.XX.t(:);
D.response.mean = R.XX.chMeanPFC(exampleChPFC_pos, :).';
D.response.se = R.XX.chErrPFC(exampleChPFC_pos, :).';
D.response.unit = "normalized response";
D.tfr.time_ms = R.XX.t(:);
D.tfr.freq_Hz = R.XX.f(:);
D.tfr.magnitude = squeeze(R.XX.cwtresPFC0(exampleChPFC_pos, :, :));
D.tfr.unit = "CWT magnitude";
D.plot.cLim = [0, 0.11];
D.plot.freqRangeShown_Hz = fRange;
D.plot.soundOnset_ms = (0:R.XX.nSTDs(end) - 1)' * R.XX.ISI;
D.plot.repeatRateLine_Hz = R.XX.repeatRate_Hz;
D.plot.colormap = "jet";
save(fullfile(figDir, "SFig3B_XX_example_PFC30_400ms.mat"), "D", "-v7.3");

%% Save SFig. 3C panel data
D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "C";
D.meta.description = "Time courses of 2.3-2.7 Hz magnitude and linear fits for three example channels under the 400-ms ISI condition.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.ISI_ms = R.XX.ISI;
D.repeatRate_Hz = R.XX.repeatRate_Hz;
D.freqBand_Hz = R.XX.freqBand_Hz;
D.fitOrders = order_selected;
D.fitWindow_s = R.XX.ISI * [order_selected(1) - 1, order_selected(end)] * 1e-3;
D.soundOnset_s = (0:R.XX.nSTDs(end) - 1)' * R.XX.ISI * 1e-3;
D.scaleFactorForDisplay = scaleFactor;
D.trace.name = ["AC_suppression"; "AC_enhancement"; "PFC_enhancement"];
D.trace.area = ["AC"; "AC"; "PFC"];
D.trace.channel = [exampleChAC_neg; exampleChAC_pos; exampleChPFC_pos];
D.trace.time_s = R.XX.t(:) * 1e-3;
D.trace.magnitude = [R.XX.pwAC(exampleChAC_neg, :); R.XX.pwAC(exampleChAC_pos, :); R.XX.pwPFC(exampleChPFC_pos, :)];
D.trace.magnitude_display = scaleFactor * D.trace.magnitude;
D.trace.unit = "CWT magnitude";
D.trace.displayUnit = "CWT magnitude, x10^-2";
D.fit.time_s = R.XX.t(R.XX.tIdx).' * 1e-3;
D.fit.coef = [R.XX.p_fit_AC{1}{exampleChAC_neg}; R.XX.p_fit_AC{1}{exampleChAC_pos}; R.XX.p_fit_PFC{1}{exampleChPFC_pos}];
D.fit.y = nan(3, numel(D.fit.time_s));
D.fit.y(1, :) = polyval(R.XX.p_fit_AC{1}{exampleChAC_neg}, D.fit.time_s);
D.fit.y(2, :) = polyval(R.XX.p_fit_AC{1}{exampleChAC_pos}, D.fit.time_s);
D.fit.y(3, :) = polyval(R.XX.p_fit_PFC{1}{exampleChPFC_pos}, D.fit.time_s);
D.fit.y_display = scaleFactor * D.fit.y;
D.plot.ylim_display = [0, 10];
D.plot.yticks_display = 0:5:10;
save(fullfile(figDir, "SFig3C_XX_2p5Hz_magnitude_examples.mat"), "D", "-v7.3");

%% Save SFig. 3D panel data
T = table();
T.area = [repmat("AC", numel(XX_chs2AvgAC) + numel(CC_chs2AvgAC), 1); ...
          repmat("PFC", numel(XX_chs2AvgPFC) + numel(CC_chs2AvgPFC), 1)];
T.monkey = [repmat("X", numel(XX_chs2AvgAC), 1); ...
            repmat("C", numel(CC_chs2AvgAC), 1); ...
            repmat("X", numel(XX_chs2AvgPFC), 1); ...
            repmat("C", numel(CC_chs2AvgPFC), 1)];
T.channel = [XX_chs2AvgAC(:); CC_chs2AvgAC(:); XX_chs2AvgPFC(:); CC_chs2AvgPFC(:)];
T.slope = [AC_X_400(XX_chs2AvgAC); AC_C_400(CC_chs2AvgAC); PFC_X_400(XX_chs2AvgPFC); PFC_C_400(CC_chs2AvgPFC)];
T.slope_display = scaleFactor * T.slope;
T.pBootstrap = [pAC_X_400(XX_chs2AvgAC); pAC_C_400(CC_chs2AvgAC); pPFC_X_400(XX_chs2AvgPFC); pPFC_C_400(CC_chs2AvgPFC)];
T.isSignificant = T.pBootstrap < alphaVal;
T.classification = strings(height(T), 1);
T.classification(T.slope > 0) = "Enhancement";
T.classification(T.slope < 0) = "Suppression";
T.classification(T.slope == 0) = "Zero";

D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "D";
D.meta.description = "Population distribution of 2.3-2.7 Hz magnitude slopes under the 400-ms ISI condition.";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.ISI_ms = 400;
D.repeatRate_Hz = 2.5;
D.freqBand_Hz = R.XX.freqBand_Hz;
D.fitOrders = order_selected;
D.alpha = alphaVal;
D.nbootstrap = nbootstrap;
D.rawUnit = "magnitude slope, s^-1";
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.table = T;
D.statistics.test = "two-way ANOVA";
D.statistics.model = "area * monkey";
D.statistics.factorNames = ["Area", "Monkey"];
D.statistics.p = p400;
D.statistics.stats = stats400;
D.statistics.effectSize = effectSize400;
D.statistics.bf10 = bf10_400;
D.statistics.tbl = tbl400;
D.plot.displayOrder = ["AC_X", "AC_C", "PFC_X", "PFC_C"];
D.plot.positions = [1, 2, 3.3, 4.3];
D.plot.ylim_display = [-4, 4];
D.plot.yticks_display = -4:2:4;
save(fullfile(figDir, "SFig3D_400ms_slope_population.mat"), "D", "-v7.3");

%% Save SFig. 3E panel data
T = table();
T.area = [repmat("AC", numel(XX_chs2AvgAC) + numel(CC_chs2AvgAC), 1); ...
          repmat("PFC", numel(XX_chs2AvgPFC) + numel(CC_chs2AvgPFC), 1)];
T.monkey = [repmat("X", numel(XX_chs2AvgAC), 1); ...
            repmat("C", numel(CC_chs2AvgAC), 1); ...
            repmat("X", numel(XX_chs2AvgPFC), 1); ...
            repmat("C", numel(CC_chs2AvgPFC), 1)];
T.channel = [XX_chs2AvgAC(:); CC_chs2AvgAC(:); XX_chs2AvgPFC(:); CC_chs2AvgPFC(:)];
T.slope500 = [AC_X_500(XX_chs2AvgAC); AC_C_500(CC_chs2AvgAC); PFC_X_500(XX_chs2AvgPFC); PFC_C_500(CC_chs2AvgPFC)];
T.slope400 = [AC_X_400(XX_chs2AvgAC); AC_C_400(CC_chs2AvgAC); PFC_X_400(XX_chs2AvgPFC); PFC_C_400(CC_chs2AvgPFC)];
T.slope500_display = scaleFactor * T.slope500;
T.slope400_display = scaleFactor * T.slope400;

D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "E";
D.meta.description = "Scatter plot comparing 400-ms and 500-ms repetition-rate magnitude slopes.";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.slope400ms.ISI_ms = 400;
D.slope400ms.repeatRate_Hz = 2.5;
D.slope400ms.freqBand_Hz = R.XX.freqBand_Hz;
D.slope500ms.ISI_ms = 500;
D.slope500ms.repeatRate_Hz = 2;
D.slope500ms.freqBand_Hz = [1.8, 2.2];
D.fitOrders = order_selected;
D.rawUnit = "magnitude slope, s^-1";
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.table = T;
D.statistics.test = "three-way ANOVA";
D.statistics.model = "ISI + monkey + area";
D.statistics.factorNames = ["ISI", "Monkey", "Area"];
D.statistics.p = pANOVA_ISI;
D.plot.xlabel = "Slope 500 ms (x10^-2 s^-1)";
D.plot.ylabel = "Slope 400 ms (x10^-2 s^-1)";
D.plot.identityLine = "y = x";
D.plot.axisLimit_display = [-4, 4];
save(fullfile(figDir, "SFig3E_400ms_vs_500ms_slope_scatter.mat"), "D", "-v7.3");

%% Save SFig. 3F panel data
D = struct();
D.meta.figure = "Supplementary Figure 3";
D.meta.panel = "F";
D.meta.description = "Topographic maps of 2.3-2.7 Hz magnitude slopes under the 400-ms ISI condition.";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.ISI_ms = 400;
D.repeatRate_Hz = 2.5;
D.freqBand_Hz = R.XX.freqBand_Hz;
D.fitOrders = order_selected;
D.alpha = alphaVal;
D.nbootstrap = nbootstrap;
D.rawUnit = "magnitude slope, s^-1";
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.plot.displayOrder = ["X_AC", "C_AC", "X_PFC", "C_PFC"];
D.plot.colorLimit_display = [-3, 3];
D.plot.colorLimit_raw = D.plot.colorLimit_display / scaleFactor;
D.plot.colormap = "flipud(slanCM('RdYlBu'))";

D.monkeyX.AC.channel = R.XX.channelsAC(:);
D.monkeyX.AC.slope = AC_X_400(:);
D.monkeyX.AC.slope_display = scaleFactor * AC_X_400(:);
D.monkeyX.AC.pBootstrap = pAC_X_400(:);
D.monkeyX.AC.isSignificant = pAC_X_400(:) < alphaVal;
D.monkeyX.AC.classification = strings(numel(AC_X_400), 1);
D.monkeyX.AC.classification(AC_X_400 > 0) = "Enhancement";
D.monkeyX.AC.classification(AC_X_400 < 0) = "Suppression";
D.monkeyX.AC.classification(AC_X_400 == 0) = "Zero";
D.monkeyX.AC.topoSize = topoSizeAC;

D.monkeyC.AC.channel = R.CC.channelsAC(:);
D.monkeyC.AC.slope = AC_C_400(:);
D.monkeyC.AC.slope_display = scaleFactor * AC_C_400(:);
D.monkeyC.AC.pBootstrap = pAC_C_400(:);
D.monkeyC.AC.isSignificant = pAC_C_400(:) < alphaVal;
D.monkeyC.AC.classification = strings(numel(AC_C_400), 1);
D.monkeyC.AC.classification(AC_C_400 > 0) = "Enhancement";
D.monkeyC.AC.classification(AC_C_400 < 0) = "Suppression";
D.monkeyC.AC.classification(AC_C_400 == 0) = "Zero";
D.monkeyC.AC.topoSize = topoSizeAC;

D.monkeyX.PFC.channel = R.XX.channelsPFC(:);
D.monkeyX.PFC.slope = PFC_X_400(:);
D.monkeyX.PFC.slope_display = scaleFactor * PFC_X_400(:);
D.monkeyX.PFC.pBootstrap = pPFC_X_400(:);
D.monkeyX.PFC.isSignificant = pPFC_X_400(:) < alphaVal;
D.monkeyX.PFC.classification = strings(numel(PFC_X_400), 1);
D.monkeyX.PFC.classification(PFC_X_400 > 0) = "Enhancement";
D.monkeyX.PFC.classification(PFC_X_400 < 0) = "Suppression";
D.monkeyX.PFC.classification(PFC_X_400 == 0) = "Zero";
D.monkeyX.PFC.topoSize = topoSizePFC;

D.monkeyC.PFC.channel = R.CC.channelsPFC(:);
D.monkeyC.PFC.slope = PFC_C_400(:);
D.monkeyC.PFC.slope_display = scaleFactor * PFC_C_400(:);
D.monkeyC.PFC.pBootstrap = pPFC_C_400(:);
D.monkeyC.PFC.isSignificant = pPFC_C_400(:) < alphaVal;
D.monkeyC.PFC.classification = strings(numel(PFC_C_400), 1);
D.monkeyC.PFC.classification(PFC_C_400 > 0) = "Enhancement";
D.monkeyC.PFC.classification(PFC_C_400 < 0) = "Suppression";
D.monkeyC.PFC.classification(PFC_C_400 == 0) = "Zero";
D.monkeyC.PFC.topoSize = topoSizePFC;
save(fullfile(figDir, "SFig3F_400ms_slope_topomap.mat"), "D", "-v7.3");

fprintf("Saved Supplementary Figure 3 panel-level data to:\n%s\n", figDir);
