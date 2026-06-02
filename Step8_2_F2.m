%%% Figure 2A-I
% Structure:
%   1) Compute all data for monkey X and C
%   2) Plot Fig. 2A-I
%   3) Save Prediction XX.mat / Prediction CC.mat and final panel-level Zenodo MAT files
%
% Notes:
%   - No local functions are used.
%   - No per-monkey Fig2H/Fig2I source MAT files are saved.
%   - Only intermediate files retained by this script are:
%       ..\MAT Data\figure data\Prediction XX.mat
%       ..\MAT Data\figure data\Prediction CC.mat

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
useBootstrapCache = true;

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Figure_02");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

colorsOrder = {[0 0 0], [0.5, 0.5, 0.5], ...
               [0.96 0.5 0.2], [0.98 0.64 0.39], [0.99 0.76 0.58], [1 0.89 0.81], ...
               [0.98 0.8 0.81], [0.96 0.58 0.6], [0.95 0.42 0.44], [0.93 0.17 0.18]}';

colorsSlope = {'#84348C', '#84348C', '#4FB352', '#4FB352'};

% Example channels in monkey X
exampleChAC_pos  = 27; % Fig. 2B/E/G
exampleChPFC_pos = 50; % Fig. 2C/F/G
exampleChAC_neg  = 40; % Fig. 2A/D/G

%% Compute all required data
R = struct();

for mIndex = 1:2

    if mIndex == 1
        MONKEY = 'XX';
        monkeyLabel = "X";
        needExamplePanels = true;
    else
        MONKEY = 'CC';
        monkeyLabel = "C";
        needExamplePanels = false;
    end

    %% Paths
    RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_AC.mat' ]);
    RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);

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

    %% Prediction tuning, 1.8-2.2 Hz magnitude slopes
    foi = fRanges;
    tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;
    [p_fit_AC, p_fit_PFC] = deal(cell(length(foi), 1));

    for fIndex = 1:length(foi)
        fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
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

    %% Bootstrap slope significance
    % This block is time-consuming. Reuse the existing Prediction XX/CC.mat
    % if it already contains compatible bootstrap distributions.
    predictionCachePath = fullfile("..", "MAT Data", "figure data", sprintf("Prediction %s.mat", MONKEY));

    if exist(predictionCachePath, "file")
        cacheData = load(predictionCachePath, "slopeAC_bs", "slopePFC_bs", "slopeInfo");

        hasBootstrap = isfield(cacheData, "slopeAC_bs") && isfield(cacheData, "slopePFC_bs");
        sizeOK = hasBootstrap && ...
                 isequal(size(cacheData.slopeAC_bs), [numel(channelsAC), nbootstrap]) && ...
                 isequal(size(cacheData.slopePFC_bs), [numel(channelsPFC), nbootstrap]);

        infoOK = false;
        if isfield(cacheData, "slopeInfo")
            infoOK = isequal(cacheData.slopeInfo.orderSelected, order_selected) && ...
                     isequal(cacheData.slopeInfo.freqBand_Hz, fRanges{1}) && ...
                     isequal(cacheData.slopeInfo.windowSlope_ms, windowSlope) && ...
                     cacheData.slopeInfo.nbootstrap == nbootstrap;
        end

        if sizeOK && infoOK
            slopeAC_bs = cacheData.slopeAC_bs;
            slopePFC_bs = cacheData.slopePFC_bs;
            useBootstrapCache = true;
            fprintf("Loaded cached bootstrap slopes from %s\n", predictionCachePath);
        end

        clear cacheData
    end

    if ~useBootstrapCache
        fprintf("Computing bootstrap slopes for monkey %s ...\n", MONKEY);
        [slopeAC_bs, slopePFC_bs] = deal(nan(numel(channelsAC), nbootstrap));

        for bIndex = 1:nbootstrap
            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_AC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopeAC_bs(:, bIndex) = calSlope(temp, fs, t, fRanges{1}, windowSlope);

            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_PFC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopePFC_bs(:, bIndex) = calSlope(temp, fs, t, fRanges{1}, windowSlope);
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

    %% Store common results
    R.(MONKEY).monkeyLabel = monkeyLabel;
    R.(MONKEY).RAWPATHsAC = RAWPATHsAC;
    R.(MONKEY).RAWPATHsPFC = RAWPATHsPFC;
    R.(MONKEY).ISI = ISI;
    R.(MONKEY).fs = fs;
    R.(MONKEY).nSTDs = nSTDs;
    R.(MONKEY).window = window;
    R.(MONKEY).windowSlope = windowSlope;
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

    %% Extra computations for Fig. 2A-G, monkey X only
    if needExamplePanels

        R.(MONKEY).chMeanAC = chMeanAC;
        R.(MONKEY).chErrAC = chErrAC;
        R.(MONKEY).chMeanPFC = chMeanPFC;
        R.(MONKEY).chErrPFC = chErrPFC;
        R.(MONKEY).cwtresAC0 = cwtresAC0;
        R.(MONKEY).cwtresPFC0 = cwtresPFC0;

        %% Smooth grouped trials
        [trialsECOG_stdNum_AC, trialsECOG_stdNum_PFC] = deal(cell(length(nSTDs), 1));

        for nIndex = 1:length(nSTDs)
            trialsECOG_stdNum_AC{nIndex} = mu.cutdata(trialsECOG_AC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
            trialsECOG_stdNum_PFC{nIndex} = mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);

            if ~isempty(ncmb)
                temp = floor(length(trialsECOG_stdNum_AC{nIndex}) / ncmb);
                temp = mat2cell(trialsECOG_stdNum_AC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_AC{nIndex}) - ncmb * temp]);
                if length(temp{end}) < ncmb
                    temp = temp(1:end - 1);
                end
                trialsECOG_stdNum_AC{nIndex} = cellfun(@mu.calchMean, temp, "UniformOutput", false);

                temp = floor(length(trialsECOG_stdNum_PFC{nIndex}) / ncmb);
                temp = mat2cell(trialsECOG_stdNum_PFC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_PFC{nIndex}) - ncmb * temp]);
                if length(temp{end}) < ncmb
                    temp = temp(1:end - 1);
                end
                trialsECOG_stdNum_PFC{nIndex} = cellfun(@mu.calchMean, temp, "UniformOutput", false);
            end
        end

        %% Response aligned to onset of each standard tone
        [trialsECOG_single_AC, trialsECOG_single_PFC, ...
         waveMean_AC, waveSE_AC, waveMean_PFC, waveSE_PFC] = deal(cell(max(nSTDs), 1));

        for nIndex = 1:max(nSTDs)
            if nIndex <= min(nSTDs)
                temp = mu.rowfun(@(x, y) mu.cutdata(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_AC, nSTDs, "UniformOutput", false);
                trialsECOG_single_AC{nIndex} = cat(1, temp{:});

                temp = mu.rowfun(@(x, y) mu.cutdata(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_PFC, nSTDs, "UniformOutput", false);
                trialsECOG_single_PFC{nIndex} = cat(1, temp{:});
            else
                trialsECOG_single_AC{nIndex} = mu.cutdata(trialsECOG_stdNum_AC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
                trialsECOG_single_PFC{nIndex} = mu.cutdata(trialsECOG_stdNum_PFC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
            end

            waveMean_AC{nIndex} = mu.calchMean(trialsECOG_single_AC{nIndex});
            waveSE_AC{nIndex} = mu.calchErr(trialsECOG_single_AC{nIndex});

            waveMean_PFC{nIndex} = mu.calchMean(trialsECOG_single_PFC{nIndex});
            waveSE_PFC{nIndex} = mu.calchErr(trialsECOG_single_PFC{nIndex});
        end

        R.(MONKEY).waveMean_AC = waveMean_AC;
        R.(MONKEY).waveSE_AC = waveSE_AC;
        R.(MONKEY).waveMean_PFC = waveMean_PFC;
        R.(MONKEY).waveSE_PFC = waveSE_PFC;
        R.(MONKEY).trialsECOG_single_AC = trialsECOG_single_AC;
        R.(MONKEY).trialsECOG_single_PFC = trialsECOG_single_PFC;

        %% RMS tuning for Fig. 2D-F
        XOrder = 1:max(nSTDs);

        windowTuningD = [60, 120]; % ms, AC #40
        tuningAC_D = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuningD), "UniformOutput", false), trialsECOG_single_AC, "UniformOutput", false);
        tuningAC_D = cellfun(@(x) cat(2, x{:}), tuningAC_D, "UniformOutput", false);
        tuningMeanAC_D = cellfun(@(x) mean(x, 2), tuningAC_D, "UniformOutput", false);
        tuningErrAC_D  = cellfun(@(x) mu.se(x, 2), tuningAC_D, "UniformOutput", false);
        tuningMeanAC_D = cat(2, tuningMeanAC_D{:});
        tuningErrAC_D  = cat(2, tuningErrAC_D{:});

        windowTuningE = [190, 250]; % ms, AC #27
        tuningAC_E = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuningE), "UniformOutput", false), trialsECOG_single_AC, "UniformOutput", false);
        tuningAC_E = cellfun(@(x) cat(2, x{:}), tuningAC_E, "UniformOutput", false);
        tuningMeanAC_E = cellfun(@(x) mean(x, 2), tuningAC_E, "UniformOutput", false);
        tuningErrAC_E  = cellfun(@(x) mu.se(x, 2), tuningAC_E, "UniformOutput", false);
        tuningMeanAC_E = cat(2, tuningMeanAC_E{:});
        tuningErrAC_E  = cat(2, tuningErrAC_E{:});

        windowTuningF = [0, 500]; % ms, PFC #50
        tuningPFC_F = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuningF), "UniformOutput", false), trialsECOG_single_PFC, "UniformOutput", false);
        tuningPFC_F = cellfun(@(x) cat(2, x{:}), tuningPFC_F, "UniformOutput", false);
        tuningMeanPFC_F = cellfun(@(x) mean(x, 2), tuningPFC_F, "UniformOutput", false);
        tuningErrPFC_F  = cellfun(@(x) mu.se(x, 2), tuningPFC_F, "UniformOutput", false);
        tuningMeanPFC_F = cat(2, tuningMeanPFC_F{:});
        tuningErrPFC_F  = cat(2, tuningErrPFC_F{:});

        R.(MONKEY).XOrder = XOrder(:);
        R.(MONKEY).windowTuningD = windowTuningD;
        R.(MONKEY).tuningMeanAC_D = tuningMeanAC_D;
        R.(MONKEY).tuningErrAC_D = tuningErrAC_D;
        R.(MONKEY).windowTuningE = windowTuningE;
        R.(MONKEY).tuningMeanAC_E = tuningMeanAC_E;
        R.(MONKEY).tuningErrAC_E = tuningErrAC_E;
        R.(MONKEY).windowTuningF = windowTuningF;
        R.(MONKEY).tuningMeanPFC_F = tuningMeanPFC_F;
        R.(MONKEY).tuningErrPFC_F = tuningErrPFC_F;
    end

    clear dataRawAC dataRawPFC trialAll trialsECOG_AC trialsECOG_PFC trialsECOG_AC_bs trialsECOG_PFC_bs
    clear chMeanAC chErrAC chMeanPFC chErrPFC cwtresAC0 cwtresPFC0
end

%% Prepare variables after computation
RX = R.XX;
RC = R.CC;

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Plot Figure 2A-C
% Fig. 2A, AC #40 suppression
FigTFR = mu_plotTFR(RX.cwtresAC0, RX.f, RX.window, "Channels", exampleChAC_neg, "GridSize", [1, 1]);
mu.addLines(FigTFR, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(FigTFR, struct("Y", 1000 / RX.ISI, "linewidth", 1, "color", "w", "linestyle", "--"));
mu.scaleAxes(FigTFR, "y", [-inf, fRange(2)]);
axTFR = gca;
FigInt = figure;
ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
ax = mu.copyaxes(axTFR, ax);
colormap(FigInt, 'jet');
set(ax, "CLim", [0, 0.2]);
xticks(ax, 0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI);
xticklabels(ax, compose('%d', (0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI) / 1e3));
yticks(ax, 2.^(-1:2:5));
title(ax, '');
ylabel(ax, "F (Hz)");
xlabel(ax, "Time (s)");
set(ax, "YMinorTick", "off");
close(FigTFR);

ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(ax, RX.t, RX.chMeanAC(exampleChAC_neg, :), RX.chErrAC(exampleChAC_neg, :), "Color", [0, 0, 0]);
plot(ax, RX.t, RX.chMeanAC(exampleChAC_neg, :), "Color", [0, 0, 0], "LineWidth", 0.75, "Tag", "setPlotModeExclusion");
ylim(ax, [-1, inf]);
yticks(ax, -1:1);
ylabel(ax, "Norm Resp");
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0, 0, 0], "linestyle", "--"));
mu.setPlotMode(FigInt, "pdf");
mu.exportFigure2PDF(FigInt, '..\Docs\Figures\pdf\single\Figure 2A.pdf', 85, 60);

% Fig. 2B, AC #27 enhancement
FigTFR = mu_plotTFR(RX.cwtresAC0, RX.f, RX.window, "Channels", exampleChAC_pos, "GridSize", [1, 1]);
mu.addLines(FigTFR, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(FigTFR, struct("Y", 1000 / RX.ISI, "linewidth", 1, "color", "w", "linestyle", "--"));
mu.scaleAxes(FigTFR, "y", [-inf, fRange(2)]);
axTFR = gca;
FigInt = figure;
ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
ax = mu.copyaxes(axTFR, ax);
colormap(FigInt, 'jet');
set(ax, "CLim", [0, 0.3]);
xticks(ax, 0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI);
xticklabels(ax, compose('%d', (0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI) / 1e3));
yticks(ax, 2.^(-1:2:5));
title(ax, '');
ylabel(ax, "F (Hz)");
xlabel(ax, "Time (s)");
set(ax, "YMinorTick", "off");
close(FigTFR);

ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(ax, RX.t, RX.chMeanAC(exampleChAC_pos, :), RX.chErrAC(exampleChAC_pos, :), "Color", [0, 0, 0]);
plot(ax, RX.t, RX.chMeanAC(exampleChAC_pos, :), "Color", [0, 0, 0], "LineWidth", 0.75, "Tag", "setPlotModeExclusion");
ylim(ax, [-1, inf]);
yticks(ax, -1:1);
ylabel(ax, "Norm Resp");
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0, 0, 0], "linestyle", "--"));
mu.setPlotMode(FigInt, "pdf");
mu.exportFigure2PDF(FigInt, '..\Docs\Figures\pdf\single\Figure 2B.pdf', 85, 60);

% Fig. 2C, PFC #50 enhancement
FigTFR = mu_plotTFR(RX.cwtresPFC0, RX.f, RX.window, "Channels", exampleChPFC_pos, "GridSize", [1, 1]);
mu.addLines(FigTFR, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(FigTFR, struct("Y", 1000 / RX.ISI, "linewidth", 1, "color", "w", "linestyle", "--"));
mu.scaleAxes(FigTFR, "y", [-inf, fRange(2)]);
axTFR = gca;
FigInt = figure;
ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
ax = mu.copyaxes(axTFR, ax);
colormap(FigInt, 'jet');
set(ax, "CLim", [0, 6e-2]);
xticks(ax, 0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI);
xticklabels(ax, compose('%d', (0:2 * RX.ISI:max(RX.nSTDs) * RX.ISI) / 1e3));
yticks(ax, 2.^(-1:2:5));
title(ax, '');
ylabel(ax, "F (Hz)");
xlabel(ax, "Time (s)");
set(ax, "YMinorTick", "off");
close(FigTFR);

ax = mu.subplot(FigInt, 1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(ax, RX.t, RX.chMeanPFC(exampleChPFC_pos, :), RX.chErrPFC(exampleChPFC_pos, :), "Color", [0, 0, 0]);
plot(ax, RX.t, RX.chMeanPFC(exampleChPFC_pos, :), "Color", [0, 0, 0], "LineWidth", 0.75, "Tag", "setPlotModeExclusion");
ylim(ax, [-0.3, 0.3]);
yticks(ax, [-0.3, 0, 0.3]);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(RX.ISI * (1:max(RX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0, 0, 0], "linestyle", "--"));
mu.setPlotMode(FigInt, "pdf");
mu.exportFigure2PDF(FigInt, '..\Docs\Figures\pdf\single\Figure 2C.pdf', 85, 60);

%% Plot Figure 2D-F, RMS tuning and order-aligned responses
params = {"Color", [0, 0, 0], "LineWidth", 0.75, "CapSize", 3};

% Fig. 2D RMS
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(RX.XOrder, RX.tuningMeanAC_D(exampleChAC_neg, :), RX.tuningErrAC_D(exampleChAC_neg, :), params{:});
xlim([0, max(RX.XOrder)]);
ylim([0, 1]);
xticks(0:2:max(RX.XOrder));
yticks(0:0.5:1);
temp = compose("%d", 0:2:max(RX.XOrder));
temp(2:end - 1) = "";
xticklabels(temp);
xlabel("Sound order");
ylabel("RMS");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2D RMS tuning.pdf', 50, 30);

% Fig. 2E RMS
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(RX.XOrder, RX.tuningMeanAC_E(exampleChAC_pos, :), RX.tuningErrAC_E(exampleChAC_pos, :), params{:});
xlim([0, max(RX.XOrder)]);
ylim([0.2, 0.6]);
xticks(0:2:max(RX.XOrder));
yticks(0.2:0.2:0.6);
temp = compose("%d", 0:2:max(RX.XOrder));
temp(2:end - 1) = "";
xticklabels(temp);
xlabel("Sound order");
ylabel("RMS");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2E RMS tuning.pdf', 50, 30);

% Fig. 2F RMS
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(RX.XOrder, RX.tuningMeanPFC_F(exampleChPFC_pos, :), RX.tuningErrPFC_F(exampleChPFC_pos, :), params{:});
xlim([0, max(RX.XOrder)]);
ylim([0.1, 0.3]);
xticks(0:2:max(RX.XOrder));
yticks(0.1:0.1:0.3);
temp = compose("%d", 0:2:max(RX.XOrder));
temp(2:end - 1) = "";
xticklabels(temp);
xlabel("Sound order");
ylabel("RMS");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2F RMS tuning.pdf', 50, 30);

% Fig. 2D Wave
chDataAC = struct("chMean", RX.waveMean_AC, "chErr", RX.waveSE_AC, "color", colorsOrder, "legend", compose('%d', (1:max(RX.nSTDs))'));
Fig = mu_plotWaveArray(rmfield(chDataAC, "chErr"), [0, RX.ISI], "Channels", exampleChAC_neg, "GridSize", [1, 1], "LineParameters", {"LineWidth", 0.5});
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
ylim([-1, inf]);
yticks(-1:1);
xticks(0:100:500);
temp = compose("%d", 0:100:500);
temp(2:end - 1) = "";
xticklabels(temp);
title('');
close(Fig);
ylabel("Norm Resp");
xlabel("Time (ms)");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2D Wave.pdf', 50, 35);

% Fig. 2E Wave
Fig = mu_plotWaveArray(rmfield(chDataAC, "chErr"), [0, RX.ISI], "Channels", exampleChAC_pos, "GridSize", [1, 1], "LineParameters", {"LineWidth", 0.5});
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
ylim([-1, inf]);
yticks(-1:1);
xticks(0:100:500);
temp = compose("%d", 0:100:500);
temp(2:end - 1) = "";
xticklabels(temp);
title('');
close(Fig);
ylabel("Norm Resp");
xlabel("Time (ms)");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2E Wave.pdf', 50, 35);

% Fig. 2F Wave
chDataPFC = struct("chMean", RX.waveMean_PFC, "chErr", RX.waveSE_PFC, "color", colorsOrder, "legend", compose('%d', (1:max(RX.nSTDs))'));
Fig = mu_plotWaveArray(rmfield(chDataPFC, "chErr"), [0, RX.ISI], "Channels", exampleChPFC_pos, "GridSize", [1, 1], "LineParameters", {"LineWidth", 0.5});
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
ylim([-0.3, 0.3]);
yticks([-0.3, 0, 0.3]);
xticks(0:100:500);
temp = compose("%d", 0:100:500);
temp(2:end - 1) = "";
xticklabels(temp);
title('');
close(Fig);
ylabel("Norm Resp");
xlabel("Time (ms)");
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2F Wave.pdf', 50, 35);

%% Plot Figure 2G
colorsExample = {'#0072B2', '#D55E00', '#CC79A7'};
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
hold on;
plot(RX.t * 1e-3, scaleFactor * RX.pwAC(exampleChAC_neg, :)  , "Color", colorsExample{1}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
plot(RX.t * 1e-3, scaleFactor * RX.pwAC(exampleChAC_pos, :)  , "Color", colorsExample{2}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
plot(RX.t * 1e-3, scaleFactor * RX.pwPFC(exampleChPFC_pos, :), "Color", colorsExample{3}, "LineWidth", 1, "Tag", "setPlotModeExclusion");
tTemp = RX.t(RX.tIdx) * 1e-3;
plot(tTemp, scaleFactor * polyval(RX.p_fit_AC{1}{exampleChAC_neg}, tTemp)  , "Color", colorsExample{1}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
plot(tTemp, scaleFactor * polyval(RX.p_fit_AC{1}{exampleChAC_pos}, tTemp)  , "Color", colorsExample{2}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
plot(tTemp, scaleFactor * polyval(RX.p_fit_PFC{1}{exampleChPFC_pos}, tTemp), "Color", colorsExample{3}, "LineWidth", 1, "LineStyle", "--", "Tag", "setPlotModeExclusion");
yRange = ylim(gca);
plot(RX.ISI * [order_selected(1) - 1, order_selected(end)] * 1e-3, ones(1, 2) * yRange(1) + diff(yRange) * 0.01, "Color", [0.99 0.73 0.2], "LineWidth", 2, "Tag", "setPlotModeExclusion");
mu.addLines(struct("X", num2cell(RX.ISI * 1e-3 * (0:max(RX.nSTDs) - 1)'), "linewidth", 0.5, "color", [0.5, 0.5, 0.5], "linestyle", "--"));
xlim([0, RX.ISI * max(RX.nSTDs) * 1e-3]);
xticks((0:RX.ISI * 2:RX.ISI * max(RX.nSTDs)) * 1e-3);
xticklabels(compose("%d", (0:RX.ISI * 2:RX.ISI * max(RX.nSTDs)) * 1e-3));
xlabel("Time (s)");
ylabel(sprintf("Magnitude (×10^{-%d})", log10(scaleFactor)));
mu.setPlotMode(gcf, "pdf");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2G.pdf', 85, 40);

%% Plot Figure 2I
AC1_full  = RC.slopeAC;  % monkey C, AC
PFC1_full = RC.slopePFC; % monkey C, PFC
AC2_full  = RX.slopeAC;  % monkey X, AC
PFC2_full = RX.slopePFC; % monkey X, PFC

pAC1_full  = RC.pSlopeAC;
pPFC1_full = RC.pSlopePFC;
pAC2_full  = RX.pSlopeAC;
pPFC2_full = RX.pSlopePFC;

FigTopo = figure;
axTopo = gobjects(4, 1);

axTopo(1) = mu.subplot(FigTopo, 1, 4, 2, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(1), AC1_full, topoSizeAC, "ContourVal", pAC1_full < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);

axTopo(2) = mu.subplot(FigTopo, 1, 4, 1, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(2), AC2_full, topoSizeAC, "ContourVal", pAC2_full < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);

axTopo(3) = mu.subplot(FigTopo, 1, 4, 4, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(3), PFC1_full, topoSizePFC, "ContourVal", pPFC1_full < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);

axTopo(4) = mu.subplot(FigTopo, 1, 4, 3, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(axTopo(4), PFC2_full, topoSizePFC, "ContourVal", pPFC2_full < alphaVal, "Marker", "o", "ContourTh", 0.4, "ContourLineWidth", 0.3);

colormap(FigTopo, flipud(slanCM('RdYlBu')));
mu.scaleAxes(axTopo, "c", [-0.03, 0.03]);

mu.setPlotMode(FigTopo, "pdf", ...
    "*.LineWidth", 0.3, ...
    "Scatter.SizeData", 6, ...
    "Scatter.LineWidth", 0.1, ...
    "Axes.Visible", "off");

mu.exportFigure2PDF(FigTopo, "..\Docs\Figures\pdf\single\Figure 2I.pdf", 80, 15);

%% Plot Figure 2H
AC1  = AC1_full(CC_chs2AvgAC);
AC2  = AC2_full(XX_chs2AvgAC);
PFC1 = PFC1_full(CC_chs2AvgPFC);
PFC2 = PFC2_full(XX_chs2AvgPFC);

pAC1_plot  = pAC1_full(CC_chs2AvgAC);
pAC2_plot  = pAC2_full(XX_chs2AvgAC);
pPFC1_plot = pPFC1_full(CC_chs2AvgPFC);
pPFC2_plot = pPFC2_full(XX_chs2AvgPFC);

Fig2H = figure;
ax = mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);

tempPlot = cellfun(@(x) scaleFactor * x, {AC2, AC1, PFC2, PFC1}, "UniformOutput", false);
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

mu.setPlotMode(Fig2H, "pdf", ...
    "-except", "Type", "Scatter", ...
    "Line.LineWidth", 1);

mu.exportFigure2PDF(Fig2H, '..\Docs\Figures\pdf\single\Figure 2H.pdf', 50, 40);

%% Statistics for Figure 2H
Monkeys = [repmat({'C'}, [numel(AC1), 1]); ...
           repmat({'X'}, [numel(AC2), 1]); ...
           repmat({'C'}, [numel(PFC1), 1]); ...
           repmat({'X'}, [numel(PFC2), 1])];

Areas = [repmat({'AC'}, [numel(AC1) + numel(AC2), 1]); ...
         repmat({'PFC'}, [numel(PFC1) + numel(PFC2), 1])];

slopeForStat = [AC1; AC2; PFC1; PFC2];
[p, stats, effectSize, bf10, tbl] = mu.anovan(slopeForStat, {Areas, Monkeys}, 'model', 'interaction');

%% Collect variables for final panel-level MAT files
% Fig. 2A
D_Fig2A = struct();
D_Fig2A.meta.figure = "Figure 2";
D_Fig2A.meta.panel = "A";
D_Fig2A.meta.description = "Example AC channel showing repetition-related suppression.";
D_Fig2A.meta.monkeyCode = "XX";
D_Fig2A.meta.monkeyLabel = "X";
D_Fig2A.meta.condition = "Active";
D_Fig2A.meta.createdAt = createdAt;
D_Fig2A.meta.sourceScript = sourceScript;
D_Fig2A.area = "AC";
D_Fig2A.channel = exampleChAC_neg;
D_Fig2A.response.time_ms = RX.t(:);
D_Fig2A.response.mean = RX.chMeanAC(exampleChAC_neg, :).';
D_Fig2A.response.se = RX.chErrAC(exampleChAC_neg, :).';
D_Fig2A.response.unit = "normalized response";
D_Fig2A.tfr.time_ms = RX.t(:);
D_Fig2A.tfr.freq_Hz = RX.f(:);
D_Fig2A.tfr.magnitude = squeeze(RX.cwtresAC0(exampleChAC_neg, :, :));
D_Fig2A.tfr.unit = "CWT magnitude";
D_Fig2A.plot.window_ms = RX.window;
D_Fig2A.plot.freqRangeShown_Hz = fRange;
D_Fig2A.plot.cLim = [0, 0.2];
D_Fig2A.plot.soundOnset_ms = (0:RX.nSTDs(end) - 1)' * RX.ISI;
D_Fig2A.plot.repeatRateLine_Hz = 1000 / RX.ISI;
D_Fig2A.plot.colormap = "jet";

% Fig. 2B
D_Fig2B = struct();
D_Fig2B.meta = D_Fig2A.meta;
D_Fig2B.meta.panel = "B";
D_Fig2B.meta.description = "Example AC channel showing repetition-related enhancement.";
D_Fig2B.area = "AC";
D_Fig2B.channel = exampleChAC_pos;
D_Fig2B.response.time_ms = RX.t(:);
D_Fig2B.response.mean = RX.chMeanAC(exampleChAC_pos, :).';
D_Fig2B.response.se = RX.chErrAC(exampleChAC_pos, :).';
D_Fig2B.response.unit = "normalized response";
D_Fig2B.tfr.time_ms = RX.t(:);
D_Fig2B.tfr.freq_Hz = RX.f(:);
D_Fig2B.tfr.magnitude = squeeze(RX.cwtresAC0(exampleChAC_pos, :, :));
D_Fig2B.tfr.unit = "CWT magnitude";
D_Fig2B.plot.window_ms = RX.window;
D_Fig2B.plot.freqRangeShown_Hz = fRange;
D_Fig2B.plot.cLim = [0, 0.3];
D_Fig2B.plot.soundOnset_ms = (0:RX.nSTDs(end) - 1)' * RX.ISI;
D_Fig2B.plot.repeatRateLine_Hz = 1000 / RX.ISI;
D_Fig2B.plot.colormap = "jet";

% Fig. 2C
D_Fig2C = struct();
D_Fig2C.meta = D_Fig2A.meta;
D_Fig2C.meta.panel = "C";
D_Fig2C.meta.description = "Example PFC channel showing repetition-related enhancement.";
D_Fig2C.area = "PFC";
D_Fig2C.channel = exampleChPFC_pos;
D_Fig2C.response.time_ms = RX.t(:);
D_Fig2C.response.mean = RX.chMeanPFC(exampleChPFC_pos, :).';
D_Fig2C.response.se = RX.chErrPFC(exampleChPFC_pos, :).';
D_Fig2C.response.unit = "normalized response";
D_Fig2C.tfr.time_ms = RX.t(:);
D_Fig2C.tfr.freq_Hz = RX.f(:);
D_Fig2C.tfr.magnitude = squeeze(RX.cwtresPFC0(exampleChPFC_pos, :, :));
D_Fig2C.tfr.unit = "CWT magnitude";
D_Fig2C.plot.window_ms = RX.window;
D_Fig2C.plot.freqRangeShown_Hz = fRange;
D_Fig2C.plot.cLim = [0, 6e-2];
D_Fig2C.plot.soundOnset_ms = (0:RX.nSTDs(end) - 1)' * RX.ISI;
D_Fig2C.plot.repeatRateLine_Hz = 1000 / RX.ISI;
D_Fig2C.plot.colormap = "jet";

% Fig. 2D
tOrder = linspace(0, RX.ISI, size(RX.waveMean_AC{1}, 2));
nOrder = numel(RX.waveMean_AC);
waveMeanMat = nan(nOrder, numel(tOrder));
waveSEMat = nan(nOrder, numel(tOrder));
for oIndex = 1:nOrder
    waveMeanMat(oIndex, :) = RX.waveMean_AC{oIndex}(exampleChAC_neg, :);
    waveSEMat(oIndex, :) = RX.waveSE_AC{oIndex}(exampleChAC_neg, :);
end

D_Fig2D = struct();
D_Fig2D.meta.figure = "Figure 2";
D_Fig2D.meta.panel = "D";
D_Fig2D.meta.description = "Order-aligned responses and RMS tuning for example AC suppression channel.";
D_Fig2D.meta.monkeyCode = "XX";
D_Fig2D.meta.monkeyLabel = "X";
D_Fig2D.meta.condition = "Active";
D_Fig2D.meta.createdAt = createdAt;
D_Fig2D.meta.sourceScript = sourceScript;
D_Fig2D.area = "AC";
D_Fig2D.channel = exampleChAC_neg;
D_Fig2D.orderWave.soundOrder = (1:nOrder).';
D_Fig2D.orderWave.time_ms = tOrder(:);
D_Fig2D.orderWave.mean = waveMeanMat;
D_Fig2D.orderWave.se = waveSEMat;
D_Fig2D.orderWave.unit = "normalized response";
D_Fig2D.rms.soundOrder = RX.XOrder(:);
D_Fig2D.rms.window_ms = RX.windowTuningD;
D_Fig2D.rms.mean = RX.tuningMeanAC_D(exampleChAC_neg, :).';
D_Fig2D.rms.se = RX.tuningErrAC_D(exampleChAC_neg, :).';
D_Fig2D.rms.unit = "RMS";

% Fig. 2E
waveMeanMat = nan(nOrder, numel(tOrder));
waveSEMat = nan(nOrder, numel(tOrder));
for oIndex = 1:nOrder
    waveMeanMat(oIndex, :) = RX.waveMean_AC{oIndex}(exampleChAC_pos, :);
    waveSEMat(oIndex, :) = RX.waveSE_AC{oIndex}(exampleChAC_pos, :);
end

D_Fig2E = struct();
D_Fig2E.meta = D_Fig2D.meta;
D_Fig2E.meta.panel = "E";
D_Fig2E.meta.description = "Order-aligned responses and RMS tuning for example AC enhancement channel.";
D_Fig2E.area = "AC";
D_Fig2E.channel = exampleChAC_pos;
D_Fig2E.orderWave.soundOrder = (1:nOrder).';
D_Fig2E.orderWave.time_ms = tOrder(:);
D_Fig2E.orderWave.mean = waveMeanMat;
D_Fig2E.orderWave.se = waveSEMat;
D_Fig2E.orderWave.unit = "normalized response";
D_Fig2E.rms.soundOrder = RX.XOrder(:);
D_Fig2E.rms.window_ms = RX.windowTuningE;
D_Fig2E.rms.mean = RX.tuningMeanAC_E(exampleChAC_pos, :).';
D_Fig2E.rms.se = RX.tuningErrAC_E(exampleChAC_pos, :).';
D_Fig2E.rms.unit = "RMS";

% Fig. 2F
waveMeanMat = nan(nOrder, numel(tOrder));
waveSEMat = nan(nOrder, numel(tOrder));
for oIndex = 1:nOrder
    waveMeanMat(oIndex, :) = RX.waveMean_PFC{oIndex}(exampleChPFC_pos, :);
    waveSEMat(oIndex, :) = RX.waveSE_PFC{oIndex}(exampleChPFC_pos, :);
end

D_Fig2F = struct();
D_Fig2F.meta = D_Fig2D.meta;
D_Fig2F.meta.panel = "F";
D_Fig2F.meta.description = "Order-aligned responses and RMS tuning for example PFC enhancement channel.";
D_Fig2F.area = "PFC";
D_Fig2F.channel = exampleChPFC_pos;
D_Fig2F.orderWave.soundOrder = (1:nOrder).';
D_Fig2F.orderWave.time_ms = tOrder(:);
D_Fig2F.orderWave.mean = waveMeanMat;
D_Fig2F.orderWave.se = waveSEMat;
D_Fig2F.orderWave.unit = "normalized response";
D_Fig2F.rms.soundOrder = RX.XOrder(:);
D_Fig2F.rms.window_ms = RX.windowTuningF;
D_Fig2F.rms.mean = RX.tuningMeanPFC_F(exampleChPFC_pos, :).';
D_Fig2F.rms.se = RX.tuningErrPFC_F(exampleChPFC_pos, :).';
D_Fig2F.rms.unit = "RMS";

% Fig. 2G
t_s = RX.t(:) * 1e-3;
tFit_s = RX.t(RX.tIdx) * 1e-3;

magnitudeG = [
    RX.pwAC(exampleChAC_neg, :);
    RX.pwAC(exampleChAC_pos, :);
    RX.pwPFC(exampleChPFC_pos, :)
];

coefG = [
    RX.p_fit_AC{1}{exampleChAC_neg};
    RX.p_fit_AC{1}{exampleChAC_pos};
    RX.p_fit_PFC{1}{exampleChPFC_pos}
];

fitYG = nan(3, numel(tFit_s));
fitYG(1, :) = polyval(RX.p_fit_AC{1}{exampleChAC_neg}, tFit_s);
fitYG(2, :) = polyval(RX.p_fit_AC{1}{exampleChAC_pos}, tFit_s);
fitYG(3, :) = polyval(RX.p_fit_PFC{1}{exampleChPFC_pos}, tFit_s);

D_Fig2G = struct();
D_Fig2G.meta.figure = "Figure 2";
D_Fig2G.meta.panel = "G";
D_Fig2G.meta.description = "Time courses of 1.8-2.2 Hz magnitude and linear fits for three example channels.";
D_Fig2G.meta.monkeyCode = "XX";
D_Fig2G.meta.monkeyLabel = "X";
D_Fig2G.meta.condition = "Active";
D_Fig2G.meta.createdAt = createdAt;
D_Fig2G.meta.sourceScript = sourceScript;
D_Fig2G.freqBand_Hz = fRanges{1};
D_Fig2G.soundOnset_s = (0:RX.nSTDs(end) - 1)' * RX.ISI * 1e-3;
D_Fig2G.fitWindow_s = RX.ISI * [order_selected(1) - 1, order_selected(end)] * 1e-3;
D_Fig2G.fitOrders = order_selected;
D_Fig2G.trace.name = ["AC_suppression"; "AC_enhancement"; "PFC_enhancement"];
D_Fig2G.trace.area = ["AC"; "AC"; "PFC"];
D_Fig2G.trace.channel = [exampleChAC_neg; exampleChAC_pos; exampleChPFC_pos];
D_Fig2G.trace.time_s = t_s;
D_Fig2G.trace.magnitude = magnitudeG;
D_Fig2G.trace.magnitude_display = scaleFactor * magnitudeG;
D_Fig2G.trace.unit = "CWT magnitude";
D_Fig2G.trace.displayUnit = "CWT magnitude, x10^-2";
D_Fig2G.fit.time_s = tFit_s;
D_Fig2G.fit.coef = coefG;
D_Fig2G.fit.y = fitYG;
D_Fig2G.fit.y_display = scaleFactor * fitYG;
D_Fig2G.fit.coefFormat = "polyfit coefficient [slope, intercept], x-axis unit = seconds";
D_Fig2G.plot.scaleFactor = scaleFactor;

% Fig. 2H
T_Fig2H = table();
T_Fig2H.area = string(Areas(:));
T_Fig2H.monkey = string(Monkeys(:));
T_Fig2H.channel = [
    CC_chs2AvgAC(:);
    XX_chs2AvgAC(:);
    CC_chs2AvgPFC(:);
    XX_chs2AvgPFC(:)
];
T_Fig2H.slope = slopeForStat(:);
T_Fig2H.slope_display = scaleFactor * slopeForStat(:);
T_Fig2H.pBootstrap = [
    pAC1_plot(:);
    pAC2_plot(:);
    pPFC1_plot(:);
    pPFC2_plot(:)
];
T_Fig2H.isSignificant = T_Fig2H.pBootstrap < alphaVal;
T_Fig2H.classification = strings(height(T_Fig2H), 1);
T_Fig2H.classification(T_Fig2H.slope > 0) = "Enhancement";
T_Fig2H.classification(T_Fig2H.slope < 0) = "Suppression";
T_Fig2H.classification(T_Fig2H.slope == 0) = "Zero";

D_Fig2H = struct();
D_Fig2H.meta.figure = "Figure 2";
D_Fig2H.meta.panel = "H";
D_Fig2H.meta.description = "Population distribution of 1.8-2.2 Hz magnitude slopes across included AC and PFC channels in monkeys X and C.";
D_Fig2H.meta.condition = "Active";
D_Fig2H.meta.createdAt = createdAt;
D_Fig2H.meta.sourceScript = sourceScript;
D_Fig2H.freqBand_Hz = fRanges{1};
D_Fig2H.fitOrders = order_selected;
D_Fig2H.alpha = alphaVal;
D_Fig2H.rawUnit = "magnitude slope, s^-1";
D_Fig2H.displayUnit = "magnitude slope, x10^-2 s^-1";
D_Fig2H.scaleFactorForDisplay = scaleFactor;
D_Fig2H.table = T_Fig2H;
D_Fig2H.plot.groupOrder = ["AC_C", "AC_X", "PFC_C", "PFC_X"];
D_Fig2H.plot.displayOrderInFigure = ["AC_X", "AC_C", "PFC_X", "PFC_C"];
D_Fig2H.plot.positions = [1, 2, 3.3, 4.3];
D_Fig2H.plot.groupLabels = ["X", "C", "X", "C"];
D_Fig2H.plot.ylim_display = [-4, 4];
D_Fig2H.plot.yticks_display = -4:2:4;
D_Fig2H.statistics.test = "two-way ANOVA";
D_Fig2H.statistics.model = "area * monkey";
D_Fig2H.statistics.factorNames = ["Area", "Monkey"];
D_Fig2H.statistics.p = p;
D_Fig2H.statistics.stats = stats;
D_Fig2H.statistics.effectSize = effectSize;
D_Fig2H.statistics.bf10 = bf10;
D_Fig2H.statistics.tbl = tbl;

% Fig. 2I
D_Fig2I = struct();
D_Fig2I.meta.figure = "Figure 2";
D_Fig2I.meta.panel = "I";
D_Fig2I.meta.description = "Topographic maps of 1.8-2.2 Hz magnitude slopes for AC and PFC arrays in monkeys X and C.";
D_Fig2I.meta.condition = "Active";
D_Fig2I.meta.createdAt = createdAt;
D_Fig2I.meta.sourceScript = sourceScript;
D_Fig2I.freqBand_Hz = fRanges{1};
D_Fig2I.fitOrders = order_selected;
D_Fig2I.alpha = alphaVal;
D_Fig2I.rawUnit = "magnitude slope, s^-1";
D_Fig2I.displayUnit = "magnitude slope, x10^-2 s^-1";
D_Fig2I.scaleFactorForDisplay = scaleFactor;
D_Fig2I.plot.displayOrder = ["X_AC", "C_AC", "X_PFC", "C_PFC"];
D_Fig2I.plot.colorLimit_raw = [-0.03, 0.03];
D_Fig2I.plot.colorLimit_display = scaleFactor * D_Fig2I.plot.colorLimit_raw;
D_Fig2I.plot.colormap = "flipud(slanCM('RdYlBu'))";

D_Fig2I.monkeyX.AC.channel = (1:numel(AC2_full))';
D_Fig2I.monkeyX.AC.slope = AC2_full(:);
D_Fig2I.monkeyX.AC.slope_display = scaleFactor * AC2_full(:);
D_Fig2I.monkeyX.AC.pBootstrap = pAC2_full(:);
D_Fig2I.monkeyX.AC.isSignificant = pAC2_full(:) < alphaVal;
D_Fig2I.monkeyX.AC.classification = strings(numel(AC2_full), 1);
D_Fig2I.monkeyX.AC.classification(AC2_full(:) > 0) = "Enhancement";
D_Fig2I.monkeyX.AC.classification(AC2_full(:) < 0) = "Suppression";
D_Fig2I.monkeyX.AC.classification(AC2_full(:) == 0) = "Zero";
D_Fig2I.monkeyX.AC.topoSize = topoSizeAC;

D_Fig2I.monkeyC.AC.channel = (1:numel(AC1_full))';
D_Fig2I.monkeyC.AC.slope = AC1_full(:);
D_Fig2I.monkeyC.AC.slope_display = scaleFactor * AC1_full(:);
D_Fig2I.monkeyC.AC.pBootstrap = pAC1_full(:);
D_Fig2I.monkeyC.AC.isSignificant = pAC1_full(:) < alphaVal;
D_Fig2I.monkeyC.AC.classification = strings(numel(AC1_full), 1);
D_Fig2I.monkeyC.AC.classification(AC1_full(:) > 0) = "Enhancement";
D_Fig2I.monkeyC.AC.classification(AC1_full(:) < 0) = "Suppression";
D_Fig2I.monkeyC.AC.classification(AC1_full(:) == 0) = "Zero";
D_Fig2I.monkeyC.AC.topoSize = topoSizeAC;

D_Fig2I.monkeyX.PFC.channel = (1:numel(PFC2_full))';
D_Fig2I.monkeyX.PFC.slope = PFC2_full(:);
D_Fig2I.monkeyX.PFC.slope_display = scaleFactor * PFC2_full(:);
D_Fig2I.monkeyX.PFC.pBootstrap = pPFC2_full(:);
D_Fig2I.monkeyX.PFC.isSignificant = pPFC2_full(:) < alphaVal;
D_Fig2I.monkeyX.PFC.classification = strings(numel(PFC2_full), 1);
D_Fig2I.monkeyX.PFC.classification(PFC2_full(:) > 0) = "Enhancement";
D_Fig2I.monkeyX.PFC.classification(PFC2_full(:) < 0) = "Suppression";
D_Fig2I.monkeyX.PFC.classification(PFC2_full(:) == 0) = "Zero";
D_Fig2I.monkeyX.PFC.topoSize = topoSizePFC;

D_Fig2I.monkeyC.PFC.channel = (1:numel(PFC1_full))';
D_Fig2I.monkeyC.PFC.slope = PFC1_full(:);
D_Fig2I.monkeyC.PFC.slope_display = scaleFactor * PFC1_full(:);
D_Fig2I.monkeyC.PFC.pBootstrap = pPFC1_full(:);
D_Fig2I.monkeyC.PFC.isSignificant = pPFC1_full(:) < alphaVal;
D_Fig2I.monkeyC.PFC.classification = strings(numel(PFC1_full), 1);
D_Fig2I.monkeyC.PFC.classification(PFC1_full(:) > 0) = "Enhancement";
D_Fig2I.monkeyC.PFC.classification(PFC1_full(:) < 0) = "Suppression";
D_Fig2I.monkeyC.PFC.classification(PFC1_full(:) == 0) = "Zero";
D_Fig2I.monkeyC.PFC.topoSize = topoSizePFC;

%% Final save
% Keep only the two intermediate prediction files.
t = RX.t;
f = RX.f;
tIdx = RX.tIdx;
slopeAC = RX.slopeAC;
slopePFC = RX.slopePFC;
pSlopeAC = RX.pSlopeAC;
pSlopePFC = RX.pSlopePFC;
isSigSlopeAC = RX.isSigSlopeAC;
isSigSlopePFC = RX.isSigSlopePFC;
slopeAC_bs = RX.slopeAC_bs;
slopePFC_bs = RX.slopePFC_bs;
p_fit_AC = RX.p_fit_AC;
p_fit_PFC = RX.p_fit_PFC;
pwAC = RX.pwAC;
pwPFC = RX.pwPFC;
slopeInfo = struct();
slopeInfo.figure = "Figure 2";
slopeInfo.panels = ["H", "I"];
slopeInfo.monkeyCode = "XX";
slopeInfo.monkeyLabel = "X";
slopeInfo.condition = "Active";
slopeInfo.ISI_ms = RX.ISI;
slopeInfo.freqBand_Hz = fRanges{1};
slopeInfo.orderSelected = order_selected;
slopeInfo.windowSlope_ms = RX.windowSlope;
slopeInfo.nbootstrap = nbootstrap;
slopeInfo.alpha = alphaVal;
slopeInfo.pValueType = "two-tailed bootstrap p = 2 * min(P(slope <= 0), P(slope >= 0))";
slopeInfo.rawUnit = "magnitude slope, s^-1";
slopeInfo.displayUnit = "magnitude slope, x10^-2 s^-1";
save("..\MAT Data\figure data\Prediction XX.mat", ...
    "t", "f", "tIdx", ...
    "slopeAC", "slopePFC", ...
    "pSlopeAC", "pSlopePFC", ...
    "isSigSlopeAC", "isSigSlopePFC", ...
    "slopeAC_bs", "slopePFC_bs", ...
    "p_fit_AC", "p_fit_PFC", ...
    "pwAC", "pwPFC", ...
    "slopeInfo", "-v7.3");

t = RC.t;
f = RC.f;
tIdx = RC.tIdx;
slopeAC = RC.slopeAC;
slopePFC = RC.slopePFC;
pSlopeAC = RC.pSlopeAC;
pSlopePFC = RC.pSlopePFC;
isSigSlopeAC = RC.isSigSlopeAC;
isSigSlopePFC = RC.isSigSlopePFC;
slopeAC_bs = RC.slopeAC_bs;
slopePFC_bs = RC.slopePFC_bs;
p_fit_AC = RC.p_fit_AC;
p_fit_PFC = RC.p_fit_PFC;
pwAC = RC.pwAC;
pwPFC = RC.pwPFC;
slopeInfo = struct();
slopeInfo.figure = "Figure 2";
slopeInfo.panels = ["H", "I"];
slopeInfo.monkeyCode = "CC";
slopeInfo.monkeyLabel = "C";
slopeInfo.condition = "Active";
slopeInfo.ISI_ms = RC.ISI;
slopeInfo.freqBand_Hz = fRanges{1};
slopeInfo.orderSelected = order_selected;
slopeInfo.windowSlope_ms = RC.windowSlope;
slopeInfo.nbootstrap = nbootstrap;
slopeInfo.alpha = alphaVal;
slopeInfo.pValueType = "two-tailed bootstrap p = 2 * min(P(slope <= 0), P(slope >= 0))";
slopeInfo.rawUnit = "magnitude slope, s^-1";
slopeInfo.displayUnit = "magnitude slope, x10^-2 s^-1";
save("..\MAT Data\figure data\Prediction CC.mat", ...
    "t", "f", "tIdx", ...
    "slopeAC", "slopePFC", ...
    "pSlopeAC", "pSlopePFC", ...
    "isSigSlopeAC", "isSigSlopePFC", ...
    "slopeAC_bs", "slopePFC_bs", ...
    "p_fit_AC", "p_fit_PFC", ...
    "pwAC", "pwPFC", ...
    "slopeInfo", "-v7.3");

D = D_Fig2A; save(fullfile(figDir, "Fig2A_XX_example_AC40_suppression.mat"), "D", "-v7.3");
D = D_Fig2B; save(fullfile(figDir, "Fig2B_XX_example_AC27_enhancement.mat"), "D", "-v7.3");
D = D_Fig2C; save(fullfile(figDir, "Fig2C_XX_example_PFC50_enhancement.mat"), "D", "-v7.3");
D = D_Fig2D; save(fullfile(figDir, "Fig2D_XX_AC40_order_wave_rms.mat"), "D", "-v7.3");
D = D_Fig2E; save(fullfile(figDir, "Fig2E_XX_AC27_order_wave_rms.mat"), "D", "-v7.3");
D = D_Fig2F; save(fullfile(figDir, "Fig2F_XX_PFC50_order_wave_rms.mat"), "D", "-v7.3");
D = D_Fig2G; save(fullfile(figDir, "Fig2G_XX_2Hz_magnitude_examples.mat"), "D", "-v7.3");
D = D_Fig2H; save(fullfile(figDir, "Fig2H_slope_population.mat"), "D", "-v7.3");
D = D_Fig2I; save(fullfile(figDir, "Fig2I_slope_topomap.mat"), "D", "-v7.3");

fprintf("Finished Step8_3_F2. Saved final panel-level MAT files to:\n%s\n", figDir);
fprintf("Intermediate files retained:\n%s\n%s\n", ...
    "..\MAT Data\figure data\Prediction XX.mat", ...
    "..\MAT Data\figure data\Prediction CC.mat");
