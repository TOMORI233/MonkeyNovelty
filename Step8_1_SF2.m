%%% Step8_2_SF2
% Merge and optimize Step8_2_SF2A.m and Step8_2_SF2B.m
% Goal:
%   1) Compute all data for Supplementary Figure 2A-B first.
%   2) Plot each panel after computation.
%   3) Save panel-level minimal Zenodo data at the end.
%   4) No local functions.

ccc;

%% Settings
monkeyCodes  = ["XX", "CC"];
monkeyLabels = ["X",  "C" ];
panelIDs     = ["A",  "B" ];

alphaVal = 0.05;

windowOnset = [0, 300];   % ms
windowBase  = [-200, 0];  % ms

ncmb = 20;

%% Paths and config
run("private\plotConfig.m");

pdfDir = "..\Docs\Figures\pdf\single";
zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_02");

if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Compute all data first
R = struct();

for mIndex = 1:numel(monkeyCodes)

    MONKEY = char(monkeyCodes(mIndex));

    fprintf("Computing Supplementary Figure 2%s for monkey %s...\n", panelIDs(mIndex), MONKEY);

    %% Locate AC data
    RAWPATHsAC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_AC.mat']);
    RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);

    if isempty(RAWPATHsAC)
        error("No AC prediction data found for monkey %s.", MONKEY);
    end

    %% Load AC data
    dataRawAC = cellfun(@load, RAWPATHsAC);

    load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");

    nSTDs = (1:max(unique([trialAll.stdNum])))';
    t = windowP(1):1 / fs * 1000:windowP(2);

    trialAll = cat(1, dataRawAC.trialAll);
    trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
    channelsAC = 1:size(trialsECOG_AC{1}, 1);

    %% Build block-averaged responses by standard order
    trialsECOG_stdNum_AC = cell(length(nSTDs), 1);

    for nIndex = 1:length(nSTDs)

        trialsECOG_stdNum_AC{nIndex} = mu.cutdata( ...
            trialsECOG_AC([trialAll.stdNum] >= nSTDs(nIndex)), ...
            windowP, ...
            [0, ISI * nSTDs(nIndex)] ...
        );

        if ~isempty(ncmb)
            nBlock = floor(length(trialsECOG_stdNum_AC{nIndex}) / ncmb);
            blockSizes = [ncmb * ones(nBlock, 1); length(trialsECOG_stdNum_AC{nIndex}) - ncmb * nBlock];
            temp = mat2cell(trialsECOG_stdNum_AC{nIndex}, blockSizes);

            if length(temp{end}) < ncmb
                temp = temp(1:end - 1);
            end

            trialsECOG_stdNum_AC{nIndex} = cellfun(@mu.calchMean, temp, "UniformOutput", false);
        end

    end

    %% Build block-averaged baseline responses
    nBlock = floor(length(trialsECOG_AC) / ncmb);
    blockSizes = [ncmb * ones(nBlock, 1); length(trialsECOG_AC) - ncmb * nBlock];
    temp = mat2cell(trialsECOG_AC, blockSizes);

    if length(temp{end}) < ncmb
        temp = temp(1:end - 1);
    end

    trialsECOG_stdNum_baseAC = cellfun(@mu.calchMean, temp, "UniformOutput", false);
    trialsECOG_stdNum_baseAC = mu.cutdata(trialsECOG_stdNum_baseAC, windowP, windowBase);

    %% RMS difference and statistics
    RMS_baseAC  = cellfun(@(x) rms(x, 2), trialsECOG_stdNum_baseAC, "UniformOutput", false);
    RMS_onsetAC = cellfun(@(x) rms(x, 2), mu.cutdata(trialsECOG_stdNum_AC{1}, [0, ISI], windowOnset), "UniformOutput", false);

    dRMS_AC = cellfun(@(x, y) x - y, RMS_onsetAC, RMS_baseAC, "UniformOutput", false);
    dRMS_AC = cat(2, dRMS_AC{:});

    [~, pOnsetAC] = mu.rowfun(@ttest, dRMS_AC);
    [~, ~, ~, pOnsetAC] = mu.fdr(pOnsetAC, 'method', 'pdep');

    valAC = mean(dRMS_AC, 2);

    %% Wave data
    chMeanAC = mu.calchMean(trialsECOG_AC);
    chErrAC  = mu.calchErr(trialsECOG_AC);

    %% Store computed results
    R(mIndex).MONKEY = string(MONKEY);
    R(mIndex).monkeyLabel = monkeyLabels(mIndex);
    R(mIndex).panel = panelIDs(mIndex);

    R(mIndex).RAWPATHsAC = string(RAWPATHsAC(:));

    R(mIndex).ISI = ISI;
    R(mIndex).fs = fs;
    R(mIndex).windowP = windowP;
    R(mIndex).t = t;
    R(mIndex).nSTDs = nSTDs;
    R(mIndex).channelsAC = channelsAC(:);

    R(mIndex).windowOnset = windowOnset;
    R(mIndex).windowBase = windowBase;
    R(mIndex).ncmb = ncmb;
    R(mIndex).alphaVal = alphaVal;

    R(mIndex).chMeanAC = chMeanAC;
    R(mIndex).chErrAC = chErrAC;

    R(mIndex).dRMS_AC = dRMS_AC;
    R(mIndex).mean_dRMS_AC = valAC;
    R(mIndex).pOnsetAC = pOnsetAC(:);
    R(mIndex).isSignificantAC = pOnsetAC(:) < alphaVal;
    R(mIndex).nBlock = size(dRMS_AC, 2);

end

%% Plot after all calculations
for mIndex = 1:numel(R)

    MONKEY = char(R(mIndex).MONKEY);
    panelID = char(R(mIndex).panel);

    fprintf("Plotting Supplementary Figure 2%s for monkey %s...\n", panelID, MONKEY);

    %% Wave array
    chData = [];
    chData.chMean = R(mIndex).chMeanAC;
    chData.chErr  = R(mIndex).chErrAC;

    FigWaveAC = mu_plotWaveArray(chData, R(mIndex).windowP, ...
        "GridSize", topoSizeAC, ...
        "LineParameters", {'color', [0, 0, 0]});

    mu.scaleAxes(FigWaveAC, "x", windowOnset);

    mu.setPlotMode(FigWaveAC, "pdf", ...
        "*.LineWidth", 0.5, ...
        "*.XAxis.Visible", "off", ...
        "*.YAxis.Visible", "off", ...
        "*.FontSize", 6);

    mu_scaleplate(FigWaveAC, ...
        "Position", [0.925, 0.01], ...
        "XVal", 100, ...
        "YVal", 1, ...
        "FontSize", 8);

    wavePDF = fullfile(pdfDir, sprintf("SFigure 2%s-%s AC wave.pdf", panelID, MONKEY));
    mu.exportFigure2PDF(FigWaveAC, wavePDF, 120, 95);

    %% Topographic map
    FigTopoAC = figure;
    ax = mu.subplot(FigTopoAC, 1, 1, 1, "shape", "square-min");

    mu_topoplotArray(ax, R(mIndex).mean_dRMS_AC, topoSizeAC, ...
        "ContourVal", R(mIndex).pOnsetAC < alphaVal, ...
        "Marker", "o");

    colormap(flipud(slanCM('RdYlBu')));

    cRange = clim(ax);
    cLimFinal = [0, roundn(cRange(2), -1)];
    clim(ax, cLimFinal);

    mu.setPlotMode(FigTopoAC, ...
        "*.LineWidth", 0.3, ...
        "Scatter.SizeData", 10, ...
        "Scatter.LineWidth", 0.1, ...
        "Axes.Visible", "off");

    topoPDF = fullfile(pdfDir, sprintf("SFigure 2%s-%s AC topo.pdf", panelID, MONKEY));
    mu.exportFigure2PDF(FigTopoAC, topoPDF, 30, 30);

    %% Store plot info for final saving
    R(mIndex).plot.wavePDF = string(wavePDF);
    R(mIndex).plot.topoPDF = string(topoPDF);
    R(mIndex).plot.topoCLim = cLimFinal;
    R(mIndex).plot.colormap = "flipud(slanCM('RdYlBu'))";
    R(mIndex).plot.scalePlate.x_ms = 100;
    R(mIndex).plot.scalePlate.y_normResp = 1;

end

%% Save panel-level minimal Zenodo data at the end
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

for mIndex = 1:numel(R)

    MONKEY = char(R(mIndex).MONKEY);
    panelID = char(R(mIndex).panel);

    D = struct();

    D.meta.figure = "Supplementary Figure 2";
    D.meta.panel = panelID;
    D.meta.description = "Sound-evoked AC responses and topographic RMS-difference map for one monkey.";
    D.meta.monkeyCode = R(mIndex).MONKEY;
    D.meta.monkeyLabel = R(mIndex).monkeyLabel;
    D.meta.condition = "Active";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceFiles = R(mIndex).RAWPATHsAC;
    D.meta.note = "Minimal panel-level data required to reproduce the wave-array and topographic map.";

    D.parameters.windowP_ms = R(mIndex).windowP;
    D.parameters.windowOnset_ms = R(mIndex).windowOnset;
    D.parameters.windowBase_ms = R(mIndex).windowBase;
    D.parameters.ISI_ms = R(mIndex).ISI;
    D.parameters.fs_Hz = R(mIndex).fs;
    D.parameters.nSTDs = R(mIndex).nSTDs;
    D.parameters.ncmb = R(mIndex).ncmb;
    D.parameters.alpha = R(mIndex).alphaVal;

    D.wave.time_ms = R(mIndex).t(:);
    D.wave.channel = R(mIndex).channelsAC(:);
    D.wave.mean = R(mIndex).chMeanAC;
    D.wave.se = R(mIndex).chErrAC;
    D.wave.unit = "normalized response";

    D.topomap.channel = R(mIndex).channelsAC(:);
    D.topomap.mean_dRMS = R(mIndex).mean_dRMS_AC(:);
    D.topomap.dRMS_by_block = R(mIndex).dRMS_AC;
    D.topomap.pOnset = R(mIndex).pOnsetAC(:);
    D.topomap.isSignificant = R(mIndex).isSignificantAC(:);
    D.topomap.topoSize = topoSizeAC;
    D.topomap.unit = "RMS[0,300 ms] - RMS[-200,0 ms]";

    D.plot.wavePDF = R(mIndex).plot.wavePDF;
    D.plot.topoPDF = R(mIndex).plot.topoPDF;
    D.plot.topoCLim = R(mIndex).plot.topoCLim;
    D.plot.colormap = R(mIndex).plot.colormap;
    D.plot.scalePlate = R(mIndex).plot.scalePlate;

    save(fullfile(figDir, sprintf("SFig2%s_%s_AC_sound_evoked_RMS_map.mat", panelID, MONKEY)), ...
        "D", "-v7.3");

end

fprintf("Saved Supplementary Figure 2 panel data to:\n%s\n", figDir);
