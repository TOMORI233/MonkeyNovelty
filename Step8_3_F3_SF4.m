%%% Figure 3 and Supplementary Figure 4
% Structure:
%   1) Compute all data for Figure 3A-B and Figure 3C/SFigure 4
%   2) Plot all panels
%   3) Save independent Zenodo MAT files for each final panel
%
% No local functions.

ccc;

%% Paths
% Figure 3A-B example: monkey C, nSTD = 9, active condition
SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\9\average\CC\7-10Freq Active\grangerres.mat");
SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

% Figure 3C and Supplementary Figure 4: all active prediction GC results
GRANGERPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\average\**\*Active\grangerres.mat");
GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);

[~, tempPathInfo] = cellfun(@(x) mu.getlastpath(x, 4), GRANGERPATHs, "UniformOutput", false);
nSTDs = cellfun(@(x) str2double(x{1}), tempPathInfo);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

colorsDir = {[0.53 0.16 0.55], [0.3 0.72 0.28]}; % AC->PFC, PFC->AC
colorsBand = {[1 0 0], [0.67 0.38 0.65], [0.96 0.5 0.2], [0.4 0.8 0.85], [0.44 0.75 0.27], [0.36 0.33 0.64]};

scaleFactor = 1e3;

binSize = 100; % ms
step = 100;    % ms

MONKEYs = {'CC'; 'XX'};
monkeyLabels = {'C'; 'X'};

%% Output paths
zenodoRoot = "..\MAT Data\figure data\zenodo";
fig3Dir = fullfile(zenodoRoot, "Figure_03");
sfig4Dir = fullfile(zenodoRoot, "Supplementary_Figure_04");

if ~exist(fig3Dir, "dir")
    mkdir(fig3Dir);
end
if ~exist(sfig4Dir, "dir")
    mkdir(sfig4Dir);
end

%% ============================================================
%  Compute Figure 3A-B
% ============================================================

if isempty(SINGLEPATHs)
    error("No grangerres.mat file found for Figure 3A-B.");
end

singlePath = SINGLEPATHs{1};
disp("Current Figure 3A-B source: " + string(singlePath));

dataAB = load(singlePath);

tAB = dataAB.t;
fAB = dataAB.f;
ISI_AB = dataAB.ISI;

if isfield(dataAB, "chs2AvgAC")
    chs2AvgAC_AB = dataAB.chs2AvgAC;
elseif exist("CC_chs2AvgAC", "var")
    chs2AvgAC_AB = CC_chs2AvgAC;
end

fIdxAB = cellfun(@(x) unique(dsearchn(fAB, x')), fRanges, "UniformOutput", false);
fIdxAB = cellfun(@(x) x(1):x(end), fIdxAB, "UniformOutput", false);

fIdx_show_AB = find(fAB <= 70, 1):numel(fAB) - 1;
tIdx_show_AB = tAB >= ISI_AB * (3 - 1) & tAB <= ISI_AB * 6;

varNamesAB = fieldnames(dataAB);
dirNamesAllAB = varNamesAB(matches(varNamesAB, regexpPattern("^grangerspctrm_.*$")));
dirNamesAllAB = sort(dirNamesAllAB);

idx1 = find(contains(dirNamesAllAB, "AC2PFC") & contains(dirNamesAllAB, "topoAC"), 1);
idx2 = find(contains(dirNamesAllAB, "PFC2AC") & contains(dirNamesAllAB, "topoAC"), 1);

if ~isempty(idx1) && ~isempty(idx2)
    dirNamesAB = dirNamesAllAB([idx1, idx2]);
else
    dirNamesAB = dirNamesAllAB([1, 3]); % original fallback
end

dirsAB = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNamesAB, "UniformOutput", false);
dirsAB = cellfun(@(x) strrep(x, '2', '→'), dirsAB, "UniformOutput", false);
dirsAB = cellfun(@(x) strrep(x, '_', ' | '), dirsAB, "UniformOutput", false);
dirsAB = cellfun(@(x) strrep(x, 'topo', ''), dirsAB, "UniformOutput", false);

gcTF_AB = cell(numel(dirNamesAB), 1);
gcTF_show_AB = cell(numel(dirNamesAB), 1);
gcFreqProfile_AB = cell(numel(dirNamesAB), 1);
gcFreqProfileSE_AB = cell(numel(dirNamesAB), 1);
tuningAB = cell(numel(dirNamesAB), 1);

for dIndex = 1:numel(dirNamesAB)
    grangerspctrm = dataAB.(dirNamesAB{dIndex});

    % Average across included AC channels, matching original Figure 3A-B maps
    tempTopo = squeeze(mean(grangerspctrm(chs2AvgAC_AB, :, :), 1)) * scaleFactor;

    gcTF_AB{dIndex} = tempTopo;
    gcTF_show_AB{dIndex} = tempTopo(fIdx_show_AB, tIdx_show_AB);

    tuningAB{dIndex} = cellfun(@(x) mean(tempTopo(x, :), 1), fIdxAB, "UniformOutput", false);
    tuningAB{dIndex} = cat(1, tuningAB{dIndex}{:});

    % Keep the original spectral-side profile behavior:
    % average across all channels in the selected direction.
    tempAll = squeeze(mean(grangerspctrm, 1)) * scaleFactor;
    gcFreqProfile_AB{dIndex} = mean(tempAll(fIdx_show_AB, tIdx_show_AB), 2);
    gcFreqProfileSE_AB{dIndex} = std(tempAll(fIdx_show_AB, tIdx_show_AB), [], 2);
end

%% ============================================================
%  Compute Figure 3C and Supplementary Figure 4
% ============================================================

if isempty(GRANGERPATHs)
    error("No grangerres.mat files found for Figure 3C / Supplementary Figure 4.");
end

data = struct([]);
for index = 1:length(GRANGERPATHs)
    disp("Loading correlation source: " + string(GRANGERPATHs{index}));
    temp = load(GRANGERPATHs{index});
    data = mu.structcat(data, temp);
    data(index).sourceFile = string(GRANGERPATHs{index});
    data(index).nSTD_from_path = nSTDs(index);
end

ISI = data(1).ISI;
order_selected = [5, min(nSTDs) - 1];

varNames = fieldnames(data);
dirNamesCorr = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));
dirNamesCorr = sort(dirNamesCorr);

if numel(dirNamesCorr) >= 4
    dirNamesCorr = dirNamesCorr([1, 2, 4, 3]); % AC->PFC|AC,PFC; PFC->AC|PFC,AC
end

for index = 1:length(data)
    t = data(index).t;
    f = data(index).f;

    edges = ISI * (order_selected(1) - 1):step:ISI * order_selected(2);
    tIdx = arrayfun(@(x) t >= x & t < x + binSize, edges, "UniformOutput", false);
    data(index).t = edges;

    fIdxCorr = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdxCorr = cellfun(@(x) x(1):x(end), fIdxCorr, "UniformOutput", false);

    for dIndex = 1:length(dirNamesCorr)
        data(index).(dirNamesCorr{dIndex}) = cellfun(@(x) mean(data(index).(dirNamesCorr{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
        data(index).(dirNamesCorr{dIndex}) = cat(3, data(index).(dirNamesCorr{dIndex}){:});
        data(index).(dirNamesCorr{dIndex}) = cellfun(@(x) mean(data(index).(dirNamesCorr{dIndex})(:, x, :), 2), fIdxCorr, "UniformOutput", false);
        data(index).(dirNamesCorr{dIndex}) = cat(2, data(index).(dirNamesCorr{dIndex}){:});
    end
end

dirsCorr = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNamesCorr, "UniformOutput", false);
dirsCorr = cellfun(@(x) strrep(x, '2', '→'), dirsCorr, "UniformOutput", false);
dirsCorr = cellfun(@(x) strrep(x, '_', ' | '), dirsCorr, "UniformOutput", false);
dirsCorr = cellfun(@(x) strrep(x, 'topo', ''), dirsCorr, "UniformOutput", false);

monkeyIDs = unique([data.monkeyID])';

[rho, p_pos, p_neg] = deal(cell(length(dirNamesCorr), 1));

for dIndex = 1:length(dirNamesCorr)
    nch = size(data(1).(dirNamesCorr{dIndex}), 1);
    [rhoTemp, pTemp_pos, pTemp_neg] = deal(zeros(nch, length(fIdxCorr), length(nSTDs) / length(monkeyIDs), length(monkeyIDs)));

    for mIndex = 1:length(monkeyIDs)
        dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));

        for nIndex = 1:length(dataTemp)
            t = dataTemp(nIndex).t;
            grangerspctrm = dataTemp(nIndex).(dirNamesCorr{dIndex});

            for fIndex = 1:size(grangerspctrm, 2)
                temp = squeeze(grangerspctrm(:, fIndex, :));

                [rhoTemp(:, fIndex, nIndex, mIndex), ...
                 pTemp_pos(:, fIndex, nIndex, mIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "right");

                [~, pTemp_neg(:, fIndex, nIndex, mIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "left");
            end
        end
    end

    rho{dIndex} = rhoTemp;
    p_pos{dIndex} = pTemp_pos;
    p_neg{dIndex} = pTemp_neg;
end

mask_pos = cell(length(dirNamesCorr), 1);
mask_neg = cell(length(dirNamesCorr), 1);

for dIndex = 1:length(dirNamesCorr)
    nch = size(rho{dIndex}, 1);
    nFreq = size(rho{dIndex}, 2);
    nMonkey = size(rho{dIndex}, 4);

    mask_pos{dIndex} = false(nch, nFreq, nMonkey);
    mask_neg{dIndex} = false(nch, nFreq, nMonkey);

    for mIndex = 1:nMonkey
        for fIndex = 1:nFreq
            pTemp_pos = squeeze(p_pos{dIndex}(:, fIndex, :, mIndex))';
            maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_pos, "UniformOutput", false);
            mask_pos{dIndex}(:, fIndex, mIndex) = all(cat(1, maskTemp{:})', 2);

            pTemp_neg = squeeze(p_neg{dIndex}(:, fIndex, :, mIndex))';
            maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_neg, "UniformOutput", false);
            mask_neg{dIndex}(:, fIndex, mIndex) = all(cat(1, maskTemp{:})', 2);
        end
    end
end

%% ============================================================
%  Plot Figure 3A
% ============================================================

Fig3A = figure;
ax1 = gobjects(numel(dirsAB), 1);

for dIndex = 1:numel(dirsAB)
    ax1(dIndex) = mu.subplot(1, 2, dIndex, [0.8, 0.8]);

    imagesc("XData", tAB(tIdx_show_AB), ...
            "YData", fAB(fIdx_show_AB), ...
            "CData", gcTF_show_AB{dIndex});

    set(gca, "XLimitMethod", "tight");
    set(gca, "YLimitMethod", "tight");
    set(gca, "YScale", "log");

    yticks([0, 2.^(-1:2:nextpow2(max(fAB(fIdx_show_AB))) - 1)]);

    if dIndex > 1
        yticklabels('');
    else
        ylabel("F (Hz)");
    end

    xticks(min(tAB(tIdx_show_AB)):ISI_AB:max(tAB(tIdx_show_AB)));
    tempLabel = compose('%d', (min(tAB(tIdx_show_AB)):ISI_AB:max(tAB(tIdx_show_AB))) / 1e3);
    tempLabel(2:2:end) = {''};
    xticklabels(tempLabel);

    xlabel("Time (s)");
    set(gca, "YMinorTick", "off");
end

colormap('jet');
cRangeFig3A = mu.scaleAxes(ax1, "c", "off", "ignoreInvisible", true);

sz = get(ax1(1), "Position");
ax2 = axes("Position", [(sz(1) + sz(3) + ax1(2).Position(1)) / 2 - 0.04, sz(2), 0.08, sz(4)]);

for dIndex = 1:numel(dirsAB)
    plot(ax2, fAB(fIdx_show_AB), gcFreqProfile_AB{dIndex}, ...
        "LineWidth", 0.75, ...
        "Color", colorsDir{dIndex});

    mu.addWaveError(ax2, fAB(fIdx_show_AB), gcFreqProfile_AB{dIndex}, gcFreqProfileSE_AB{dIndex}, ...
        "Color", colorsDir{dIndex});
end

ylim([2, 6]);
yticks(2:2:6);
set(ax2, "View", [90, 90]);
set(ax2, "XDir", "reverse");
set(ax2, "XScale", "log");
set(ax2, "XTick", []);
set(ax2, "XMinorTick", "off");
set(ax2, "YAxisLocation", "right");
ax2.XAxis.Visible = "off";

mu.setPlotMode(Fig3A, "pdf");
mu.exportFigure2PDF(Fig3A, '..\Docs\Figures\pdf\single\Figure 3A.pdf', 110, 50);

%% ============================================================
%  Plot Figure 3B
% ============================================================

Fig3B = figure;
axB = gobjects(numel(dirsAB), 1);

for dIndex = 1:numel(dirsAB)
    axB(dIndex) = mu.subplot(1, 2, dIndex, [0.8, 0.8]);
    hold on;

    for fIndex = 1:numel(fIdxAB)
        plot(tAB(tIdx_show_AB), tuningAB{dIndex}(fIndex, tIdx_show_AB), ...
            "Color", colorsBand{fIndex}, ...
            "LineWidth", 0.75);
    end

    xticks(min(tAB(tIdx_show_AB)):ISI_AB:max(tAB(tIdx_show_AB)));
    tempLabel = compose('%d', (min(tAB(tIdx_show_AB)):ISI_AB:max(tAB(tIdx_show_AB))) / 1e3);
    tempLabel(2:2:end) = {''};
    xticklabels(tempLabel);

    if dIndex == 1
        ylabel(sprintf("GC (×10^{-%d})", log10(scaleFactor)));
    end

    xlabel("Time (s)");
end

yRangeFig3B = mu.scaleAxes(axB, "y", [3, 6]);
set(axB, "YTick", 3:6);

mu.addLines(axB, struct("X", [2000, 3000], ...
                        "Y", ones(1, 2) * yRangeFig3B(1) + diff(yRangeFig3B) * 0.01, ...
                        "color", [0.99 0.73 0.2], ...
                        "linewidth", 2, ...
                        "linestyle", "-", ...
                        "Tag", "setPlotModeExclusion"));

mu.setPlotMode(Fig3B, "pdf", "Line.LineWidth", 0.75);
mu.exportFigure2PDF(Fig3B, '..\Docs\Figures\pdf\single\Figure 3B.pdf', 110, 45);

%% ============================================================
%  Plot Figure 3C and Supplementary Figure 4
% ============================================================

clearvars axC

for mIndex = 1:length(monkeyIDs)
    FigCorr(mIndex) = figure;

    for dIndex = 1:length(dirNamesCorr)
        for fIndex = 1:length(fIdxCorr)
            axC(dIndex, fIndex, mIndex) = mu.subplot(length(dirNamesCorr), length(fIdxCorr), length(fIdxCorr) * (dIndex - 1) + fIndex, "shape", "square-min");

            tempRho = squeeze(mean(rho{dIndex}(:, fIndex, :, mIndex), 3));
            mask = mask_pos{dIndex}(:, fIndex, mIndex);

            mu_topoplotArray(axC(dIndex, fIndex, mIndex), tempRho, [8, 8], ...
                "ContourVal", mask, ...
                "ContourTh", 0.4, ...
                "Marker", "o", ...
                "MarkerSize", 8, ...
                "ContourLineWidth", 0.5, ...
                "MarkerLineWidth", 0.3);
        end
    end

    colormap(flipud(slanCM('RdYlBu')));
    mu.scaleAxes(axC(:, :, mIndex), "c", [-1, 1], "ignoreInvisible", true);
    mu.setPlotMode(gcf, "Axes.Visible", "off");

    if strcmp(MONKEYs{mIndex}, 'CC')
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 3C.pdf', 160, 80);
    else
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 4.pdf', 160, 80);
    end
end

%% ============================================================
%  Save panel-level Zenodo data
% ============================================================

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Save Figure 3A
D = struct();

D.meta.figure = "Figure 3";
D.meta.panel = "A";
D.meta.description = "Time-frequency maps of prediction-period Granger causality in monkey C, averaged across included AC channels.";
D.meta.monkeyCode = "CC";
D.meta.monkeyLabel = "C";
D.meta.condition = "Active";
D.meta.sourceFile = string(singlePath);
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;

D.ISI_ms = ISI_AB;
D.nSTD = 9;
D.displayWindow_ms = [min(tAB(tIdx_show_AB)), max(tAB(tIdx_show_AB))];
D.displayWindowDescription = "1-3 s after first standard onset; this begins at the third standard sound for a 500-ms ISI.";
D.scaleFactorForDisplay = scaleFactor;
D.rawUnit = "GC";
D.displayUnit = "GC x10^-3";

D.directions.names = string(dirNamesAB(:));
D.directions.labels = string(dirsAB(:));

D.time_ms = tAB(tIdx_show_AB).';
D.freq_Hz = fAB(fIdx_show_AB).';
D.gcMap_display = gcTF_show_AB;
D.frequencyProfile_display = gcFreqProfile_AB;
D.frequencyProfileSE_display = gcFreqProfileSE_AB;

D.plot.cRange_display = cRangeFig3A;
D.plot.colormap = "jet";
D.plot.yScale = "log";
D.plot.yticks_Hz = [0, 2.^(-1:2:nextpow2(max(fAB(fIdx_show_AB))) - 1)];
D.plot.xticks_ms = min(tAB(tIdx_show_AB)):ISI_AB:max(tAB(tIdx_show_AB));

save(fullfile(fig3Dir, "Fig3A_prediction_GC_TFR_CC.mat"), "D", "-v7.3");

%% Save Figure 3B
D = struct();

D.meta.figure = "Figure 3";
D.meta.panel = "B";
D.meta.description = "Band-averaged prediction-period Granger causality time courses in monkey C.";
D.meta.monkeyCode = "CC";
D.meta.monkeyLabel = "C";
D.meta.condition = "Active";
D.meta.sourceFile = string(singlePath);
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;

D.ISI_ms = ISI_AB;
D.nSTD = 9;
D.scaleFactorForDisplay = scaleFactor;
D.rawUnit = "GC";
D.displayUnit = "GC x10^-3";

D.directions.names = string(dirNamesAB(:));
D.directions.labels = string(dirsAB(:));

D.freqBands_Hz = fRanges;
D.time_ms = tAB(:);
D.displayTime_ms = tAB(tIdx_show_AB).';
D.bandTimeCourse_display = tuningAB;

D.plot.highlightWindow_ms = [2000, 3000];
D.plot.ylim_display = yRangeFig3B;
D.plot.yticks_display = 3:6;
D.plot.colorsBand = colorsBand;
D.plot.colorsDirection = colorsDir;

save(fullfile(fig3Dir, "Fig3B_prediction_GC_band_timecourses_CC.mat"), "D", "-v7.3");

%% Save Figure 3C and Supplementary Figure 4
for mIndex = 1:length(monkeyIDs)
    D = struct();

    if strcmp(MONKEYs{mIndex}, 'CC')
        D.meta.figure = "Figure 3";
        D.meta.panel = "C";
        D.meta.description = "Topographic maps of temporal Spearman correlations in prediction-period GC for monkey C.";
        saveDir = fig3Dir;
        saveName = "Fig3C_prediction_GC_temporal_correlation_CC.mat";
    else
        D.meta.figure = "Supplementary Figure 4";
        D.meta.panel = "A";
        D.meta.description = "Topographic maps of temporal Spearman correlations in prediction-period GC for monkey X.";
        saveDir = sfig4Dir;
        saveName = "SFig4_prediction_GC_temporal_correlation_XX.mat";
    end

    D.meta.monkeyCode = string(MONKEYs{mIndex});
    D.meta.monkeyLabel = string(monkeyLabels{mIndex});
    D.meta.condition = "Active";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;

    D.sourceFiles = string({data([data.monkeyID] == monkeyIDs(mIndex)).sourceFile}).';
    D.monkeyID = monkeyIDs(mIndex);
    D.nSTD = nSTDs([data.monkeyID] == monkeyIDs(mIndex)).';
    D.ISI_ms = ISI;
    D.orderSelected = order_selected;
    D.binSize_ms = binSize;
    D.step_ms = step;
    D.timeBinStart_ms = data(find([data.monkeyID] == monkeyIDs(mIndex), 1)).t(:);
    D.freqBands_Hz = fRanges;

    D.directions.names = string(dirNamesCorr(:));
    D.directions.labels = string(dirsCorr(:));

    D.ord = "channel_frequencyBand_nSTD_direction";
    D.rho = cell(length(dirNamesCorr), 1);
    D.pRightTail = cell(length(dirNamesCorr), 1);
    D.pLeftTail = cell(length(dirNamesCorr), 1);
    D.maskRightTailFDR = cell(length(dirNamesCorr), 1);
    D.maskLeftTailFDR = cell(length(dirNamesCorr), 1);
    D.rhoMeanAcrossSTD = cell(length(dirNamesCorr), 1);

    for dIndex = 1:length(dirNamesCorr)
        D.rho{dIndex} = squeeze(rho{dIndex}(:, :, :, mIndex));
        D.pRightTail{dIndex} = squeeze(p_pos{dIndex}(:, :, :, mIndex));
        D.pLeftTail{dIndex} = squeeze(p_neg{dIndex}(:, :, :, mIndex));
        D.maskRightTailFDR{dIndex} = squeeze(mask_pos{dIndex}(:, :, mIndex));
        D.maskLeftTailFDR{dIndex} = squeeze(mask_neg{dIndex}(:, :, mIndex));
        D.rhoMeanAcrossSTD{dIndex} = squeeze(mean(rho{dIndex}(:, :, :, mIndex), 3));
    end

    D.alpha = alphaVal;
    D.pCorrection = "FDR pdep across channels for each nSTD, then significant only when all nSTD maps were significant.";
    D.plot.topoSize = [8, 8];
    D.plot.colorLimit = [-1, 1];
    D.plot.colormap = "flipud(slanCM('RdYlBu'))";
    D.plot.marker = "o";

    save(fullfile(saveDir, saveName), "D", "-v7.3");
end

fprintf("Saved Figure 3 and Supplementary Figure 4 panel data to:\n%s\n%s\n", fig3Dir, sfig4Dir);
