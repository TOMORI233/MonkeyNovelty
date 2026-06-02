%% Step8_7_SF10
% Supplementary Figure 10
% Passive prediction GC analysis.
%
% Structure:
%   1) Compute SFigure 10A data
%   2) Compute SFigure 10B data
%   3) Plot SFigure 10A-B
%   4) Save one independent MAT file per panel
%
% Notes:
%   - No local functions.
%   - No old upload mixed MAT files.
%   - No intermediate "Prediction corr passive.mat" cache.
%   - SFig10A follows the original example: nSTD = 9, Monkey X, passive.

ccc;

%% Paths
SINGLEPATHs_A = dir("..\MAT Data\granger result minus base\Prediction\9\average\XX\7-10Freq Passive\grangerres.mat");
SINGLEPATHs_A = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs_A, "UniformOutput", false);

GRANGERPATHs_B = dir("..\MAT Data\granger result minus base\Prediction\**\average\**\*Passive\grangerres.mat");
GRANGERPATHs_B = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs_B, "UniformOutput", false);

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_10");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;
scaleFactorA = 1e2;

colorsDir = {[0.53 0.16 0.55], [0.3 0.72 0.28]}; % AC->PFC, PFC->AC
colorsBand = {[1 0 0], [0.67 0.38 0.65], [0.96 0.5 0.2], [0.4 0.8 0.85], [0.44 0.75 0.27], [0.36 0.33 0.64]};

binSize = 100; % ms
step = 100; % ms
channels = 1:64;

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% ========================================================================
% Compute SFigure 10A data
%% ========================================================================
SFig10A = struct([]);

for sIndex = 1:length(SINGLEPATHs_A)

    disp(['Current SFig10A: ', SINGLEPATHs_A{sIndex}]);

    [~, ~, MONKEY] = mu.getlastpath(SINGLEPATHs_A{sIndex}, 2);
    monkeyLabel = MONKEY;
    if strcmpi(MONKEY, "XX")
        monkeyLabel = "X";
    elseif strcmpi(MONKEY, "CC")
        monkeyLabel = "C";
    end

    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']); %#ok<NASGU>

    dataA = load(SINGLEPATHs_A{sIndex});

    t = dataA.t;
    f = dataA.f;
    ISI = dataA.ISI;

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    fIdx_show = find(f <= 70, 1):numel(f) - 1;
    tIdx_show = t >= ISI * (3 - 1) & t <= ISI * 6;

    varNames = fieldnames(dataA);
    dirNamesA = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));
    dirNamesA = sort(dirNamesA);
    dirNamesA = dirNamesA([1, 3]); % reserve 2 directions, same as original script

    dirsA = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNamesA, "UniformOutput", false);
    dirsA = cellfun(@(x) strrep(x, '2', '→'), dirsA, "UniformOutput", false);
    dirsA = cellfun(@(x) strrep(x, '_', ' | '), dirsA, "UniformOutput", false);
    dirsA = cellfun(@(x) strrep(x, 'topo', ''), dirsA, "UniformOutput", false);

    tfrShown = cell(numel(dirNamesA), 1);
    spectrumMean = cell(numel(dirNamesA), 1);
    spectrumSE = cell(numel(dirNamesA), 1);
    bandTuning = cell(numel(dirNamesA), 1);

    for dIndex = 1:numel(dirNamesA)
        grangerspctrm = dataA.(dirNamesA{dIndex});

        % Use included AC channels, matching the original SFig10A example.
        grangerspctrmIncluded = grangerspctrm(chs2AvgAC, :, :);
        temp = squeeze(mean(grangerspctrmIncluded, 1)) * scaleFactorA; % freq x time

        tfrShown{dIndex} = temp;
        spectrumMean{dIndex} = mean(temp(fIdx_show, tIdx_show), 2);
        spectrumSE{dIndex} = std(temp(fIdx_show, tIdx_show), [], 2);

        bandTuning{dIndex} = cellfun(@(x) mean(temp(x, :), 1), fIdx, "UniformOutput", false);
        bandTuning{dIndex} = cat(1, bandTuning{dIndex}{:});
    end

    SFig10A(sIndex).MONKEY = string(MONKEY);
    SFig10A(sIndex).monkeyLabel = string(monkeyLabel);
    SFig10A(sIndex).sourceFile = string(SINGLEPATHs_A{sIndex});
    SFig10A(sIndex).condition = "Passive";
    SFig10A(sIndex).nSTD = 9;
    SFig10A(sIndex).ISI_ms = ISI;
    SFig10A(sIndex).t_ms = t(:);
    SFig10A(sIndex).f_Hz = f(:);
    SFig10A(sIndex).fRanges = fRanges;
    SFig10A(sIndex).fIdx = fIdx;
    SFig10A(sIndex).fIdx_show = fIdx_show(:);
    SFig10A(sIndex).tIdx_show = tIdx_show(:);
    SFig10A(sIndex).dirNames = string(dirNamesA);
    SFig10A(sIndex).dirLabels = string(dirsA);
    SFig10A(sIndex).channelsIncluded = chs2AvgAC(:);
    SFig10A(sIndex).tfrShown = tfrShown;
    SFig10A(sIndex).spectrumMean = spectrumMean;
    SFig10A(sIndex).spectrumSE = spectrumSE;
    SFig10A(sIndex).bandTuning = bandTuning;
    SFig10A(sIndex).scaleFactor = scaleFactorA;
end

%% ========================================================================
% Compute SFigure 10B data
%% ========================================================================
[~, tempPathParts] = cellfun(@(x) mu.getlastpath(x, 4), GRANGERPATHs_B, "UniformOutput", false);
nSTDs_B = cellfun(@(x) str2double(x{1}), tempPathParts);

[~, ~, monkeyCode_B] = cellfun(@(x) mu.getlastpath(x, 2), GRANGERPATHs_B, "UniformOutput", false);
monkeyCode_B = string(monkeyCode_B(:));

dataB = struct([]);
for index = 1:length(GRANGERPATHs_B)
    disp(['Current SFig10B: ', GRANGERPATHs_B{index}]);
    dataB = mu.structcat(dataB, load(GRANGERPATHs_B{index})); %#ok<SAGROW>
    dataB(index).sourceFile = string(GRANGERPATHs_B{index});
    dataB(index).monkeyCode = monkeyCode_B(index);
    dataB(index).nSTD = nSTDs_B(index);
end

ISI_B = dataB(1).ISI;
order_selected = [5, min(nSTDs_B) - 1];

varNames = fieldnames(dataB);
dirNamesB = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));
dirNamesB = sort(dirNamesB);
dirNamesB = dirNamesB([1, 2, 4, 3]); % AC->PFC|AC,PFC   PFC->AC|PFC,AC

dirsB = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNamesB, "UniformOutput", false);
dirsB = cellfun(@(x) strrep(x, '2', '→'), dirsB, "UniformOutput", false);
dirsB = cellfun(@(x) strrep(x, '_', ' | '), dirsB, "UniformOutput", false);
dirsB = cellfun(@(x) strrep(x, 'topo', ''), dirsB, "UniformOutput", false);

for index = 1:length(dataB)
    t = dataB(index).t;
    f = dataB(index).f;

    edges = ISI_B * (order_selected(1) - 1):step:ISI_B * order_selected(2);
    tIdx = arrayfun(@(x) t >= x & t < x + binSize, edges, "UniformOutput", false);
    dataB(index).t_binned = edges(:);

    fIdxB = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdxB = cellfun(@(x) x(1):x(end), fIdxB, "UniformOutput", false);
    dataB(index).fRanges = fRanges;
    dataB(index).fIdx = fIdxB;

    for dIndex = 1:length(dirNamesB)
        temp = dataB(index).(dirNamesB{dIndex});
        temp = cellfun(@(x) mean(temp(:, :, x), 3), tIdx, "UniformOutput", false);
        temp = cat(3, temp{:});
        temp = cellfun(@(x) mean(temp(:, x, :), 2), fIdxB, "UniformOutput", false);
        temp = cat(2, temp{:});
        dataB(index).(dirNamesB{dIndex}) = temp;
    end
end

monkeyCodesUnique = ["XX", "CC"];
monkeyLabelsUnique = ["X", "C"];
panelLabels = ["B", "B"];

SFig10B = struct([]);

for mIndex = 1:numel(monkeyCodesUnique)

    MONKEY = monkeyCodesUnique(mIndex);
    monkeyLabel = monkeyLabelsUnique(mIndex);

    dataTempMonkey = dataB([dataB.monkeyCode] == MONKEY);

    if isempty(dataTempMonkey)
        warning("No passive prediction GC data found for monkey %s.", MONKEY);
        continue;
    end

    [rho, p_pos, p_neg, mask_pos_all, mask_neg_all, mask_final] = deal(cell(length(dirNamesB), 1));

    for dIndex = 1:length(dirNamesB)

        nch = size(dataTempMonkey(1).(dirNamesB{dIndex}), 1);
        nFreqBand = length(fIdxB);
        nStdThis = numel(dataTempMonkey);

        rhoTemp = zeros(nch, nFreqBand, nStdThis);
        pTemp_pos = zeros(nch, nFreqBand, nStdThis);
        pTemp_neg = zeros(nch, nFreqBand, nStdThis);

        for nIndex = 1:nStdThis
            t = dataTempMonkey(nIndex).t_binned;
            grangerspctrm = dataTempMonkey(nIndex).(dirNamesB{dIndex});

            for fIndex = 1:size(grangerspctrm, 2)
                temp = squeeze(grangerspctrm(:, fIndex, :));
                [rhoTemp(:, fIndex, nIndex), ...
                 pTemp_pos(:, fIndex, nIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "right");
                [~, pTemp_neg(:, fIndex, nIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "left");
            end
        end

        rho{dIndex} = rhoTemp;
        p_pos{dIndex} = pTemp_pos;
        p_neg{dIndex} = pTemp_neg;

        maskPosDir = false(nch, nFreqBand);
        maskNegDir = false(nch, nFreqBand);
        maskFinalDir = false(nch, nFreqBand);

        for fIndex = 1:nFreqBand
            pThis_pos = squeeze(pTemp_pos(:, fIndex, :))'; % nSTD x channel
            pThis_neg = squeeze(pTemp_neg(:, fIndex, :))';

            maskSTD_pos = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pThis_pos, "UniformOutput", false);
            maskSTD_pos = cat(1, maskSTD_pos{:});
            maskSTD_pos = all(maskSTD_pos', 2);

            maskSTD_neg = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pThis_neg, "UniformOutput", false);
            maskSTD_neg = cat(1, maskSTD_neg{:});
            maskSTD_neg = all(maskSTD_neg', 2);

            maskPosDir(:, fIndex) = maskSTD_pos;
            maskNegDir(:, fIndex) = maskSTD_neg;

            % Original plotting used positive correlations only.
            maskFinalDir(:, fIndex) = maskSTD_pos;
        end

        mask_pos_all{dIndex} = maskPosDir;
        mask_neg_all{dIndex} = maskNegDir;
        mask_final{dIndex} = maskFinalDir;
    end

    SFig10B(mIndex).MONKEY = MONKEY;
    SFig10B(mIndex).monkeyLabel = monkeyLabel;
    SFig10B(mIndex).condition = "Passive";
    SFig10B(mIndex).sourceFiles = [dataTempMonkey.sourceFile]';
    SFig10B(mIndex).nSTDs = [dataTempMonkey.nSTD]';
    SFig10B(mIndex).ISI_ms = ISI_B;
    SFig10B(mIndex).binSize_ms = binSize;
    SFig10B(mIndex).step_ms = step;
    SFig10B(mIndex).orderSelected = order_selected;
    SFig10B(mIndex).timeEdges_ms = dataTempMonkey(1).t_binned(:);
    SFig10B(mIndex).fRanges = fRanges;
    SFig10B(mIndex).dirNames = string(dirNamesB);
    SFig10B(mIndex).dirLabels = string(dirsB);
    SFig10B(mIndex).rho = rho;
    SFig10B(mIndex).p_pos = p_pos;
    SFig10B(mIndex).p_neg = p_neg;
    SFig10B(mIndex).mask_pos = mask_pos_all;
    SFig10B(mIndex).mask_neg = mask_neg_all;
    SFig10B(mIndex).mask_final = mask_final;
end

%% ========================================================================
% Plot SFigure 10A
%% ========================================================================
for sIndex = 1:numel(SFig10A)

    t = SFig10A(sIndex).t_ms(:)';
    f = SFig10A(sIndex).f_Hz(:)';
    ISI = SFig10A(sIndex).ISI_ms;
    fIdx_show = SFig10A(sIndex).fIdx_show;
    tIdx_show = logical(SFig10A(sIndex).tIdx_show);
    dirsA = cellstr(SFig10A(sIndex).dirLabels);

    Fig10A = figure;
    clearvars ax1

    for dIndex = 1:numel(dirsA)

        tempTFR = SFig10A(sIndex).tfrShown{dIndex};

        ax1(dIndex) = mu.subplot(1, 2, dIndex, [0.8, 0.8]);
        imagesc("XData", t(tIdx_show), "YData", f(fIdx_show), "CData", tempTFR(fIdx_show, tIdx_show));
        set(gca, "XLimitMethod", "tight");
        set(gca, "YLimitMethod", "tight");
        set(gca, "YScale", "log");
        yticks([0, 2.^(-1:2:nextpow2(max(f(fIdx_show))) - 1)]);

        if dIndex > 1
            yticklabels('');
        else
            ylabel("F (Hz)");
        end

        xticks(min(t(tIdx_show)):ISI:max(t(tIdx_show)));
        tempTicks = compose('%g', (min(t(tIdx_show)):ISI:max(t(tIdx_show))) / 1e3);
        tempTicks(2:2:end) = {''};
        xticklabels(tempTicks);
        xlabel("Time (s)");
        set(gca, "YMinorTick", "off");
    end

    colormap('jet');
    cRangeA = mu.scaleAxes(ax1, "c", "off", "ignoreInvisible", true);

    sz = get(ax1(1), "Position");
    ax2 = axes("Position", [(sz(1) + sz(3) + ax1(2).Position(1)) / 2 - 0.04, sz(2), 0.08, sz(4)]);
    hold(ax2, "on");

    for dIndex = 1:numel(dirsA)
        mu.addWaveError(ax2, ...
            f(fIdx_show), ...
            SFig10A(sIndex).spectrumMean{dIndex}, ...
            SFig10A(sIndex).spectrumSE{dIndex}, ...
            "Color", colorsDir{dIndex});
        plot(ax2, ...
            f(fIdx_show), ...
            SFig10A(sIndex).spectrumMean{dIndex}, ...
            "LineWidth", 0.75, ...
            "Color", colorsDir{dIndex});
    end

    ylim([0, 4]);
    yticks(0:2:4);
    set(ax2, "View", [90, 90]);
    set(ax2, "XDir", "reverse");
    set(ax2, "XScale", "log");
    set(ax2, "XTick", []);
    set(ax2, "XMinorTick", "off");
    set(ax2, "YAxisLocation", "right");
    ax2.XAxis.Visible = "off";

    mu.setPlotMode(gcf, "pdf");
    mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 10A.pdf', 110, 50);

    %% Optional band-timecourse QC figure from original script, not exported in final panel
    Fig10A_band = figure;
    clearvars axBand
    for dIndex = 1:numel(dirsA)
        axBand(dIndex) = mu.subplot(1, 2, dIndex, [0.8, 0.8]);
        hold on;
        for fIndex = 1:numel(SFig10A(sIndex).fIdx)
            plot(t(tIdx_show), ...
                SFig10A(sIndex).bandTuning{dIndex}(fIndex, tIdx_show), ...
                "Color", colorsBand{fIndex}, ...
                "LineWidth", 0.75);
        end
        xticks(min(t(tIdx_show)):ISI:max(t(tIdx_show)));
        tempTicks = compose('%d', (min(t(tIdx_show)):ISI:max(t(tIdx_show))) / 1e3);
        tempTicks(2:2:end) = {''};
        xticklabels(tempTicks);
    end
    yRange = mu.scaleAxes("y");
    mu.addLines(struct("X", [2000, 3000], ...
                       "Y", ones(1, 2) * yRange(1) + diff(yRange) * 0.01, ...
                       "color", [0.99 0.73 0.2], ...
                       "linewidth", 2, "linestyle", "-"));
    close(Fig10A_band);

    SFig10A(sIndex).plot.cRange = cRangeA;
end

%% ========================================================================
% Plot SFigure 10B
%% ========================================================================
for mIndex = 1:numel(SFig10B)

    if isempty(SFig10B(mIndex).MONKEY)
        continue;
    end

    Fig10B = figure;
    clearvars ax

    for dIndex = 1:length(dirNamesB)
        for fIndex = 1:length(fRanges)

            ax(dIndex, fIndex) = mu.subplot(length(dirNamesB), length(fRanges), ...
                length(fRanges) * (dIndex - 1) + fIndex, ...
                "shape", "square-min");

            tempRho = squeeze(mean(SFig10B(mIndex).rho{dIndex}(:, fIndex, :), 3));
            mask = SFig10B(mIndex).mask_final{dIndex}(:, fIndex);

            mu_topoplotArray(ax(dIndex, fIndex), tempRho, [8, 8], ...
                "contourVal", mask, "contourTh", 0.4, ...
                "marker", "x", "MarkerSize", 8, ...
                "ContourLineWidth", 0.5, ...
                "MarkerLineWidth", 0.5);

            set(gca, "LineWidth", 1.5);
        end
    end

    colormap(flipud(slanCM('RdYlBu')));
    mu.scaleAxes(ax, "c", [-1, 1], "ignoreInvisible", true);
    mu.setPlotMode(gcf, "Axes.Visible", "off");

    mu.exportFigure2PDF(gcf, ['..\Docs\Figures\pdf\single\SFigure 10B-', char(SFig10B(mIndex).MONKEY), '.pdf'], 160, 80);
end

%% ========================================================================
% Save one independent MAT file per panel
%% ========================================================================
if ~isempty(SFig10A)
    D = struct();

    D.meta.figure = "Supplementary Figure 10";
    D.meta.panel = "A";
    D.meta.description = "Passive prediction GC time-frequency maps and frequency profiles for example monkey X passive session.";
    D.meta.monkeyCode = SFig10A(1).MONKEY;
    D.meta.monkeyLabel = SFig10A(1).monkeyLabel;
    D.meta.condition = "Passive";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceFile = SFig10A(1).sourceFile;

    D.nSTD = SFig10A(1).nSTD;
    D.ISI_ms = SFig10A(1).ISI_ms;
    D.time_ms = SFig10A(1).t_ms;
    D.freq_Hz = SFig10A(1).f_Hz;
    D.fRanges = SFig10A(1).fRanges;
    D.dirNames = SFig10A(1).dirNames;
    D.dirLabels = SFig10A(1).dirLabels;
    D.channelsIncluded = SFig10A(1).channelsIncluded;
    D.tfrShown = SFig10A(1).tfrShown;
    D.spectrumMean = SFig10A(1).spectrumMean;
    D.spectrumSE = SFig10A(1).spectrumSE;
    D.bandTuning = SFig10A(1).bandTuning;
    D.scaleFactor = SFig10A(1).scaleFactor;

    D.plot.fIdx_show = SFig10A(1).fIdx_show;
    D.plot.tIdx_show = SFig10A(1).tIdx_show;
    D.plot.cRange = SFig10A(1).plot.cRange;
    D.plot.colormap = "jet";

    save(fullfile(figDir, "SFig10A_passive_prediction_GC_TFR_XX.mat"), "D", "-v7.3");
end

for mIndex = 1:numel(SFig10B)

    if isempty(SFig10B(mIndex).MONKEY)
        continue;
    end

    D = struct();

    D.meta.figure = "Supplementary Figure 10";
    D.meta.panel = "B";
    D.meta.description = "Passive prediction GC temporal-correlation topographic maps across frequency bands and directions.";
    D.meta.monkeyCode = SFig10B(mIndex).MONKEY;
    D.meta.monkeyLabel = SFig10B(mIndex).monkeyLabel;
    D.meta.condition = "Passive";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceFiles = SFig10B(mIndex).sourceFiles;

    D.nSTDs = SFig10B(mIndex).nSTDs;
    D.ISI_ms = SFig10B(mIndex).ISI_ms;
    D.binSize_ms = SFig10B(mIndex).binSize_ms;
    D.step_ms = SFig10B(mIndex).step_ms;
    D.orderSelected = SFig10B(mIndex).orderSelected;
    D.timeEdges_ms = SFig10B(mIndex).timeEdges_ms;
    D.fRanges = SFig10B(mIndex).fRanges;
    D.dirNames = SFig10B(mIndex).dirNames;
    D.dirLabels = SFig10B(mIndex).dirLabels;
    D.alpha = alphaVal;
    D.significance = "right-tailed Spearman correlation, FDR corrected across channels for each nSTD, significant only if all nSTD conditions are significant.";

    D.rho = SFig10B(mIndex).rho;
    D.p_pos = SFig10B(mIndex).p_pos;
    D.p_neg = SFig10B(mIndex).p_neg;
    D.mask_pos = SFig10B(mIndex).mask_pos;
    D.mask_neg = SFig10B(mIndex).mask_neg;
    D.mask_final = SFig10B(mIndex).mask_final;

    D.plot.cRange = [-1, 1];
    D.plot.colormap = "flipud(slanCM('RdYlBu'))";

    save(fullfile(figDir, sprintf("SFig10B_%s_passive_prediction_GC_temporal_correlation.mat", ...
        SFig10B(mIndex).MONKEY)), "D", "-v7.3");
end

fprintf("Saved Supplementary Figure 10 panel data to:\n%s\n", figDir);
