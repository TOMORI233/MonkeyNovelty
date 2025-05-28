ccc;

%% Settings
% % CC
% MONKEY = 'CC';
% exampleChAC = 1;
% exampleChPFC = 22;
% exampleChAC_neg = 40;  % negative
% exampleChPFC_neg = 32; % negative
% posIndex = [1, 2];

% XX
MONKEY = 'XX';
exampleChAC = 27;  % positive
exampleChPFC = 47; % positive
exampleChAC_neg = 40;  % negative
exampleChPFC_neg = 32; % negative
posIndex = [3, 4];

%% Paths
RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_AC.mat' ]);
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);

RAWPATHsAC  = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

OUTPUTPATH = ['..\Figures\granger final output\', MONKEY, '\Prediction\raw\'];
mkdir(OUTPUTPATH);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

fRange = [0, 70]; % Hz
T = 10e3; % ms
step = 100; % ms
binSize = 100; % ms

% for tuning correlation
% order_selected = 2:4;
order_selected = 5:9;
windowTuning = [0, 300]; % ms
ncmb = 5;

%% Load
load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs = unique([trialAll.stdNum])';
window = [0, max(nSTDs) * ISI];
t = window(1):1 / fs * 1000:window(2);

dataRawAC = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
channelsAC = 1:size(trialsECOG_AC{1}, 1);
channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

colors = [{'k'};...
          {[1, 0.5, 0]}; ...
          flip(generateGradientColors(4, 'b', 0.2)); ...
          generateGradientColors(4, 'r', 0.2)];

%% Smooth
[trialsECOG_stdNum_AC, trialsECOG_stdNum_PFC] = deal(cell(length(nSTDs), 1));
for nIndex = 1:length(nSTDs)
    trialsECOG_stdNum_AC{nIndex} = cutData(trialsECOG_AC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
    trialsECOG_stdNum_PFC{nIndex} = cutData(trialsECOG_PFC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);

    if ~isempty(ncmb)
        temp = floor(length(trialsECOG_stdNum_AC{nIndex}) / ncmb);
        temp = mat2cell(trialsECOG_stdNum_AC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_AC{nIndex}) - ncmb * temp]);
        if length(temp{end}) < ncmb
            temp = temp(1:end - 1);
        end
        trialsECOG_stdNum_AC{nIndex} = cellfun(@calchMean, temp, "UniformOutput", false);

        temp = floor(length(trialsECOG_stdNum_PFC{nIndex}) / ncmb);
        temp = mat2cell(trialsECOG_stdNum_PFC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_PFC{nIndex}) - ncmb * temp]);
        if length(temp{end}) < ncmb
            temp = temp(1:end - 1);
        end
        trialsECOG_stdNum_PFC{nIndex} = cellfun(@calchMean, temp, "UniformOutput", false);
    end

end

%% Concatenate and average
% AC
temp = arrayfun(@(x) cutData(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanAC = calchMean(temp, "tail");
chErrAC = calchFunc(@SE, temp, "tail");
% all channels
plotRawWave(chMeanAC, chErrAC, window, 'AC');
[cwtresAC0, f, coi] = cwtAny(chMeanAC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresAC0 = squeeze(cwtresAC0);
plotTFA(cwtresAC0, f, coi, window, 'AC');
scaleAxes("y", [-inf, fRange(2)]);
scaleAxes("c", "on");
% example channel
FigTFR_ref = plotTFA(cwtresAC0, f, coi, window, 'AC', [1, 1], exampleChAC);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 1, "color", "w"));
addLines2Axes(struct("Y", num2cell(2.^(-1:nextpow2(fRange(2)) - 1)'), "width", 1, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
set(gca, "Visible", "off");
colorbar(gca, "off");
exportgraphics(FigTFR_ref, fullfile(OUTPUTPATH, 'Prediction raw TFR example ref.jpg'), "Resolution", 600);

FigTFR_AC = plotTFA(cwtresAC0, f, coi, window, 'AC', [1, 1], exampleChAC);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
set(gca, "Visible", "off");
colorbar(gca, "off");
% exportgraphics(FigTFR_AC, fullfile(OUTPUTPATH, ['Prediction raw TFR example AC CH-', num2str(exampleChAC), '.jpg']), "Resolution", 600);
% exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example AC CH-', num2str(exampleChAC), ' colorbar.jpg']))

FigTFR_AC_neg = plotTFA(cwtresAC0, f, coi, window, 'AC', [1, 1], exampleChAC_neg);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
set(gca, "Visible", "off");
colorbar(gca, "off");
% exportgraphics(FigTFR_AC_neg, fullfile(OUTPUTPATH, ['Prediction raw TFR example AC CH-', num2str(exampleChAC_neg), '.jpg']), "Resolution", 600);
% exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example AC CH-', num2str(exampleChAC_neg), ' colorbar.jpg']))

% PFC
temp = arrayfun(@(x) cutData(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanPFC = calchMean(temp, "tail");
chErrPFC = calchFunc(@SE, temp, "tail");
% all channels
plotRawWave(chMeanPFC, chErrPFC, window, 'PFC');
[cwtresPFC0, f, coi] = cwtAny(chMeanPFC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresPFC0 = squeeze(cwtresPFC0);
plotTFA(cwtresPFC0, f, coi, window, 'PFC');
scaleAxes("y", [-inf, fRange(2)]);
scaleAxes("c", "on");
% example channel
FigTFR_PFC = plotTFA(cwtresPFC0, f, [], window, 'PFC', [1, 1], exampleChPFC);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
set(gca, "Visible", "off");
colorbar(gca, "off");
exportgraphics(FigTFR_PFC, fullfile(OUTPUTPATH, ['Prediction raw TFR example PFC CH-', num2str(exampleChPFC), '.jpg']), "Resolution", 600);
exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example PFC CH-', num2str(exampleChPFC), ' colorbar.jpg']))

FigTFR_PFC_neg = plotTFA(cwtresPFC0, f, coi, window, 'PFC', [1, 1], exampleChPFC_neg);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
% set(gca, "Visible", "off");
% colorbar(gca, "off");
% exportgraphics(FigTFR_PFC_neg, fullfile(OUTPUTPATH, ['Prediction raw TFR example PFC CH-', num2str(exampleChPFC_neg), '.jpg']), "Resolution", 600);
% exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example PFC CH-', num2str(exampleChPFC_neg), ' colorbar.jpg']))

%% Prediction tuning - raw
% segment
[trialsECOG_single_AC, trialsECOG_single_PFC, ...
 waveMean_AC, waveSE_AC, waveMean_PFC, waveSE_PFC] = deal(cell(max(nSTDs), 1));
for nIndex = 1:max(nSTDs)
    if nIndex <= min(nSTDs)
        temp = rowFcn(@(x, y) cutData(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_AC, nSTDs, "UniformOutput", false);
        trialsECOG_single_AC{nIndex} = cat(1, temp{:});

        temp = rowFcn(@(x, y) cutData(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_PFC, nSTDs, "UniformOutput", false);
        trialsECOG_single_PFC{nIndex} = cat(1, temp{:});
    else
        trialsECOG_single_AC{nIndex} = cutData(trialsECOG_stdNum_AC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
        trialsECOG_single_PFC{nIndex} = cutData(trialsECOG_stdNum_PFC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
    end

    waveMean_AC{nIndex} = calchMean(trialsECOG_single_AC{nIndex});
    waveSE_AC{nIndex} = calchErr(trialsECOG_single_AC{nIndex});

    waveMean_PFC{nIndex} = calchMean(trialsECOG_single_PFC{nIndex});
    waveSE_PFC{nIndex} = calchErr(trialsECOG_single_PFC{nIndex});
end

chDataAC = struct("chMean", waveMean_AC, "chErr", waveSE_AC, "color", colors, "legend", num2cell((1:max(nSTDs))'));
chDataPFC = struct("chMean", waveMean_PFC, "chErr", waveSE_PFC, "color", colors, "legend", num2cell((1:max(nSTDs))'));

plotRawWaveMulti(chDataAC, [0, ISI], 'AC', [1, 1], exampleChAC);
plotRawWaveMulti(chDataPFC, [0, ISI], 'PFC', [1, 1], exampleChPFC);

[linspace(0, ISI, size(trialsECOG_single_AC{1}{1}, 2))', catcell(arrayfun(@(x) x.chMean(exampleChAC_neg, :)', chDataAC, "UniformOutput", false), 2)];
[linspace(0, ISI, size(trialsECOG_single_AC{1}{1}, 2))', catcell(arrayfun(@(x) x.chMean(exampleChPFC, :)', chDataPFC, "UniformOutput", false), 2)];

%% 
tuningMeanAC = cellfun(@(x) mean(abs(cutData(x, [0, ISI], windowTuning)), 2), waveMean_AC, "UniformOutput", false);
tuningMeanAC = cat(2, tuningMeanAC{:});
tuningErrAC = cellfun(@(x) SE(abs(cutData(x, [0, ISI], windowTuning)), 2), waveMean_AC, "UniformOutput", false);
tuningErrAC = cat(2, tuningErrAC{:});
tuningMeanPFC = cellfun(@(x) mean(abs(cutData(x, [0, ISI], windowTuning)), 2), waveMean_PFC, "UniformOutput", false);
tuningMeanPFC = cat(2, tuningMeanPFC{:});
tuningErrPFC = cellfun(@(x) SE(abs(cutData(x, [0, ISI], windowTuning)), 2), waveMean_PFC, "UniformOutput", false);
tuningErrPFC = cat(2, tuningErrPFC{:});

figure;
mSubplot(1, 2, 1, "shape", "square-min");
hold on;
X = 1:max(nSTDs);
errorbar(X, tuningMeanAC(exampleChAC, :), tuningErrAC(exampleChAC, :), "Color", "r", "LineWidth", 1, "DisplayName", ['AC-', num2str(exampleChAC)]);
errorbar(X, tuningMeanPFC(exampleChPFC, :), tuningErrAC(exampleChPFC, :), "Color", "b", "LineWidth", 1, "DisplayName", ['PFC-', num2str(exampleChPFC)]);
if exist("exampleChAC_neg", "var")
    errorbar(X, tuningMeanAC(exampleChAC_neg, :), tuningErrAC(exampleChAC_neg, :), "Color", "r", "LineStyle", "--", "LineWidth", 1, "DisplayName", ['AC-', num2str(exampleChAC_neg)]);
    errorbar(X, tuningMeanPFC(exampleChPFC_neg, :), tuningErrAC(exampleChPFC_neg, :), "Color", "b", "LineStyle", "--", "LineWidth", 1, "DisplayName", ['PFC-', num2str(exampleChPFC_neg)]);
end
errorbar(X, mean(tuningMeanAC - tuningMeanAC(:, order_selected(1)), 1), SE(tuningMeanAC - tuningMeanAC(:, order_selected(1)), 1), "Color", "r", "LineWidth", 2, "DisplayName", 'AC');
errorbar(X, mean(tuningMeanPFC - tuningMeanPFC(:, order_selected(1)), 1), SE(tuningMeanPFC - tuningMeanPFC(:, order_selected(1)), 1), "Color", "b", "LineWidth", 2, "DisplayName", 'PFC');
xlim([2, max(nSTDs)]);
legend;
xlabel("Standard sound order");
ylabel("\DeltaResponse");
title(['Tuning [', num2str(windowTuning(1)), ' ', num2str(windowTuning(2)), '] ms from ', num2str(order_selected(1)), ' to ', num2str(order_selected(end)), ' STD sound']);

[X', tuningMeanAC(exampleChAC, :)', tuningErrAC(exampleChAC, :)', ...
     tuningMeanAC(exampleChAC_neg, :)', tuningErrAC(exampleChAC_neg, :)'];
[X', tuningMeanPFC(exampleChPFC, :)', tuningErrPFC(exampleChPFC, :)', ...
     tuningMeanPFC(exampleChPFC_neg, :)', tuningErrPFC(exampleChPFC_neg, :)'];

mSubplot(1, 2, 2, "shape", "square-min");
[tuningSlopeAC, pTuningAC] = rowFcn(@(x) corr(x(order_selected)', order_selected', "type", "Pearson", "tail", "both"), tuningMeanAC);
[tuningSlopePFC, pTuningPFC] = rowFcn(@(x) corr(x(order_selected)', order_selected', "type", "Pearson", "tail", "both"), tuningMeanPFC);
mHistogram({tuningSlopeAC, tuningSlopePFC}, "FaceColor", {'r', 'b'}, "DisplayName", {'AC', 'PFC'});
X = prepareGroupData(tuningSlopeAC, tuningSlopePFC);
p = kruskalwallis(X(:, 1), X(:, 2), "off");
title(['Kruskal-Wallis test p=', num2str(p)]);

%% Prediction tuning - TFR
foi = fRanges;

% binned
% edges = (order_selected(1) - 1) * ISI:step:order_selected(2) * ISI - binSize;
edges = (order_selected(1) - 1:order_selected(end) - 1) * ISI;

tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;
[rhoAC, rhoPFC, pAC, pAC_neg, pPFC, pPFC_neg, p_fit_AC, p_fit_PFC, res_pw_fBand] = deal(cell(length(foi), 1));
figure;
for fIndex = 1:length(foi)
    fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
    fIdx = fIdx(2):fIdx(1);

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    p_fit_AC{fIndex, 1} = rowFcn(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresAC, "UniformOutput", false);
    p_fit_PFC{fIndex, 1} = rowFcn(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresPFC, "UniformOutput", false);

    [rhoAC{fIndex}, pAC{fIndex}] = rowFcn(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresAC);
    [rhoPFC{fIndex}, pPFC{fIndex}] = rowFcn(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresPFC);

    % vAC = rhoAC{fIndex};
    % vPFC = rhoPFC{fIndex};

    vAC = cellfun(@(x) x(1), p_fit_AC{fIndex});
    vPFC = cellfun(@(x) x(1), p_fit_PFC{fIndex});

    % topo
    mSubplot(2, length(foi), fIndex, "shape", "square-min");
    % ax1(fIndex) = plotTopo(vAC, "contourVal", fdr_bh(pAC{fIndex}, alphaVal, 'pdep'));
    ax1(fIndex) = plotTopo(vAC, "contourOpt", "off");
    colormap(ax1(fIndex), flipud(slanCM('RdYlBu')));
    layAx1(fIndex) = plotLayout(ax1(fIndex), posIndex(1));
    mSubplot(2, length(foi), length(foi) + fIndex, "shape", "square-min");
    % ax2(fIndex) = plotTopo(vPFC, "contourVal", fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'));
    ax2(fIndex) = plotTopo(vPFC, "contourOpt", "off");
    colormap(ax2(fIndex), flipud(slanCM('RdYlBu')));
    layAx2(fIndex) = plotLayout(ax2(fIndex), posIndex(2));

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));
    % res_pw_fBand{fIndex, 1} = [t(:), ...
    %     mean(cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} > 0, :), 1)', ...
    %     mean(cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} > 0, :), 1)', ...
    %     mean(cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} < 0, :), 1)', ...
    %     mean(cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} < 0, :), 1)'];
    res_pw_fBand{fIndex, 1} = [{cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} > 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} > 0, :)}; ...
                               {cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} < 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} < 0, :)}; ...
                               {cwtresAC(~fdr_bh(pAC{fIndex}, alphaVal, 'pdep'), :)}; ...
                               {cwtresPFC(~fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'), :)}];
    
end
% scaleAxes(ax0, "y");
cRange = scaleAxes([ax1, ax2], "c", "on", "symOpt", "max", "ignoreInvisible", true);

save(['Prediction ', MONKEY, '.mat'], "res_pw_fBand", "t", "rhoAC", "rhoPFC", "pAC", "pPFC", "p_fit_AC", "p_fit_PFC", "tIdx", "tuningSlopeAC", "tuningSlopePFC");

%% 
mExportgraphics([ax1(1), layAx1(1)], fullfile(OUTPUTPATH, 'Prediction tuning topo AC.jpg'), 'Resolution', 600);
mExportgraphics([ax2(1), layAx2(1)], fullfile(OUTPUTPATH, 'Prediction tuning topo PFC.jpg'), 'Resolution', 600);
exportcolorbar(cRange, fullfile(OUTPUTPATH, 'Prediction tuning topo colorbar.jpg'), flipud(slanCM('RdYlBu')));

%% 
res_example_chMeanAC = [t(:), chMeanAC(exampleChAC, :)'];
res_example_chMeanPFC = [t(:), chMeanPFC(exampleChPFC, :)'];
res_example_chMeanAC_neg = [t(:), chMeanAC(exampleChAC_neg, :)'];
res_example_chMeanPFC_neg = [t(:), chMeanPFC(exampleChPFC_neg, :)'];
