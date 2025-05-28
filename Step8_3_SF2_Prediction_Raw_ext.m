ccc;

%% Settings
% CC
MONKEY = 'CC';
% dayStr = 'cc20220908'; % ISI 700
% exampleChAC = 1;  % ISI 700
% exampleChPFC = 4; % ISI 700
dayStr = 'cc20221019'; % ISI 400
exampleChAC = 6;   % ISI 400
exampleChPFC = 17; % ISI 400
posIndex = [1, 2];
RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced ext)\single\', MONKEY, '\7-10Freq Active\', dayStr, '\Prediction Data_AC.mat' ]);
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced ext)\single\', MONKEY, '\7-10Freq Active\', dayStr, '\Prediction Data_PFC.mat']);

% XX
% MONKEY = 'XX';
% exampleChAC = 52;  % positive
% exampleChPFC = 30; % positive
% exampleChAC_neg = 40;  % negative
% exampleChPFC_neg = 40; % negative
% posIndex = [3, 4];
% RAWPATHsAC = dir("..\MAT Data\pre (re-referenced ext)\single\XX\7-10Freq Active\**\Prediction Data_AC.mat");
% RAWPATHsPFC = dir("..\MAT Data\pre (re-referenced ext)\single\XX\7-10Freq Active\**\Prediction Data_PFC.mat");

%% Paths
RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

OUTPUTPATH = ['..\Figures\granger final output\', MONKEY, '\Prediction\raw\'];

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

fRange = [0, 70]; % Hz
T = 10e3; % ms
step = 100; % ms
binSize = 100; % ms

% for tuning correlation
order_selected = [5, 9];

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

%% Concatenate and average
% AC
temp = arrayfun(@(x) cutData(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanAC = calchMean(temp, "tail");
chErrAC = calchFunc(@SE, temp, "tail");
% all channels
plotRawWave(chMeanAC, chErrAC, window, 'AC');
[cwtresAC0, f, coi] = cwtAny(chMeanAC, fs, "outType", "power", "tPad", T / 1e3);
cwtresAC0 = squeeze(cwtresAC0);
plotTFA(cwtresAC0, f, coi, window, 'AC');
scaleAxes("y", [-inf, fRange(2)]);
scaleAxes("c", "on");
% example channel
FigTFR_AC = plotTFA(cwtresAC0, f, coi, window, 'AC', [1, 1], exampleChAC);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
set(gca, "Visible", "off");
colorbar(gca, "off");
exportgraphics(FigTFR_AC,  fullfile(OUTPUTPATH, ['Prediction raw TFR ', num2str(ISI), ' example AC CH-', num2str(exampleChAC), '.jpg']), 'Resolution', 600);
exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example AC CH-', num2str(exampleChAC), ' colorbar.jpg']))

% PFC
temp = arrayfun(@(x) cutData(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanPFC = calchMean(temp, "tail");
chErrPFC = calchFunc(@SE, temp, "tail");
% all channels
plotRawWave(chMeanPFC, chErrPFC, window, 'PFC');
[cwtresPFC0, f, coi] = cwtAny(chMeanPFC, fs, "outType", "power", "tPad", T / 1e3);
cwtresPFC0 = squeeze(cwtresPFC0);
plotTFA(cwtresPFC0, f, coi, window, 'PFC');
scaleAxes("y", [-inf, fRange(2)]);
scaleAxes("c", "on");
% example channel
FigTFR_PFC = plotTFA(cwtresPFC0, f, coi, window, 'PFC', [1, 1], exampleChPFC);
addLines2Axes(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
addLines2Axes(struct("Y", 1000 / ISI, "width", 3, "color", "w"));
scaleAxes("y", [-inf, fRange(2)]);
cRange = scaleAxes("c", "on");
set(gca, "Visible", "off");
colorbar(gca, "off");
exportgraphics(FigTFR_PFC, fullfile(OUTPUTPATH, ['Prediction raw TFR ', num2str(ISI), ' example PFC CH-', num2str(exampleChPFC), '.jpg']), 'Resolution', 600);
exportcolorbar(cRange, fullfile(OUTPUTPATH, ['Prediction raw TFR example PFC CH-', num2str(exampleChAC), ' colorbar.jpg']))

%% Prediction tuning
foi = [{1000 / ISI + [-0.2, 0.2]}; fRanges(2:end)];

% binned
edges = (order_selected(1) - 1) * ISI:step:order_selected(2) * ISI - binSize;

tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(2) * ISI;
[rhoAC, rhoPFC, pAC, pAC_neg, pPFC, pPFC_neg] = deal(cell(length(foi), 1));
figure;
for fIndex = 1:length(foi)
    fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
    fIdx = fIdx(2):fIdx(1);

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    p_fit_AC{fIndex, 1} = rowFcn(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresAC, "UniformOutput", false);
    p_fit_PFC{fIndex, 1} = rowFcn(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresPFC, "UniformOutput", false);

    cwtresAC = arrayfun(@(x) mean(cwtresAC(:, t >= x & t < x + binSize), 2), edges, "UniformOutput", false);
    cwtresPFC = arrayfun(@(x) mean(cwtresPFC(:, t >= x & t < x + binSize), 2), edges, "UniformOutput", false);
    cwtresAC = cat(2, cwtresAC{:});
    cwtresPFC = cat(2, cwtresPFC{:});

    [rhoAC{fIndex}, pAC{fIndex}] = rowFcn(@(x) corr(x(:), edges(:), "tail", "both", "type", "Spearman"), cwtresAC);
    [rhoPFC{fIndex}, pPFC{fIndex}] = rowFcn(@(x) corr(x(:), edges(:), "tail", "both", "type", "Spearman"), cwtresPFC);

    % vAC = rhoAC{fIndex};
    % vPFC = rhoPFC{fIndex};

    vAC = cellfun(@(x) x(1), p_fit_AC{fIndex});
    vPFC = cellfun(@(x) x(1), p_fit_PFC{fIndex});

    % topo
    mSubplot(2, length(foi), fIndex, "shape", "square-min");
    % ax1(fIndex) = plotTopo(rhoAC{fIndex}, "contourVal", fdr_bh(pAC{fIndex}, alphaVal, 'pdep'));
    ax1(fIndex) = plotTopo(vAC, "contourOpt", "off");
    colormap(ax1(fIndex), flipud(slanCM('RdYlBu')));
    layAx1(fIndex) = plotLayout(ax1(fIndex), posIndex(1));
    mSubplot(2, length(foi), length(foi) + fIndex, "shape", "square-min");
    % ax2(fIndex) = plotTopo(rhoPFC{fIndex}, "contourVal", fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'));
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

save(['Prediction ', MONKEY, ' ext.mat'], "res_pw_fBand", "t", "rhoAC", "rhoPFC", "pAC", "pPFC", "p_fit_AC", "p_fit_PFC", "tIdx");

% scaleAxes(ax0, "y");
cRange = scaleAxes([ax1, ax2], "c", "on", "symOpt", "max", "ignoreInvisible", true);

%%
mExportgraphics([ax1(1), layAx1(1)], fullfile(OUTPUTPATH, ['Prediction ', num2str(ISI), ' tuning topo AC.jpg' ]), 'Resolution', 600);
mExportgraphics([ax2(1), layAx2(1)], fullfile(OUTPUTPATH, ['Prediction ', num2str(ISI), ' tuning topo PFC.jpg']), 'Resolution', 600);
exportcolorbar(cRange,               fullfile(OUTPUTPATH, ['Prediction ', num2str(ISI), ' tuning topo colorbar.jpg']), flipud(slanCM('RdYlBu')));

%% 
res_example_chMeanAC = [t(:), chMeanAC(exampleChAC, :)'];
res_example_chMeanPFC = [t(:), chMeanPFC(exampleChPFC, :)'];
