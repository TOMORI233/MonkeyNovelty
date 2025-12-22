ccc;

%% Settings
MONKEY = 'XX';

%% Paths
RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_AC.mat' ]);
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);

RAWPATHsAC  = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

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
% order_selected = 5:6;

ncmb = 20;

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

%% Grand average
% AC
temp = arrayfun(@(x) mu.cutdata(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanAC = mu.calchMean(temp, "tail");
chErrAC = mu.calchFunc(@mu.se, temp, "tail");
[cwtresAC0, f, ~] = mu.cwt(chMeanAC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresAC0 = squeeze(cwtresAC0);

% PFC
temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanPFC = mu.calchMean(temp, "tail");
chErrPFC = mu.calchFunc(@mu.se, temp, "tail");
[cwtresPFC0, ~, ~] = mu.cwt(chMeanPFC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresPFC0 = squeeze(cwtresPFC0);

%% Prediction tuning - TFR
foi = fRanges;

% binned
edges = (order_selected(1) - 1:order_selected(end) - 1) * ISI;

tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;
[rhoAC, rhoPFC, pAC, pAC_neg, pPFC, pPFC_neg, p_fit_AC, p_fit_PFC, res_pw_fBand] = deal(cell(length(foi), 1));
figure;
for fIndex = 1:length(foi)
    fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
    fIdx = fIdx(2):fIdx(1);

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    p_fit_AC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresAC, "UniformOutput", false);
    p_fit_PFC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresPFC, "UniformOutput", false);

    [rhoAC{fIndex}, pAC{fIndex}] = mu.rowfun(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresAC);
    [rhoPFC{fIndex}, pPFC{fIndex}] = mu.rowfun(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresPFC);

    % vAC = rhoAC{fIndex};
    % vPFC = rhoPFC{fIndex};

    vAC = cellfun(@(x) x(1), p_fit_AC{fIndex});
    vPFC = cellfun(@(x) x(1), p_fit_PFC{fIndex});

    % topo
    ax1(fIndex) = mu.subplot(2, length(foi), fIndex, "shape", "square-min");
    mu_topoplotArray(vAC, topoSizeAC, "contourOpt", "off");
    colormap(ax1(fIndex), flipud(slanCM('RdYlBu')));
    
    ax2(fIndex) = mu.subplot(2, length(foi), length(foi) + fIndex, "shape", "square-min");
    mu_topoplotArray(vPFC, topoSizePFC, "contourOpt", "off");
    colormap(ax2(fIndex), flipud(slanCM('RdYlBu')));

    set(ax1(fIndex), "LineWidth", 1.5);
    set(ax2(fIndex), "LineWidth", 1.5);

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    res_pw_fBand{fIndex, 1} = [{cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} > 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} > 0, :)}; ...
                               {cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} < 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} < 0, :)}; ...
                               {cwtresAC(~fdr_bh(pAC{fIndex}, alphaVal, 'pdep'), :)}; ...
                               {cwtresPFC(~fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'), :)}];
    
end
% mu.scaleAxes(ax0, "y");
cRange = mu.scaleAxes([ax1, ax2], "c", "on", "symOpt", "max", "ignoreInvisible", true);

%% 
vAC = cellfun(@(x) x(1), p_fit_AC{1});
vPFC = cellfun(@(x) x(1), p_fit_PFC{1});

figure;
mu.subplot(1, 2, 1, [0.6, 0.6], "shape", "square-min", "alignment", "right-center");
mu_topoplotArray(vAC, topoSizeAC, "contourOpt", "off");
set(gca, "LineWidth", 1.5);

mu.subplot(1, 2, 2, [0.6, 0.6], "shape", "square-min", "alignment", "left-center");
mu_topoplotArray(vPFC, topoSizePFC, "contourOpt", "off");
set(gca, "LineWidth", 1.5);

mu.scaleAxes("c", "symOpt", "max");
colormap(flipud(slanCM('RdYlBu')));
mu.colorbar("Interval", 0.1, "ShowLimOnly", true);
mu.setAxes(gcf, "FontSize", 8);

mu.exportFigure2PDF(gcf, ['..\Docs\Figures\pdf\single\SFigure 2F-', MONKEY, ' 500.pdf'], 60, 30);
