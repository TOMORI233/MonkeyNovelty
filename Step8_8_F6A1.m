ccc;

%% Settings
% XX
MONKEY = 'XX';
exampleChPFC = 47; % positive, Figure 6A

%% Paths
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

fRange = [0, 70]; % Hz
T = 10e3; % ms

%% Load
load(RAWPATHsPFC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs = unique([trialAll.stdNum])';
window = [0, max(nSTDs) * ISI];
t = window(1):1 / fs * 1000:window(2);

dataRawPFC = cellfun(@load, RAWPATHsPFC);

trialAll = cat(1, dataRawPFC.trialAll);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);

%% TFR computation
% PFC
temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanPFC = mu.calchMean(temp, "tail");
chErrPFC = mu.calchFunc(@mu.se, temp, "tail");
[cwtresPFC0, f, ~] = mu.cwt(chMeanPFC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresPFC0 = squeeze(cwtresPFC0);

%% Plot
% PFC - pos
Fig = mu_plotTFR(cwtresPFC0, f, window, "Channels", exampleChPFC, "GridSize", [1, 1]);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 1, "color", "w", "style", "-"));
mu.addLines(struct("Y", 1000/ISI, "width", 1, "color", [1 1 1], "style", "-"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
mu.colorbar;
clim([0, 0.07]);
xticks(0:2*ISI:max(nSTDs)*ISI);
temp = compose('%g', (0:2*ISI:max(nSTDs)*ISI) / 1e3);
xticklabels(temp);
yticks(2.^(-1:2:5));
title('');
set(gca, "YMinorTick", "off");
mu.setAxes(gca, "default", "FontWeight", "normal");
close(Fig);
ax = mu.subplot(1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(t, chMeanPFC(exampleChPFC, :), chErrPFC(exampleChPFC, :), "Color", [0, 0, 0]);
plot(t, chMeanPFC(exampleChPFC, :), "Color", [0, 0, 0], "LineWidth", 0.75);
ylim([-.3, .3]);
yticks([-.3, 0, .3]);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 0.5, "color", [0, 0, 0]));
mu.setAxes(ax, "default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6A-1.pdf', 100, 80);
