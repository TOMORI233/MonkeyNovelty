ccc;

%% Paths
RAWPATHsAC = dir("..\MAT Data\pre (re-referenced)\single\CC\7-10Freq Active\**\Prediction Data_AC.mat");
RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = dir("..\MAT Data\pre (re-referenced)\single\CC\7-10Freq Active\**\Prediction Data_PFC.mat");
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

CWTPATHsAC = dir("..\MAT Data\cwt result abs\Prediction\CC\*\cwtres_AC-CH*.mat");
CWTPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHsAC, "UniformOutput", false);
CWTPATHsPFC = dir("..\MAT Data\cwt result abs\Prediction\CC\*\cwtres_PFC-CH*.mat");
CWTPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHsPFC, "UniformOutput", false);

SAVEROOTPATH = getAbsPath("..\MAT Data\cwt result abs\Prediction\CC\");

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

exampleChAC = 3;
exampleChPFC = 42;

fRange = [0, 100]; % Hz
T = 10e3; % ms

ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:64)'));

%% Load
load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs = unique([trialAll.stdNum])';
t0 = windowP(1):1/fs*1000:windowP(2);

dataRawAC = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
channelsAC = 1:size(trialsECOG_AC{1}, 1);
channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

[~, temp] = cellfun(@(x) mu.getlastpath(x, 2), CWTPATHsAC, "UniformOutput", false);
stdNums = cellfun(@(x) str2double(x{end}), temp);

%% Example channel - TFR of trial
% AC
figure("Color", "w");
clearvars mAxes
for index = 1:length(nSTDs)
    trialsECOG_temp = trialsECOG_AC([trialAll.stdNum] == nSTDs(index));
    
    chMean = calchMean(trialsECOG_temp);
    chErr = calchStd(trialsECOG_temp);
    tIdx = t0 >= 0 & t0 <= ISI * nSTDs(index);
    chMean = chMean(exampleChAC, tIdx);
    chErr = chErr(exampleChAC, tIdx);
    tTemp = t0(tIdx);

    mAxes(index, 1) = mu.subplot(length(nSTDs), 2, 2 * index - 1);
    hold on;
    y1 = chMean + chErr;
    y2 = chMean - chErr;
    fill([tTemp(:)', fliplr(tTemp(:)')], [y1(:)', fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
    plot(tTemp, chMean, "Color", "r", "LineWidth", 2);
    if index < length(nSTDs)
        xticklabels('');
    end

    temp = CWTPATHsAC(contains(CWTPATHsAC, ['\', num2str(nSTDs(index)), '\cwtres_AC-CH', ord(exampleChAC, :)]));
    load(temp{1}, "cwtres", "f", "t");
    cwtres = squeeze(mean(cwtres, 1));
    mAxes(index, 2) = mu.subplot(length(nSTDs), 2, 2 * index);
    imagesc("XData", t, "YData", f, "CData", cwtres);
    set(gca, "YScale", "log");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
    if index < length(nSTDs)
        xticklabels('');
    end

end
temp1 = get(mAxes(1, 2), "Position");
temp2 = get(mAxes(end, end), "Position");
cb = colorbar("Location", "west");
cb.Position = [temp1(1) + temp1(3) + 0.01, temp2(2), 0.01, temp1(2) - temp2(2) + temp1(4)];
cb.Label.String = 'Power';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.VerticalAlignment = 'bottom';
cb.Label.Rotation = -90;
colormap('jet');
scaleAxes(mAxes, "x", [0, ISI * max(nSTDs)]);
scaleAxes(mAxes(:, 1), "y", "on", "symOpt", "max");
scaleAxes(mAxes(:, 2), "c", "off");
mu.addLines(mAxes(:, 1), struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 2, "color", "k"));
mu.addLines(mAxes(:, 2), struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 2, "color", "w"));

% PFC
figure("Color", "w");
clearvars mAxes
for index = 1:length(nSTDs)
    trialsECOG_temp = trialsECOG_PFC([trialAll.stdNum] == nSTDs(index));
    
    chMean = calchMean(trialsECOG_temp);
    chErr = calchStd(trialsECOG_temp);
    tIdx = t0 >= 0 & t0 <= ISI * nSTDs(index);
    chMean = chMean(exampleChPFC, tIdx);
    chErr = chErr(exampleChPFC, tIdx);
    tTemp = t0(tIdx);

    mAxes(index, 1) = mu.subplot(length(nSTDs), 2, 2 * index - 1);
    hold on;
    y1 = chMean + chErr;
    y2 = chMean - chErr;
    fill([tTemp(:)', fliplr(tTemp(:)')], [y1(:)', fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
    plot(tTemp, chMean, "Color", "r", "LineWidth", 2);
    if index < length(nSTDs)
        xticklabels('');
    end

    temp = CWTPATHsPFC(contains(CWTPATHsPFC, ['\', num2str(nSTDs(index)), '\cwtres_PFC-CH', ord(exampleChPFC, :)]));
    load(temp{1}, "cwtres", "f", "t");
    cwtres = squeeze(mean(cwtres, 1));
    mAxes(index, 2) = mu.subplot(length(nSTDs), 2, 2 * index);
    imagesc("XData", t, "YData", f, "CData", cwtres);
    set(gca, "YScale", "log");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
    if index < length(nSTDs)
        xticklabels('');
    end

end
temp1 = get(mAxes(1, 2), "Position");
temp2 = get(mAxes(end, end), "Position");
cb = colorbar("Location", "west");
cb.Position = [temp1(1) + temp1(3) + 0.01, temp2(2), 0.01, temp1(2) - temp2(2) + temp1(4)];
cb.Label.String = 'Power';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.VerticalAlignment = 'bottom';
cb.Label.Rotation = -90;
colormap('jet');
scaleAxes(mAxes, "x", [0, ISI * max(nSTDs)]);
scaleAxes(mAxes(:, 1), "y", "on", "symOpt", "max");
scaleAxes(mAxes(:, 2), "c", "off");
mu.addLines(mAxes(:, 1), struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 2, "color", "k"));
mu.addLines(mAxes(:, 2), struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 2, "color", "w"));

%% figure plot
% AC
trialsECOG_temp = trialsECOG_AC([trialAll.stdNum] == nSTDs(end));
chMean = calchMean(trialsECOG_temp);
chErr = calchStd(trialsECOG_temp);
tIdx = t0 >= 0 & t0 <= ISI * nSTDs(end);
chMean = chMean(exampleChAC, tIdx);
chErr = chErr(exampleChAC, tIdx);
tTemp = t0(tIdx);
figure;
temp = CWTPATHsAC(contains(CWTPATHsAC, ['\', num2str(nSTDs(end)), '\cwtres_AC-CH', ord(exampleChAC, :)]));
load(temp{1}, "cwtres", "f", "t");
cwtres = squeeze(mean(cwtres, 1));
ax = mu.subplot(1, 1, 1);
imagesc("XData", t, "YData", f, "CData", cwtres);
set(gca, "YScale", "log");
set(gca, "YLimitMethod", "tight");
yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
mu.addLines(gca, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
colormap('jet');
cRange = get(ax, "CLim");
[tTemp(:), chMean(:)];
set(ax, "Visible", "off");
exportgraphics(ax, '..\Figures\granger final output\CC\Prediction example TFR AC.jpg', 'Resolution', 600);
exportcolorbar(cRange, '..\Figures\granger final output\CC\Prediction example TFR AC colorbar.jpg');

% PFC
trialsECOG_temp = trialsECOG_PFC([trialAll.stdNum] == nSTDs(end));
chMean = calchMean(trialsECOG_temp);
chErr = calchStd(trialsECOG_temp);
tIdx = t0 >= 0 & t0 <= ISI * nSTDs(end);
chMean = chMean(exampleChPFC, tIdx);
chErr = chErr(exampleChPFC, tIdx);
tTemp = t0(tIdx);
figure;
temp = CWTPATHsPFC(contains(CWTPATHsPFC, ['\', num2str(nSTDs(end)), '\cwtres_PFC-CH', ord(exampleChPFC, :)]));
load(temp{1}, "cwtres", "f", "t");
cwtres = squeeze(mean(cwtres, 1));
ax = mu.subplot(1, 1, 1);
imagesc("XData", t, "YData", f, "CData", cwtres);
set(gca, "YScale", "log");
set(gca, "YLimitMethod", "tight");
yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
mu.addLines(gca, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 3, "color", "w"));
colormap('jet');
cRange = get(ax, "CLim");
[tTemp(:), chMean(:)];
set(ax, "Visible", "off");
exportgraphics(ax, '..\Figures\granger final output\CC\Prediction example TFR PFC.jpg', 'Resolution', 600);
exportcolorbar(cRange, '..\Figures\granger final output\CC\Prediction example TFR PFC colorbar.jpg');

%% Prediction tuning
foi = 1000 / ISI + [-0.3, 0.3];

orders = 1:max(nSTDs);
fIdx = arrayfun(@(x) dsearchn(f, x), foi);
fIdx = fIdx(2):fIdx(1);

if exist(fullfile("..\MAT Data\stat\population\CC\7-10Freq Active", "Prediction tuning.mat"), "file")
    load(fullfile("..\MAT Data\stat\population\CC\7-10Freq Active", "Prediction tuning.mat"));
else
    dataCwtAC = cellfun(@load, CWTPATHsAC);
    dataCwtPFC = cellfun(@load, CWTPATHsPFC);

    for index = 1:length(nSTDs)
        idx = find(stdNums == nSTDs(index));
        t = dataCwtAC(idx(1)).t;
        f = dataCwtAC(idx(1)).f;
        coi = dataCwtAC(idx(1)).coi;
    
        temp = arrayfun(@(x) squeeze(mean(x.cwtres, 1)), dataCwtAC(idx), "UniformOutput", false);
        temp = cat(3, temp{:});
        temp = permute(temp, [3, 1, 2]);
        plotTFA(temp, f, coi, [min(t), max(t)]);
        mu.addLines(struct("X", num2cell(ISI * orders(1:nSTDs(index))'), "color", "w"));
        mu.print(gcf, ['..\Figures\granger final output\CC\Prediction TFR AC nstd-', num2str(nSTDs(index)), '.jpg'], '-djpeg', '-r600');
    
        temp = arrayfun(@(x) squeeze(mean(x.cwtres, 1)), dataCwtPFC(idx), "UniformOutput", false);
        temp = cat(3, temp{:});
        temp = permute(temp, [3, 1, 2]);
        plotTFA(temp, f, coi, [min(t), max(t)]);
        mu.addLines(struct("X", num2cell(ISI * orders(1:nSTDs(index))'), "color", "w"));
        mu.print(gcf, ['..\Figures\granger final output\CC\Prediction TFR PFC nstd-', num2str(nSTDs(index)), '.jpg'], '-djpeg', '-r600');
    end

    % AC
    [tuningAC, tuningMeanAC, tuningErrAC] = deal(cell(length(orders) - 1, 1));
    for index = 1:length(orders) - 1
        temp = dataCwtAC(stdNums >= orders(index) + 1);
        temp = arrayfun(@(x) x.cwtres(:, fIdx, x.t >= ISI * (orders(index) - 1) & x.t <= ISI * orders(index)), temp, "UniformOutput", false);
        temp = reshape(temp, 64, []);
        temp = cellfun(@(x) squeeze(mean(x, [2, 3])), temp, "UniformOutput", false);
        temp = mu.rowfun(@(x) cat(1, x{:}), temp, "UniformOutput", false);
        temp = cat(2, temp{:})'; % chan_trial
        tuningAC{index} = temp;
        tuningMeanAC{index} = mean(temp, 2);
        tuningErrAC{index} = SE(temp, 2);
    end
    
    % PFC
    [tuningPFC, tuningMeanPFC, tuningErrPFC] = deal(cell(length(orders) - 1, 1));
    for index = 1:length(orders) - 1
        temp = dataCwtPFC(stdNums >= orders(index) + 1);
        temp = arrayfun(@(x) x.cwtres(:, fIdx, x.t >= ISI * (orders(index) - 1) & x.t <= ISI * orders(index)), temp, "UniformOutput", false);
        temp = reshape(temp, 64, []);
        temp = cellfun(@(x) squeeze(mean(x, [2, 3])), temp, "UniformOutput", false);
        temp = mu.rowfun(@(x) cat(1, x{:}), temp, "UniformOutput", false);
        temp = cat(2, temp{:})'; % chan_trial
        tuningPFC{index} = temp;
        tuningMeanPFC{index} = mean(temp, 2);
        tuningErrPFC{index} = SE(temp, 2);
    end

    save(fullfile("..\MAT Data\stat\population\CC\7-10Freq Active", "Prediction tuning.mat"), ...
         "tuningAC", "tuningPFC", "tuningMeanAC", "tuningMeanPFC", "tuningErrAC", "tuningErrPFC", "foi");
end

% plot
figure;
mu.subplot(1, 2, 1, "shape", "square-min");
Y = cat(2, tuningMeanAC{:});
E = cat(2, tuningErrAC{:});
errorbar(orders(1:end - 1), Y(channelsAC ~= exampleChAC, :), E(channelsAC ~= exampleChAC, :), "Color", "k", "LineWidth", 1);
hold on;
errorbar(orders(1:end - 1), Y(channelsAC == exampleChAC, :), E(channelsAC == exampleChAC, :), "Color", "r", "LineWidth", 2);
xlim([0.5, orders(end - 1) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title('AC');
[Y(channelsAC == exampleChAC, :)', E(channelsAC == exampleChAC, :)']

mu.subplot(1, 2, 2, "shape", "square-min");
Y = cat(2, tuningMeanPFC{:});
E = cat(2, tuningErrPFC{:});
errorbar(orders(1:end - 1), Y(channelsPFC ~= exampleChPFC, :), E(channelsPFC ~= exampleChPFC, :), "Color", "k", "LineWidth", 1);
hold on;
errorbar(orders(1:end - 1), Y(channelsPFC == exampleChPFC, :), E(channelsPFC == exampleChPFC, :), "Color", "r", "LineWidth", 2);
xlim([0.5, orders(end - 1) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title('PFC');
[Y(channelsPFC == exampleChPFC, :)', E(channelsPFC == exampleChPFC, :)']

%% 
idx = 3:6;
G = mu.rowfun(@(x, y) y * ones(size(x{1}, 2), 1), tuningAC(idx), orders(idx)', "UniformOutput", false);
G = cat(1, G{:});
Y = cat(2, tuningAC{idx});
[rhoAC, pAC] = mu.rowfun(@(x) corr(x', G, "type", "Pearson", "tail", "both"), Y);
[~, ~, pAC] = fdr_bh(pAC, alphaVal, 'pdep');

G = mu.rowfun(@(x, y) y * ones(size(x{1}, 2), 1), tuningPFC(idx), orders(idx)', "UniformOutput", false);
G = cat(1, G{:});
Y = cat(2, tuningPFC{idx});
[rhoPFC, pPFC] = mu.rowfun(@(x) corr(x', G, "type", "Pearson", "tail", "both"), Y);
[~, ~, pPFC] = fdr_bh(pPFC, alphaVal, 'pdep');

figure;
ax1 = mu.subplot(1, 2, 1, 0.8, "shape", "square-min");
plotTopo(ax1, rhoAC, [8, 8], "contourOpt", "on", "contourVal", pAC < alphaVal, "contourTh", 0.4);

ax2 = mu.subplot(1, 2, 2, 0.8, "shape", "square-min");
plotTopo(ax2, rhoPFC, [8, 8], "contourOpt", "on", "contourVal", pPFC < alphaVal);
% cb = mColorbar;
% cb.Label.String = '\rho';
% cb.Label.FontSize = 12;
% cb.Label.FontWeight = 'bold';
% cb.Label.Rotation = -90;
% cb.Label.VerticalAlignment = 'bottom';
cRange = scaleAxes([ax1, ax2], "c", "on", "symOpt", "max", "ignoreInvisible", false);

layAx1 = plotLayout(ax1, 1);
layAx2 = plotLayout(ax2, 2);

mExportgraphics([ax1, layAx1], '..\Figures\granger final output\CC\Prediction tuning topo AC.jpg', 'Resolution', 600);
mExportgraphics([ax2, layAx2], '..\Figures\granger final output\CC\Prediction tuning topo PFC.jpg', 'Resolution', 600);
exportcolorbar(cRange, '..\Figures\granger final output\CC\Prediction tuning topo colorbar.jpg');
