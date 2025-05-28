ccc;
% clear; clc;

% CC
MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\CC\7-10Freq Passive\*\PE Data_*.mat");
exampleChAC = 15;
exampleChPFC = 24;
posIndex = [1, 2];
MONKEY = 'CC';

% XX
% MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\XX\7-10Freq Passive\*\PE Data_*.mat");
% exampleChAC = 38;
% exampleChPFC = 47;
% posIndex = [3, 4];
% MONKEY = 'XX';

%% 
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

BEHAVIORPATHs = cellfun(@(x) fullfile(fileparts(strrep(x, '\pre (re-referenced)\', '\pre (granger)\')), 'Behavior.mat'), MATPATHs, "UniformOutput", false);
BEHAVIORPATHs = unique(BEHAVIORPATHs);

SAVEPATHs = cellfun(@(x) getRootDirPath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));
cellfun(@mkdir, SAVEPATHs);

%%
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 400];
step = 50;
binSize = 100;
edges = windowStat(1) + binSize / 2:step:windowStat(2) - binSize / 2;

tuningFcn = @mean;

colors = cellfun(@(x) x / 255, {[200 200 200], [0 0 0], [0 0 255], [255 128 0], [255 0 0]}, "UniformOutput", false);

%% Behavior
bdata = cellfun(@load, BEHAVIORPATHs, "ErrorHandler", @mErrorFcn);
if isstruct(bdata)
    dRatio = bdata(1).dRatio;
    ratio = cat(2, bdata.ratio);
    RT = cat(2, bdata.RT);
    RT = rowFcn(@(x) cat(1, x{:}), RT, "UniformOutput", false);
    
    figure;
    mSubplot(2, 2, 1);
    plot(1:length(dRatio), ratio, "r.-", "LineWidth", 2, "MarkerSize", 15);
    xticks(1:length(dRatio));
    xticklabels(num2str(dRatio'));
    xlabel("f_{DEV}/f_{STD}");
    ylabel("Ratio of deviant frequency detection");
    for dIndex = 2:length(dRatio)
        mSubplot(length(dRatio) - 1, 2, 2 * (dIndex - 1), "margin_bottom", 0.35);
        rasterData.X = num2cell(RT{dIndex - 1});
        mRaster(rasterData, 30);
        xlim([0, 600]);
        xlabel("RT (ms)");
        yticklabels('');
        addLines2Axes(gca, struct("X", mean(RT{dIndex - 1}), ...
            "color", "r", "style", "-", "width", 2));
        title(['f_{DEV}/f_{STD}=', num2str(dRatio(dIndex)), ' | mean at ', num2str(mean(RT{dIndex - 1})), ' ms']);
    
        yyaxis(gca, "right")
        histogram(RT{dIndex - 1}, "BinWidth", 25, "FaceColor", "b", "FaceAlpha", 0.1);
    end
end

%%
for aIndex = 1:length(AREAs)
    data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREAs{aIndex}, '.mat'])));
    window = data(1).windowPE;
    fs = data(1).fs;
    dRatio = data(1).dRatio;
    dRatioAll = cat(2, data.dRatioAll);
    trialsECOG = cat(1, data.trialsECOG);
    channels = 1:size(trialsECOG{1}, 1);
    t = linspace(window(1), window(2), size(trialsECOG{1}, 2));

    % raw wave - all channels
    clearvars chData
    for dIndex = 1:length(dRatio)
        trialsECOG_group{dIndex, 1} = trialsECOG(dRatioAll == dRatio(dIndex));
        chData(dIndex, 1).chMean = calchMean(trialsECOG_group{dIndex});
        chData(dIndex).chErr = calchErr(trialsECOG_group{dIndex});
        chData(dIndex).color = colors{dIndex};
        chData(dIndex).legend = num2str(dRatio(dIndex));
    end

    % plotRawWaveMulti(chData, window);
    % scaleAxes("x", [0, 800]);
    % scaleAxes("y", "on", "symOpt", "max");

    % raw wave - example channel
    exampleCh = eval(['exampleCh', AREAs{aIndex}]);
    chDataTemp = chData;
    chDataTemp = addfield(chDataTemp, "chMean", arrayfun(@(x) x.chMean(exampleCh, :), chData, "UniformOutput", false));
    chDataTemp = addfield(chDataTemp, "chErr", arrayfun(@(x) x.chErr(exampleCh, :), chData, "UniformOutput", false));
    plotRawWaveMulti(chDataTemp, window);
    scaleAxes("x", [0, 800]);
    scaleAxes("y", "on");

    % raw wave stat
    if exist(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "file")
        load(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    else
        cfg = [];
        cfg.minnbchan = 1;
        stat = CBPT(cfg, trialsECOG_group{:});
        save(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    end
    addBars2Axes(t(stat.mask(exampleCh, :)), "y");

    res_chMean{aIndex, 1} = [t(:), cat(1, chDataTemp.chMean)'];
    res_chMeanStat{aIndex, 1} = [t(stat.mask(exampleCh, :))', ones(sum(stat.mask(exampleCh, :)), 1)];

    % % tuning
    % RM = cell(length(dRatio) - 1, 1);
    % 
    % % subtract by mean of control
    % chMeanControl = calchMean(trialsECOG_group{1});
    % trialsECOG_group = cellfun(@(x) cellfun(@(y) y - chMeanControl, x, "UniformOutput", false), trialsECOG_group(2:end), "UniformOutput", false);
    % 
    % for dIndex = 1:length(dRatio) - 1
    %     temp = arrayfun(@(x) cutData(trialsECOG_group{dIndex}, window, [x - binSize / 2, x + binSize / 2]), edges(:), "UniformOutput", false);
    %     temp = cellfun(@(x1) cellfun(@(x2) mean(x2, 2), x1, "UniformOutput", false), temp, "UniformOutput", false);
    %     temp = cellfun(@(x) cat(2, x{:})', temp, "UniformOutput", false);
    %     temp = cat(3, temp{:}); % ntrial_nch_nbin
    %     RM{dIndex} = temp;
    % end
    % 
    % % tuning example
    % plts = autoPlotSize(length(edges));
    % figure;
    % for tIndex = 1:length(edges)
    %     mSubplot(plts(1), plts(2), tIndex, "margins", [0.1, 0.1, 0.15, 0.15]);
    %     temp = cellfun(@(x) squeeze(x(:, exampleCh, tIndex)), RM, "UniformOutput", false);
    %     Y = cellfun(@(x) squeeze(mean(x(:, exampleCh, tIndex), 1)), RM);
    %     E = cellfun(@(x) squeeze(SE(x(:, exampleCh, tIndex), 1)), RM);
    %     errorbar(1:length(dRatio) - 1, Y, E, "Color", "k", "LineWidth", 2);
    %     xticks(1:length(dRatio) - 1);
    %     xticklabels(num2str(dRatio(2:end)'));
    %     ylabel("RM");
    %     G = rowFcn(@(x, y) y * ones(numel(x{1}), 1), temp, (1:length(temp))', "UniformOutput", false);
    %     pKW = kruskalwallis(cat(1, temp{:}), cat(1, G{:}), "off");
    %     [rho, pCORR] = corr(cat(1, temp{:}), cat(1, G{:}), "tail", "both", "type", "Spearman");
    %     title(['[', num2str(edges(tIndex) - binSize / 2), ' ', num2str(edges(tIndex) + binSize / 2), '] | p_{kruskal-wallis}=', num2str(pKW), ...
    %           ' | p_{corr}=', num2str(pCORR)]);
    % end
    % 
    % % tuning stat
    % [pKW, rho, pCORR] = deal(nan(length(channels), length(edges)));
    % 
    % figure;
    % clearvars ax
    % plts = autoPlotSize(length(edges));
    % for tIndex = 1:length(edges)
    %     ax(tIndex) = mSubplot(plts(1), plts(2), tIndex, 0.8, "shape", "square-min");
    %     for cIndex = 1:length(channels)
    %         temp = cellfun(@(x) x(:, cIndex, tIndex), RM, "UniformOutput", false);
    %         Y = cat(1, temp{:});
    %         G = rowFcn(@(x, y) y * ones(numel(x{1}), 1), temp, (1:length(temp))', "UniformOutput", false);
    %         G = cat(1, G{:});
    %         pKW(cIndex, tIndex) = kruskalwallis(Y, G, "off");
    %         [rho(cIndex, tIndex), pCORR(cIndex, tIndex)] = corr(Y, G, "tail", "both", "type", "Spearman");
    %     end
    %     plotTopo(rho(:, tIndex), [8, 8], "contourOpt", "on", "contourVal", pKW(:, tIndex) < alphaVal & pCORR(:, tIndex) < alphaVal);
    %     cb = mColorbar;
    %     cb.Label.String = 'Spearman''s \rho';
    %     cb.Label.FontSize = 12;
    %     cb.Label.Rotation = -90;
    %     title(['[', num2str(edges(tIndex) - binSize / 2), ' ', num2str(edges(tIndex) + binSize / 2), ']']);
    %     plotLayout(gca, posIndex(aIndex));
    % end
    % scaleAxes(ax, "c", "on", "symOpt", "max", "ignoreInvisible", false);
end

%% 
statAC = load(fullfile(SAVEPATHs{1}, 'PE stat_AC.mat')).stat;
statPFC = load(fullfile(SAVEPATHs{1}, 'PE stat_PFC.mat')).stat;

figure;
% AC
maskAC = statAC.mask;
fAC = statAC.stat .* maskAC;
temp = rowFcn(@(x) find(x > 0, 1), fAC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxAC, chIdxAC] = sort(temp, "ascend");
clearvars ax
axSig(1) = mSubplot(1, 2, 1, "margins", [0, 0.05, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
imagesc("XData", t, "YData", channels, "CData", fAC(chIdxAC, :));
hold on;
plot(t(sigTimeIdxAC), channels, "Color", "k", "LineWidth", 2);
set(gca, "XLimitMethod", "tight");
set(gca, "YLimitMethod", "tight");
xlim([0, 800]);
yticks(channels);
yticklabels(num2str(channels(chIdxAC)'));
title('Comparison among frequency ratios (masked) | AC');
ylabel('Ranked channels');
xlabel('Time from deviant sound onset (ms)');
mSubplot(2, 2, 1, 0.5, "shape", "square-min", "alignment", "top-left", "margins", [0, 0, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
fmaxAC = max(statAC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskAC = t(temp) < windowStat(2);
ax1 = plotTopo(fmaxAC, [8, 8], "contourOpt", "on", "contourVal", fMaskAC, "marker", "x");
mColorbar;
layAx1 = plotLayout(gca, posIndex(1));

% PFC
maskPFC = statPFC.mask;
fPFC = statPFC.stat .* maskPFC;
temp = rowFcn(@(x) find(x > 0, 1), fPFC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxPFC, chIdxPFC] = sort(temp, "ascend");
axSig(2) = mSubplot(1, 2, 2, "margins", [0, 0.05, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
imagesc("XData", t, "YData", channels, "CData", fPFC(chIdxPFC, :));
hold on;
plot(t(sigTimeIdxPFC), channels, "Color", "k", "LineWidth", 2);
set(gca, "XLimitMethod", "tight");
set(gca, "YLimitMethod", "tight");
xlim([0, 800]);
yticks(channels);
yticklabels(num2str(channels(chIdxPFC)'));
title('PFC');
xlabel('Time from deviant sound onset (ms)');
cb = mColorbar;
cb.Label.String = '\bf{{\it{F}}-value}';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 12;
cb.Label.Rotation = -90;
cRange = scaleAxes(axSig, "c", "off", [0, inf]);
mSubplot(2, 2, 2, 0.5, "shape", "square-min", "alignment", "top-left", "margins", [0, 0, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
fmaxPFC = max(statPFC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskPFC = t(temp) < windowStat(2);
ax2 = plotTopo(fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", fMaskPFC, "marker", "x");
cRangeTopo = scaleAxes([ax1, ax2], "c", "off", [0, inf], "ignoreInvisible", false);
mColorbar;
layAx2 = plotLayout(gca, posIndex(2));

% arrayfun(@(x) colormap(x, 'jet'), [axSig, ax1, ax2]);

cm = colormap(slanCM('YlOrRd'));
arrayfun(@(x) colormap(x, cm), [ax1, ax2]);
cm(1, :, :) = [1, 1, 1];
arrayfun(@(x) colormap(x, cm), axSig);

save(['PE ', MONKEY, ' passive.mat'], "fmaxAC", "fmaxPFC", "fMaskAC", "fMaskPFC");

hideAxesExceptBox(axSig);

mExportgraphics(axSig(1), ['..\Figures\granger final output\', MONKEY, '\PE F-value AC passive.jpg'], 'Resolution', 600);
mExportgraphics(axSig(2), ['..\Figures\granger final output\', MONKEY, '\PE F-value PFC passive.jpg'], 'Resolution', 600);
mExportgraphics([ax1, layAx1], ['..\Figures\granger final output\', MONKEY, '\PE F-value topo AC passive.jpg'], 'Resolution', 900);
mExportgraphics([ax2, layAx2], ['..\Figures\granger final output\', MONKEY, '\PE F-value topo PFC passive.jpg'], 'Resolution', 900);
exportcolorbar(cRangeTopo, ['..\Figures\granger final output\', MONKEY, '\PE F-value topo colorbar passive.jpg'], cm);
exportcolorbar(cRange, ['..\Figures\granger final output\', MONKEY, '\PE F-value colorbar passive.jpg'], cm);

%% Sig time hist
figure;
mSubplot(1,1,1);
X = [t(sigTimeIdxAC); t(sigTimeIdxPFC)];
mHistogram(X, "BinWidth", 25, "FaceColor", {'r', 'b'}, "DisplayName", {'AC', 'PFC'});
xlim([0, 500]);
[~, p] = ttest2(X(1, X(1, :) < windowStat(2)), X(2, X(2, :) < windowStat(2)));
X';

%% F value hist
figure;
tIdx = t >= windowStat(1) & t <= windowStat(2);
X = [max(fAC(:, tIdx), [], 2)'; max(fPFC(:, tIdx), [], 2)'];
X = rowFcn(@(x) x(x > 0)', X, "UniformOutput", false);
mHistogram(X, "FaceColor", {'r', 'b'}, "DisplayName", {'AC', 'PFC'});
% [~, p] = ttest2(X{1}, X{2});

G = [ones(numel(X{1}), 1); 2 * ones(numel(X{2}), 1)];
p = kruskalwallis([X{1}; X{2}], G);
