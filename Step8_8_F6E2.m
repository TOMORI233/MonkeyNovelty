ccc;

%% 
% CC
MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\CC\7-10Freq Passive\*\PE Data_*.mat");
exampleChAC = 15;
exampleChPFC = 24;
posIndex = [1, 2];
MONKEY = 'CC';

%% 
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

BEHAVIORPATHs = cellfun(@(x) fullfile(fileparts(strrep(x, '\pre (re-referenced)\', '\pre (granger)\')), 'Behavior.mat'), MATPATHs, "UniformOutput", false);
BEHAVIORPATHs = unique(BEHAVIORPATHs);

SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));
cellfun(@mkdir, SAVEPATHs);

%%
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 350];

colors = cellfun(@(x) x / 255, {[128 128 128], [0 0 0], [40 90 169], [255 128 0], [255 0 0]}, "UniformOutput", false);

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

    % raw wave stat
    if exist(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "file")
        load(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    else
        cfg = [];
        cfg.minnbchan = 1;
        stat = CBPT(cfg, trialsECOG_group{:});
        save(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    end
    
end

%% 
statAC = load(fullfile(SAVEPATHs{1}, 'PE stat_AC.mat')).stat;
statPFC = load(fullfile(SAVEPATHs{1}, 'PE stat_PFC.mat')).stat;

figure;
% AC
maskAC = statAC.mask;
fAC = statAC.stat .* maskAC;
temp = mu.rowfun(@(x) find(x > 0, 1), fAC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxAC, chIdxAC] = sort(temp, "ascend");
clearvars ax
axSig(1) = mu.subplot(1, 2, 1, "margins", [0, 0.05, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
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
mu.subplot(2, 2, 1, 0.5, "shape", "square-min", "alignment", "left-top", "margins", [0, 0, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
fmaxAC = max(statAC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskAC = t(temp) < windowStat(2);
ax1 = mu_topoplotArray(fmaxAC, [8, 8], "contourOpt", "on", "contourVal", fMaskAC, "marker", "x");
mu.colorbar(ax1);
layAx1 = plotLayout(ax1, posIndex(1));

% PFC
maskPFC = statPFC.mask;
fPFC = statPFC.stat .* maskPFC;
temp = mu.rowfun(@(x) find(x > 0, 1), fPFC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxPFC, chIdxPFC] = sort(temp, "ascend");
axSig(2) = mu.subplot(1, 2, 2, "margins", [0, 0.05, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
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
cb = mu.colorbar;
cb.Label.String = '\bf{{\it{F}}-value}';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 12;
cb.Label.Rotation = -90;
cRange = mu.scaleAxes(axSig, "c", "on", [0, inf]);
mu.subplot(2, 2, 2, 0.5, "shape", "square-min", "alignment", "left-top", "margins", [0, 0, 0, 0], "paddings", [0.05, 0.05, 0.08, 0.05]);
fmaxPFC = max(statPFC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskPFC = t(temp) < windowStat(2);
ax2 = mu_topoplotArray(fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", fMaskPFC, "marker", "x");
cRangeTopo = mu.scaleAxes([ax1, ax2], "c", "on", "ignoreInvisible", false);
mu.colorbar;
layAx2 = plotLayout(gca, posIndex(2));

% arrayfun(@(x) colormap(x, 'jet'), [axSig, ax1, ax2]);

cm = colormap(slanCM('YlOrRd'));
arrayfun(@(x) colormap(x, cm), [ax1, ax2]);
cm(1, :, :) = [1, 1, 1];
arrayfun(@(x) colormap(x, cm), axSig);

save(['PE ', MONKEY, 'passive.mat'], "fmaxAC", "fmaxPFC", "fMaskAC", "fMaskPFC");
