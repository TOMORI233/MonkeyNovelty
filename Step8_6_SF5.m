ccc;

MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\**\7-10Freq Active\*\PE Data_*.mat");

%%
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));

%%
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 350];

colors = cellfun(@(x) x / 255, {[128 128 128], [0 0 0], [40 90 169], [255 128 0], [255 0 0]}, "UniformOutput", false);

data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREAs{1}, '.mat'])));
window = data(1).windowPE;
fs = data(1).fs;
trialsECOG = cat(1, data.trialsECOG);
channels = 1:size(trialsECOG{1}, 1);
t = linspace(window(1), window(2), size(trialsECOG{1}, 2));

%%
figure;
for mIndex = 1:numel(SAVEPATHs)
    clearvars ax
    
    statAC = load(fullfile(SAVEPATHs{mIndex}, 'PE stat_AC.mat')).stat;
    statPFC = load(fullfile(SAVEPATHs{mIndex}, 'PE stat_PFC.mat')).stat;

    % AC - F-value
    maskAC = statAC.mask;
    fAC = statAC.stat .* maskAC;
    temp = mu.rowfun(@(x) find(x > 0, 1), fAC, "UniformOutput", false);
    temp(cellfun(@isempty, temp)) = {1000};
    temp = cat(1, temp{:});
    [sigTimeIdxAC, chIdxAC] = sort(temp, "ascend");
    ax1(1) = mu.subplot(2, 2, mIndex, [0.5, 1], "alignment", "right-bottom");
    hold on;
    imagesc("XData", t, "YData", channels, "CData", fAC(chIdxAC, :));
    plot(t(sigTimeIdxAC), channels, "Color", [0, 0, 0], "LineWidth", 1);
    ylim([0, max(channels) + 1]);
    xticklabels('');
    yticklabels('');
    
    % AC - topo
    mu.subplot(2, 2, mIndex, [0.4, 0.4], "shape", "square-min", "alignment", "left-top");
    fmaxAC = max(statAC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
    fMaskAC = t(temp) < windowStat(2);
    ax2(1) = mu_topoplotArray(fmaxAC, [8, 8],...
                "contourOpt", "on", "contourVal", fMaskAC, ...
                "marker", "x", ...
                "MarkerSize", 8, ...
                "ContourLineWidth", 0.5, ...
                "MarkerLineWidth", 0.5);

    % PFC - F-value
    maskPFC = statPFC.mask;
    fPFC = statPFC.stat .* maskPFC;
    temp = mu.rowfun(@(x) find(x > 0, 1), fPFC, "UniformOutput", false);
    temp(cellfun(@isempty, temp)) = {1000};
    temp = cat(1, temp{:});
    [sigTimeIdxPFC, chIdxPFC] = sort(temp, "ascend");
    ax1(2) = mu.subplot(2, 2, mIndex + 2, [0.5, 1], "alignment", "right-top");
    hold on;
    imagesc("XData", t, "YData", channels, "CData", flipud(fPFC(chIdxPFC, :)));
    plot(flip(t(sigTimeIdxPFC)), channels, "Color", [0, 0, 0], "LineWidth", 1);
    ylim([0, max(channels) + 1]);
    yticklabels('');

    % PFC - topo
    mu.subplot(2, 2, mIndex + 2, [0.4, 0.4], "shape", "square-min", "alignment", "left-top");
    fmaxPFC = max(statPFC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
    fMaskPFC = t(temp) < windowStat(2);
    ax2(2) = mu_topoplotArray(fmaxPFC, [8, 8], ...
                "contourOpt", "on", "contourVal", fMaskPFC, ...
                "marker", "x", ...
                "MarkerSize", 8, ...
                "ContourLineWidth", 0.5, ...
                "MarkerLineWidth", 0.5);

    mu.scaleAxes(ax1, "x", [0, 600]);
    mu.scaleAxes(ax1, "c", "on", [0, inf]);
    mu.scaleAxes(ax2, "c", "on");
    mu.colorbar(ax1(end), "ShowLimOnly", true, "Format", '%g', "Interval", 0.05);
    mu.colorbar(ax2(end), "ShowLimOnly", true, "Format", '%g', 'Interval', 0.05);

    cm = slanCM('YlOrRd');
    arrayfun(@(x) colormap(x, cm), ax2);
    cm(1, :, :) = [1, 1, 1];
    arrayfun(@(x) colormap(x, cm), ax1);

    set([ax1, ax2], "TickLength", [0, 0]);
    set([ax1, ax2], "Box", "on");
    set([ax1, ax2], "LineWidth", 1);
    set([ax1, ax2], "XColor", [0, 0, 0]);
    set([ax1, ax2], "YColor", [0, 0, 0]);
    set([ax1, ax2], "FontSize", 8);
    set([ax1, ax2], "FontWeight", "normal");
    set(ax1, "FontName", "Arial");
end

mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 5.pdf', 160, 80);