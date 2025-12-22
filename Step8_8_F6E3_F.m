ccc;

data1(1) = load("PE CC.mat");
data1(2) = load("PE XX.mat");
data2(1) = load("PE CC passive.mat");
data2(2) = load("PE XX passive.mat");

%% 
params = {"marker", "x", "MarkerSize", 8, ...
          "ContourLineWidth", 0.5, ...
          "MarkerLineWidth", 0.5};

figure;
colormap(slanCM('YlOrRd'));

clearvars ax

% xx-AC
ax(1) = mu.subplot(2, 4, 1, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data1(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data1(2).fMaskAC, params{:});

ax(2) = mu.subplot(2, 4, 5, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data2(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data2(2).fMaskAC, params{:});
cRangeAC_XX = mu.scaleAxes(ax, "c", "off", [0, inf]);
mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "Format", '%.1f');

% cc-AC
ax(1) = mu.subplot(2, 4, 2, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data1(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data1(1).fMaskAC, params{:});

ax(2) = mu.subplot(2, 4, 6, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data2(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data2(1).fMaskAC, params{:});
cRangeAC_CC = mu.scaleAxes(ax, "c", "off", [0, inf]);
mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "Format", '%.1f');

% xx-PFC
ax(1) = mu.subplot(2, 4, 3, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data1(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data1(2).fMaskPFC, params{:});
ax(2) = mu.subplot(2, 4, 7, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data2(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data2(2).fMaskPFC, params{:});
cRangePFC_XX = mu.scaleAxes(ax, "c", "off", [0, inf]);
mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "Format", '%.1f');

% cc-PFC
ax(1) = mu.subplot(2, 4, 4, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data1(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data1(1).fMaskPFC, params{:});
ax(2) = mu.subplot(2, 4, 8, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(data2(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data2(1).fMaskPFC, params{:});
cRangePFC_CC = mu.scaleAxes(ax, "c", "off", [0, inf]);
mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "Format", '%.1g');

ax = findobj(gcf, "Type", "Axes");
set(ax, "LineWidth", 1.5);

mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6E.pdf', 150, 75);

%% 
statfcn = @mu.ttest;
% statfcn = @mstat.ttest2;
params = {16, "LineWidth", 0.1, "MarkerEdgeColor", "w", "MarkerFaceColor", [.5, .5, .5], "MarkerFaceAlpha", 0.5};

figure;
mu.subplot(1, 4, 2, [0.8, 0.8], "shape", "square-min");
X = data2(1).fmaxAC;
Y = data1(1).fmaxAC;
[pAC_CC, statsAC_CC, rAC_CC] = statfcn(X, Y);
scatter(X, Y, params{:});
mu.syncXY;
mu.addLines(gca, struct("width", 0.5, "color", [0 0 0]));
% title(['AC | CC | Paired t-test p=', num2str(pAC_CC)]);

mu.subplot(1, 4, 1, [0.8, 0.8], "shape", "square-min");
X = data2(2).fmaxAC;
Y = data1(2).fmaxAC;
[pAC_XX, statsAC_XX, rAC_XX] = statfcn(X, Y);
scatter(X, Y, params{:});
mu.syncXY;
mu.addLines(gca, struct("width", 0.5, "color", [0 0 0]));
% xlabel("F-value_{Non-behavioral}");
% ylabel("F-value_{Behavioral}");
% title(['AC | XX | Paired t-test p=', num2str(pAC_XX)]);

mu.subplot(1, 4, 4, [0.8, 0.8], "shape", "square-min");
X = data2(1).fmaxPFC;
Y = data1(1).fmaxPFC;
[pPFC_CC, statsPFC_CC, rPFC_CC] = statfcn(X, Y);
scatter(X, Y, params{:});
mu.syncXY;
mu.addLines(gca, struct("width", 0.5, "color", [0 0 0]));
% title(['PFC | CC | Paired t-test p=', num2str(pPFC_CC)]);

mu.subplot(1, 4, 3, [0.8, 0.8], "shape", "square-min");
X = data2(2).fmaxPFC;
Y = data1(2).fmaxPFC;
[pPFC_XX, statsPFC_XX, rPFC_XX] = statfcn(X, Y);
scatter(X, Y, params{:});
mu.syncXY;
mu.addLines(gca, struct("width", 0.5, "color", [0 0 0]));
% title(['PFC | XX | Paired t-test p=', num2str(pPFC_XX)]);

mu.setAxes(gcf, "default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6F.pdf', 160, 80);
