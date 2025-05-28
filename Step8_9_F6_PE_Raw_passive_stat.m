ccc;

data1(1) = load("PE CC.mat");
data1(2) = load("PE XX.mat");
data2(1) = load("PE CC passive.mat");
data2(2) = load("PE XX passive.mat");

%% 
figure;

% cc-AC
ax_AC_CC(1) = mSubplot(2, 4, 1, "shape", "square-min");
plotTopo(data1(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data1(1).fMaskAC, "marker", "x", "markerSize", 100);
colormap(ax_AC_CC(1), slanCM('YlOrRd'));
layAx_AC_CC(1) = plotLayout(gca, 1);
ax_AC_CC(2) = mSubplot(2, 4, 5, "shape", "square-min");
plotTopo(data2(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data2(1).fMaskAC, "marker", "x", "markerSize", 100);
colormap(ax_AC_CC(2), slanCM('YlOrRd'));
layAx_AC_CC(2) = plotLayout(gca, 1);
cRangeAC_CC = scaleAxes(ax_AC_CC, "c", "off", [0, inf]);

% xx-AC
ax_AC_XX(1) = mSubplot(2, 4, 2, "shape", "square-min");
plotTopo(data1(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data1(2).fMaskAC, "marker", "x", "markerSize", 100);
colormap(ax_AC_XX(1), slanCM('YlOrRd'));
layAx_AC_XX(1) = plotLayout(gca, 3);
ax_AC_XX(2) = mSubplot(2, 4, 6, "shape", "square-min");
plotTopo(data2(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", data2(2).fMaskAC, "marker", "x", "markerSize", 100);
colormap(ax_AC_XX(2), slanCM('YlOrRd'));
layAx_AC_XX(2) = plotLayout(gca, 3);
cRangeAC_XX = scaleAxes(ax_AC_XX, "c", "off", [0, inf]);

% cc-PFC
ax_PFC_CC(1) = mSubplot(2, 4, 3, "shape", "square-min");
plotTopo(data1(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data1(1).fMaskPFC, "marker", "x", "markerSize", 100);
colormap(ax_PFC_CC(1), slanCM('YlOrRd'));
layAx_PFC_CC(1) = plotLayout(gca, 2);
ax_PFC_CC(2) = mSubplot(2, 4, 7, "shape", "square-min");
plotTopo(data2(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data2(1).fMaskPFC, "marker", "x", "markerSize", 100);
colormap(ax_PFC_CC(2), slanCM('YlOrRd'));
layAx_PFC_CC(2) = plotLayout(gca, 2);
cRangePFC_CC = scaleAxes(ax_PFC_CC, "c", "off", [0, inf]);

% xx-PFC
ax_PFC_XX(1) = mSubplot(2, 4, 4, "shape", "square-min");
plotTopo(data1(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data1(2).fMaskPFC, "marker", "x", "markerSize", 100);
colormap(ax_PFC_XX(1), slanCM('YlOrRd'));
layAx_PFC_XX(1) = plotLayout(gca, 4);
ax_PFC_XX(2) = mSubplot(2, 4, 8, "shape", "square-min");
plotTopo(data2(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", data2(2).fMaskPFC, "marker", "x", "markerSize", 100);
colormap(ax_PFC_XX(2), slanCM('YlOrRd'));
layAx_PFC_XX(2) = plotLayout(gca, 4);
cRangePFC_XX = scaleAxes(ax_PFC_XX, "c", "off", [0, inf]);

%%
setAxes(gcf, "Visible", "off");
mExportgraphics([ax_AC_CC(1), layAx_AC_CC(1)], '..\Figures\granger final output\CC\PE\raw\PE F-value topo AC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_CC(2), layAx_AC_CC(2)], '..\Figures\granger final output\CC\PE\raw\PE F-value topo AC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_XX(1), layAx_AC_XX(1)], '..\Figures\granger final output\XX\PE\raw\PE F-value topo AC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_XX(2), layAx_AC_XX(2)], '..\Figures\granger final output\XX\PE\raw\PE F-value topo AC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_CC(1), layAx_PFC_CC(1)], '..\Figures\granger final output\CC\PE\raw\PE F-value topo PFC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_CC(2), layAx_PFC_CC(2)], '..\Figures\granger final output\CC\PE\raw\PE F-value topo PFC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_XX(1), layAx_PFC_XX(1)], '..\Figures\granger final output\XX\PE\raw\PE F-value topo PFC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_XX(2), layAx_PFC_XX(2)], '..\Figures\granger final output\XX\PE\raw\PE F-value topo PFC non-behavioral.jpg', "Resolution", 600);
exportcolorbar(cRangeAC_CC, '..\Figures\granger final output\CC\PE\raw\PE F-value topo AC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangeAC_XX, '..\Figures\granger final output\XX\PE\raw\PE F-value topo AC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangePFC_CC, '..\Figures\granger final output\CC\PE\raw\PE F-value topo PFC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangePFC_XX, '..\Figures\granger final output\XX\PE\raw\PE F-value topo PFC colorbar.jpg', flipud(slanCM('RdYlBu')));

%% 
figure;
mSubplot(2, 2, 1, "shape", "square-min");
X = data2(1).fmaxAC;
Y = data1(1).fmaxAC;
[~, pAC_CC] = ttest(X, Y);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("F-value_{Non-behavioral}");
ylabel("F-value_{Behavioral}");
title(['AC | CC | Paired t-test p=', num2str(pAC_CC)]);
[X, Y];

mSubplot(2, 2, 3, "shape", "square-min", "margin_top", 0.12);
X = data2(2).fmaxAC;
Y = data1(2).fmaxAC;
[~, pAC_XX] = ttest(X, Y);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("F-value_{Non-behavioral}");
ylabel("F-value_{Behavioral}");
title(['AC | XX | Paired t-test p=', num2str(pAC_XX)]);
[X, Y];

mSubplot(2, 2, 2, "shape", "square-min");
X = data2(1).fmaxPFC;
Y = data1(1).fmaxPFC;
[~, pPFC_CC] = ttest(X, Y);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("F-value_{Non-behavioral}");
ylabel("F-value_{Behavioral}");
title(['PFC | CC | Paired t-test p=', num2str(pPFC_CC)]);
[X, Y];

mSubplot(2, 2, 4, "shape", "square-min", "margin_top", 0.12);
X = data2(2).fmaxPFC;
Y = data1(2).fmaxPFC;
[~, pPFC_XX] = ttest(X, Y);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("F-value_{Non-behavioral}");
ylabel("F-value_{Behavioral}");
title(['PFC | XX | Paired t-test p=', num2str(pPFC_XX)]);
[X, Y];
