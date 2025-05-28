ccc;

dataA1 = load("Prediction CC.mat");
dataA2 = load("Prediction XX.mat");
dataP1 = load("Prediction Passive CC.mat");
dataP2 = load("Prediction Passive XX.mat");

%%
figure;
mSubplot(1, 2, 1, "shape", "square-min");
X = cellfun(@(x, y) [x(1), y(1)], dataP1.p_fit_AC{1}, dataP2.p_fit_AC{1}, "uni", false);
Y = cellfun(@(x, y) [x(1), y(1)], dataA1.p_fit_AC{1}, dataA2.p_fit_AC{1}, "uni", false);
X = cell2mat(X); % [Attentive, Passive]
Y = cell2mat(Y);
G1 = [repmat({'Passive'}, [2 * size(X, 1), 1]); ...
      repmat({'Attentive'}, [2 * size(X, 1), 1])];
G2 = [repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1]); ...
      repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1])];
pAC = anovan([X(:); Y(:)], {G1, G2}, 'display', 'off');
[~, pAC1] = ttest(X(:, 1), Y(:, 1));
[~, pAC2] = ttest(X(:, 2), Y(:, 2));
X = X(:);
Y = Y(:);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['AC | Two-way ANOVA p_{Context}=', num2str(pAC(1)), ', p_{Monkey}=', num2str(pAC(2))]);
AC_A_CC = Y(1:64);
AC_P_CC = X(1:64);
AC_A_XX = Y(65:end);
AC_P_XX = X(65:end);

mSubplot(1, 2, 2, "shape", "square-min");
X = cellfun(@(x, y) [x(1), y(1)], dataP1.p_fit_PFC{1}, dataP2.p_fit_PFC{1}, "uni", false);
Y = cellfun(@(x, y) [x(1), y(1)], dataA1.p_fit_PFC{1}, dataA2.p_fit_PFC{1}, "uni", false);
X = cell2mat(X); % [Attentive, Passive]
Y = cell2mat(Y);
G1 = [repmat({'Passive'}, [2 * size(X, 1), 1]); ...
      repmat({'Attentive'}, [2 * size(X, 1), 1])];
G2 = [repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1]); ...
      repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1])];
pPFC = anovan([X(:); Y(:)], {G1, G2}, 'display', 'off');
[~, pPFC1] = ttest(X(:, 1), Y(:, 1));
[~, pPFC2] = ttest(X(:, 2), Y(:, 2));
X = X(:);
Y = Y(:);
scatter(X, Y, 100, "black");
addLines2Axes(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['PFC | Two-way ANOVA p_{Context}=', num2str(pPFC(1)), ', p_{Monkey}=', num2str(pPFC(2))]);
PFC_A_CC = Y(1:64);
PFC_P_CC = X(1:64);
PFC_A_XX = Y(65:end);
PFC_P_XX = X(65:end);

%% 
figure;

ax_AC_CC(1) = mSubplot(2, 4, 1, "shape", "square-min");
plotTopo(ax_AC_CC(1), AC_A_CC, [8, 8], "contourOpt", "off");
lay_ax_AC_CC(1) = plotLayout(ax_AC_CC(1), 1);
ax_AC_CC(2) = mSubplot(2, 4, 5, "shape", "square-min");
plotTopo(ax_AC_CC(2), AC_P_CC, [8, 8], "contourOpt", "off");
lay_ax_AC_CC(2) = plotLayout(ax_AC_CC(2), 1);
cRangeAC_CC = scaleAxes(ax_AC_CC, "c", "off", "symOpt", "max");

ax_AC_XX(1) = mSubplot(2, 4, 2, "shape", "square-min");
plotTopo(ax_AC_XX(1), AC_A_XX, [8, 8], "contourOpt", "off");
lay_ax_AC_XX(1) = plotLayout(ax_AC_XX(1), 3);
ax_AC_XX(2) = mSubplot(2, 4, 6, "shape", "square-min");
plotTopo(ax_AC_XX(2), AC_P_XX, [8, 8], "contourOpt", "off");
lay_ax_AC_XX(2) = plotLayout(ax_AC_XX(2), 3);
cRangeAC_XX = scaleAxes(ax_AC_XX, "c", "off", "symOpt", "max");

ax_PFC_CC(1) = mSubplot(2, 4, 3, "shape", "square-min");
plotTopo(ax_PFC_CC(1), PFC_A_CC, [8, 8], "contourOpt", "off");
lay_ax_PFC_CC(1) = plotLayout(ax_PFC_CC(1), 2);
ax_PFC_CC(2) = mSubplot(2, 4, 7, "shape", "square-min");
plotTopo(ax_PFC_CC(2), PFC_P_CC, [8, 8], "contourOpt", "off");
lay_ax_PFC_CC(2) = plotLayout(ax_PFC_CC(2), 2);
cRangePFC_CC = scaleAxes(ax_PFC_CC, "c", "off", "symOpt", "max");

ax_PFC_XX(1) = mSubplot(2, 4, 4, "shape", "square-min");
plotTopo(ax_PFC_XX(1), PFC_A_XX, [8, 8], "contourOpt", "off");
lay_ax_PFC_XX(1) = plotLayout(ax_PFC_XX(1), 4);
ax_PFC_XX(2) = mSubplot(2, 4, 8, "shape", "square-min");
plotTopo(ax_PFC_XX(2), PFC_P_XX, [8, 8], "contourOpt", "off");
lay_ax_PFC_XX(2) = plotLayout(ax_PFC_XX(2), 4);
cRangePFC_XX = scaleAxes(ax_PFC_XX, "c", "off", "symOpt", "max");

setAxes(gcf, "Visible", "off");
mExportgraphics([ax_AC_CC(1), lay_ax_AC_CC(1)], '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo AC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_CC(2), lay_ax_AC_CC(2)], '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo AC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_XX(1), lay_ax_AC_XX(1)], '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo AC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_AC_XX(2), lay_ax_AC_XX(2)], '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo AC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_CC(1), lay_ax_PFC_CC(1)], '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo PFC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_CC(2), lay_ax_PFC_CC(2)], '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo PFC non-behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_XX(1), lay_ax_PFC_XX(1)], '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo PFC behavioral.jpg', "Resolution", 600);
mExportgraphics([ax_PFC_XX(2), lay_ax_PFC_XX(2)], '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo PFC non-behavioral.jpg', "Resolution", 600);
exportcolorbar(cRangeAC_CC, '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo AC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangeAC_XX, '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo AC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangePFC_CC, '..\Figures\granger final output\CC\Prediction\raw\Prediction slope topo PFC colorbar.jpg', flipud(slanCM('RdYlBu')));
exportcolorbar(cRangePFC_XX, '..\Figures\granger final output\XX\Prediction\raw\Prediction slope topo PFC colorbar.jpg', flipud(slanCM('RdYlBu')));
