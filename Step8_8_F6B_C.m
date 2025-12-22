ccc;

dataA1 = load("Prediction CC.mat");
dataA2 = load("Prediction XX.mat");
dataP1 = load("Prediction Passive CC.mat");
dataP2 = load("Prediction Passive XX.mat");

%%
figure;
mu.subplot(1, 2, 1, "shape", "square-min");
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
[pAC, statsAC, effectSizeAC, ~, tblAC] = mu.anovan([X(:); Y(:)], {G1, G2});
[~, pAC1] = ttest(X(:, 1), Y(:, 1));
[~, pAC2] = ttest(X(:, 2), Y(:, 2));
X1 = X(:);
Y1 = Y(:);
scatter(X1, Y1, 100, "black");
mu.syncXY;
mu.addLines(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['AC | Two-way ANOVA p_{Context}=', num2str(pAC(1)), ', p_{Monkey}=', num2str(pAC(2))]);
AC_A_CC = Y1(1:64);
AC_P_CC = X1(1:64);
AC_A_XX = Y1(65:end);
AC_P_XX = X1(65:end);
dAC_CC = ((mean(AC_P_CC(AC_P_CC > 0)) - mean(AC_A_CC(AC_A_CC > 0))) / mean(AC_A_CC(AC_A_CC > 0))) * 100;
dAC_XX = ((mean(AC_P_XX(AC_P_XX > 0)) - mean(AC_A_XX(AC_A_XX > 0))) / mean(AC_A_XX(AC_A_XX > 0))) * 100;
dAC = mean([dAC_CC, dAC_XX]);

mu.subplot(1, 2, 2, "shape", "square-min");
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
[pPFC, statsPFC, effectSizePFC, ~, tblPFC] = mu.anovan([X(:); Y(:)], {G1, G2});[~, pPFC1] = ttest(X(:, 1), Y(:, 1), "Tail", "left");
X2 = X(:);
Y2 = Y(:);
scatter(X2, Y2, 100, "black");
mu.syncXY;
mu.addLines(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['PFC | Two-way ANOVA p_{Context}=', num2str(pPFC(1)), ', p_{Monkey}=', num2str(pPFC(2))]);
PFC_A_CC = Y2(1:64);
PFC_P_CC = X2(1:64);
PFC_A_XX = Y2(65:end);
PFC_P_XX = X2(65:end);
dPFC_CC = ((mean(PFC_P_CC(PFC_P_CC > 0)) - mean(PFC_A_CC(PFC_A_CC > 0))) / mean(PFC_A_CC(PFC_A_CC > 0))) * 100;
dPFC_XX = ((mean(PFC_P_XX(PFC_P_XX > 0)) - mean(PFC_A_XX(PFC_A_XX > 0))) / mean(PFC_A_XX(PFC_A_XX > 0))) * 100;
dPFC = mean([dPFC_CC, dPFC_XX]);

%% 
scaleFactor = 1e5;

figure;
mu.subplot(1, 1, 1, [0.8, 0.8], "shape", "square-min");
scatter(X1 * scaleFactor, Y1 * scaleFactor, 16, [0, 0, 0], "LineWidth", 0.1, "MarkerEdgeColor", "w", "MarkerFaceColor", [.5, .5, .5], "MarkerFaceAlpha", 0.5);
xlim([-4, 4]);
ylim([-4, 4]);
mu.addLines(struct("width", 0.5, "color", [0, 0, 0]));
xline(0, "Color", [0, 0, 0], "LineStyle", "--");
yline(0, "Color", [0, 0, 0], "LineStyle", "--");
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6C-1.pdf', 90, 50);

figure;
mu.subplot(1, 1, 1, [0.8, 0.8], "shape", "square-min");
scatter(X2 * scaleFactor, Y2 * scaleFactor, 16, [0, 0, 0], "LineWidth", 0.1, "MarkerEdgeColor", "w", "MarkerFaceColor", [.5, .5, .5], "MarkerFaceAlpha", 0.5);
xlim([-4, 4]);
ylim([-4, 4]);
mu.addLines(struct("width", 0.5, "color", [0, 0, 0]));
xline(0, "Color", [0, 0, 0], "LineStyle", "--");
yline(0, "Color", [0, 0, 0], "LineStyle", "--");
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6C-2.pdf', 90, 50);

%% 
figure;

mu.subplot(2, 4, 1, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(AC_A_XX, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 5, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(AC_P_XX, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 2, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(AC_A_CC, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 6, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(AC_P_CC, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 3, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(PFC_A_XX, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 7, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(PFC_P_XX, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 4, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(PFC_A_CC, [8, 8], "contourOpt", "off");

mu.subplot(2, 4, 8, [0.8, 0.8], "shape", "square-min");
mu_topoplotArray(PFC_P_CC, [8, 8], "contourOpt", "off");

colormap(flipud(slanCM('RdYlBu')));
cRange = mu.scaleAxes(gcf, "c", "off", "symOpt", "max");
mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "ScaleFactor", 1e5, "Format", '%.1f');

ax = findobj(gcf, "Type", "Axes");
set(ax, "LineWidth", 1.5);

mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6B.pdf', 110, 55);
