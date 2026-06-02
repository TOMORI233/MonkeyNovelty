ccc;

%% 
dataP1 = load("..\MAT Data\figure data\Prediction CC.mat");
dataP2 = load("..\MAT Data\figure data\Prediction XX.mat");

dataPE1 = load("..\MAT Data\figure data\PE CC.mat");
dataPE2 = load("..\MAT Data\figure data\PE XX.mat");

%% 
run("private\plotConfig.m");

colors = {'#84348C', '#4FB352'}; % AC, PFC

scaleFactor = 1e2;

%% 
P_AC1 = cellfun(@(x) x(1), dataP1.p_fit_AC{1})   * scaleFactor;
P_AC2 = cellfun(@(x) x(1), dataP2.p_fit_AC{1})   * scaleFactor;
P_PFC1 = cellfun(@(x) x(1), dataP1.p_fit_PFC{1}) * scaleFactor;
P_PFC2 = cellfun(@(x) x(1), dataP2.p_fit_PFC{1}) * scaleFactor;

PE_AC1 = dataPE1.fmaxAC;
PE_AC2 = dataPE2.fmaxAC;
PE_PFC1 = dataPE1.fmaxPFC;
PE_PFC2 = dataPE2.fmaxPFC;

P_AC1 = P_AC1(CC_chs2AvgAC);
P_AC2 = P_AC2(XX_chs2AvgAC);
P_PFC1 = P_PFC1(CC_chs2AvgPFC);
P_PFC2 = P_PFC2(XX_chs2AvgPFC);

PE_AC1 = PE_AC1(CC_chs2AvgAC);
PE_AC2 = PE_AC2(XX_chs2AvgAC);
PE_PFC1 = PE_PFC1(CC_chs2AvgPFC);
PE_PFC2 = PE_PFC2(XX_chs2AvgPFC);

%% 
figure;
mu.subplot(2, 2, 1, "shape", "square-min");
scatter(P_AC1, PE_AC1, ...
    100, ...
    "Marker", "o", ...
    "MarkerFaceColor", colors{1}, ...
    "MarkerEdgeColor", "w", ...
    "MarkerFaceAlpha", 0.6);
ylabel("Maximum F-value");

mu.subplot(2, 2, 2, "shape", "square-min");
scatter(P_PFC1, PE_PFC1, ...
    100, ...
    "Marker", "o", ...
    "MarkerFaceColor", colors{2}, ...
    "MarkerEdgeColor", "w", ...
    "MarkerFaceAlpha", 0.6);

mu.subplot(2, 2, 3, "shape", "square-min");
scatter(P_AC2, PE_AC2, ...
    100, ...
    "Marker", "^", ...
    "MarkerFaceColor", colors{1}, ...
    "MarkerEdgeColor", "w", ...
    "MarkerFaceAlpha", 0.6);

xlabel(sprintf("Slope (×10^{-%d} s^{-1})", log10(scaleFactor)));
ylabel("Maximum F-value");

mu.subplot(2, 2, 4, "shape", "square-min");
scatter(P_PFC2, PE_PFC2, ...
    100, ...
    "Marker", "^", ...
    "MarkerFaceColor", colors{2}, ...
    "MarkerEdgeColor", "w", ...
    "MarkerFaceAlpha", 0.6);
xlabel(sprintf("Slope (×10^{-%d} s^{-1})", log10(scaleFactor)));

[rho_corr_AC1, p_corr_AC1] = corr(P_AC1, PE_AC1, "type", "Spearman");
[rho_corr_AC2, p_corr_AC2] = corr(P_AC2, PE_AC2, "type", "Spearman");
[rho_corr_PFC1, p_corr_PFC1] = corr(P_PFC1, PE_PFC1, "type", "Spearman");
[rho_corr_PFC2, p_corr_PFC2] = corr(P_PFC2, PE_PFC2, "type", "Spearman");

[rho_corr_AC1_pos, p_corr_AC1_pos] = corr(P_AC1(P_AC1 > 0), PE_AC1(P_AC1 > 0), "type", "Spearman");
[rho_corr_AC2_pos, p_corr_AC2_pos] = corr(P_AC2(P_AC2 > 0), PE_AC2(P_AC2 > 0), "type", "Spearman");
[rho_corr_PFC1_pos, p_corr_PFC1_pos] = corr(P_PFC1(P_PFC1 > 0), PE_PFC1(P_PFC1 > 0), "type", "Spearman");
[rho_corr_PFC2_pos, p_corr_PFC2_pos] = corr(P_PFC2(P_PFC2 > 0), PE_PFC2(P_PFC2 > 0), "type", "Spearman");

[rho_corr_AC1_neg, p_corr_AC1_neg] = corr(P_AC1(P_AC1 < 0), PE_AC1(P_AC1 < 0), "type", "Spearman");
[rho_corr_AC2_neg, p_corr_AC2_neg] = corr(P_AC2(P_AC2 < 0), PE_AC2(P_AC2 < 0), "type", "Spearman");
[rho_corr_PFC1_neg, p_corr_PFC1_neg] = corr(P_PFC1(P_PFC1 < 0), PE_PFC1(P_PFC1 < 0), "type", "Spearman");
[rho_corr_PFC2_neg, p_corr_PFC2_neg] = corr(P_PFC2(P_PFC2 < 0), PE_PFC2(P_PFC2 < 0), "type", "Spearman");

mu.setPlotMode(gcf, "pdf", "Scatter.SizeData", 20);
mu.exportFigure2PDF(gcf, "..\Docs\Figures\pdf\single\Response Figure 1.pdf", 100, 100, "expandMode", "keepratio-width");
