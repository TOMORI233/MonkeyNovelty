ccc;

data1 = load("Prediction CC.mat");
data2 = load("Prediction XX.mat");
data1ext = load("Prediction CC ext.mat");
data2ext = load("Prediction XX ext.mat");

AC1 = cellfun(@(x) x(1), data1.p_fit_AC{1});
AC2 = cellfun(@(x) x(1), data2.p_fit_AC{1});
AC1ext = cellfun(@(x) x(1), data1ext.p_fit_AC{1});
AC2ext = cellfun(@(x) x(1), data2ext.p_fit_AC{1});

PFC1 = cellfun(@(x) x(1), data1.p_fit_PFC{1});
PFC2 = cellfun(@(x) x(1), data2.p_fit_PFC{1});
PFC1ext = cellfun(@(x) x(1), data1ext.p_fit_PFC{1});
PFC2ext = cellfun(@(x) x(1), data2ext.p_fit_PFC{1});

%% Histogram
scaleFactor = 1e5;
figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.8]);
mu.histogram(scaleFactor * [[AC1ext; AC2ext], [PFC1ext; PFC2ext]]', ...
    'FaceColor', {[0.53 0.16 0.55], [0.3 0.72 0.28]}, ...
    'BinSpace', 0.2, ...
    'DisplayName', {'AC', 'PFC'});
xlim([-6, 6]);
xticks(-6:2:6);
ylim([0, 60]);
yticks(0:20:60);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 2D.pdf', 100, 50);

%% Scatter
figure;
mu.subplot(1, 2, 1, [0.8, 0.8], "shape", "square-min");
X_AC = [AC1; AC2];
Y_AC = [AC1ext; AC2ext];
scatter(X_AC, Y_AC, 100);
mu.syncXY;
mu.addLines(gca);
xlabel("Slope (500 ms)");
ylabel("Slope (400 ms)");
[rAC, pCorrAC] = corr(X_AC, Y_AC, "type", "Pearson");
title(['AC | p_{corr}=', num2str(pCorrAC)]);

mu.subplot(1, 2, 2, [0.8, 0.8], "shape", "square-min");
X_PFC = [PFC1; PFC2];
Y_PFC = [PFC1ext; PFC2ext];
scatter(X_PFC, Y_PFC, 100);
mu.syncXY;
mu.addLines(gca);
xlabel("Slope (500 ms)");
ylabel("Slope (400 ms)");
[rPFC, pCorrPFC] = corr(X_PFC, Y_PFC, "type", "Pearson");
title(['PFC | p_{corr}=', num2str(pCorrPFC)]);

%% 
scaleFactor = 1e5;
params = {8, "filled", "MarkerEdgeColor", "none", "LineWidth", 0.1, "MarkerFaceAlpha", 0.5};
figure;

mu.subplot(1, 1, 1, [0.8, 0.8], "shape", "square-min");
hold on;
scatter(X_AC * scaleFactor, Y_AC * scaleFactor, params{:}, "MarkerFaceColor", [0.53 0.16 0.55]);
scatter(X_PFC * scaleFactor, Y_PFC * scaleFactor, params{:}, "MarkerFaceColor", [0.3 0.72 0.28]);
xlim([-6, 6]);
ylim([-6, 6]);
xticks(-6:3:6);
yticks(-6:3:6);
mu.addLines(struct("width", 0.5, "color", [0, 0, 0]));
% xlabel("Slope (500 ms)");
% ylabel("Slope (400 ms)");
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 2E.pdf', 90, 50);

%% Stat
Monkeys = [repmat({'C'}, [numel(AC1), 1]); ...
           repmat({'X'}, [numel(AC2), 1]); ...
           repmat({'C'}, [numel(AC1ext), 1]); ...
           repmat({'X'}, [numel(AC2ext), 1]); ...
           repmat({'C'}, [numel(PFC1), 1]); ...
           repmat({'X'}, [numel(PFC2), 1]); ...
           repmat({'C'}, [numel(PFC1ext), 1]); ...
           repmat({'X'}, [numel(PFC2ext), 1])];
ISIs = [repmat({'500 ms'}, [numel(AC1) + numel(AC2), 1]); ...
        repmat({'400 ms'}, [numel(AC1ext) + numel(AC2ext), 1]); ...
        repmat({'500 ms'}, [numel(PFC1) + numel(PFC2), 1]); ...
        repmat({'400 ms'}, [numel(PFC1ext) + numel(PFC2ext), 1])];
Areas = [repmat({'AC'}, [numel(AC1) + numel(AC2) + numel(AC1ext) + numel(AC2ext), 1]); ...
         repmat({'PFC'}, [numel(PFC1) + numel(PFC2) + numel(PFC1ext) + numel(PFC2ext), 1])];
temp = [AC1; AC2; AC1ext; AC2ext; ...
        PFC1; PFC2; PFC1ext; PFC2ext];
set(0, "DefaultFigureWindowState", "normal");
pANOVA = anovan(temp, {ISIs, Monkeys, Areas});
set(0, "DefaultFigureWindowState", "maximized");
% X1 ~ ISI
% X2 ~ Monkey
% X3 ~ Area
