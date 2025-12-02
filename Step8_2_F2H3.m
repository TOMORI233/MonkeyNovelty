ccc;

%% 
data1 = load("Prediction CC.mat");
data2 = load("Prediction XX.mat");

% data1 = load("Prediction CC ext.mat");
% data2 = load("Prediction XX ext.mat");
 
% data1 = load("Prediction Passive CC.mat");
% data2 = load("Prediction Passive XX.mat");

%% slope of TFR
AC1_TFR  = cellfun(@(x) x(1), data1.p_fit_AC{1});
PFC1_TFR = cellfun(@(x) x(1), data1.p_fit_PFC{1});
AC2_TFR  = cellfun(@(x) x(1), data2.p_fit_AC{1});
PFC2_TFR = cellfun(@(x) x(1), data2.p_fit_PFC{1});

% Figure 2H
scaleFactor = 1e5;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.histogram(scaleFactor * [[AC1_TFR; AC2_TFR], [PFC1_TFR; PFC2_TFR]]', ...
    'FaceColor', {[0.53 0.16 0.55], [0.3 0.72 0.28]}, ...
    'BinSpace', 0.2, ...
    'DisplayName', {'AC', 'PFC'});
xlim([-4, 4]);
xticks(-4:2:4);
yticks(0:10:40);
temp = compose('%d', 0:10:40);
temp(2:2:end) = {''};
yticklabels(temp);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Figures\final output\Figure 2H.pdf', 80, 50);

%% Statistics
Monkeys = [repmat({'C'}, [numel(AC1_TFR), 1]); ...
           repmat({'X'}, [numel(AC2_TFR), 1]); ...
           repmat({'C'}, [numel(PFC1_TFR), 1]); ...
           repmat({'X'}, [numel(PFC2_TFR), 1])];
Areas = [repmat({'AC'}, [numel(AC1_TFR) + numel(AC2_TFR), 1]); ...
         repmat({'PFC'}, [numel(PFC1_TFR) + numel(PFC2_TFR), 1])];

temp = [AC1_TFR; AC2_TFR; PFC1_TFR; PFC2_TFR];
set(0, "DefaultFigureWindowState", "normal");
[p, stats, effectSize, bf10, tbl] = mu.anovan(temp, {Areas, Monkeys});
set(0, "DefaultFigureWindowState", "maximized");
% X1 ~ area
% X2 ~ monkey
