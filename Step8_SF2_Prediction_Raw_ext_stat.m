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

figure;
mSubplot(1, 2, 1, "shape", "square-min");
X_AC = [AC1; AC2];
Y_AC = [AC1ext; AC2ext];
scatter(X_AC, Y_AC, 100);
syncXY;
addLines2Axes(gca);
xlabel("Slope (500 ms)");
ylabel("Slope (400 ms)");
[rAC, pCorrAC] = corr(X_AC, Y_AC, "type", "Pearson");
title(['AC | p_{corr}=', num2str(pCorrAC)]);
Monkeys = [repmat({'C'}, [numel(AC1), 1]); ...
           repmat({'X'}, [numel(AC2), 1]); ...
           repmat({'C'}, [numel(AC1ext), 1]); ...
           repmat({'X'}, [numel(AC2ext), 1])];
G = [repmat({'500 ms'}, [numel(AC1) + numel(AC2), 1]); ...
     repmat({'400 ms'}, [numel(AC1ext) + numel(AC2ext), 1])];
temp = [X_AC; Y_AC];
pANOVA_AC = anovan(temp, {G, Monkeys});

mSubplot(1, 2, 2, "shape", "square-min");
X_PFC = [PFC1; PFC2];
Y_PFC = [PFC1ext; PFC2ext];
scatter(X_PFC, Y_PFC, 100);
syncXY;
addLines2Axes(gca);
xlabel("Slope (500 ms)");
ylabel("Slope (400 ms)");
[rPFC, pCorrPFC] = corr(X_PFC, Y_PFC, "type", "Pearson");
title(['PFC | p_{corr}=', num2str(pCorrPFC)]);
Monkeys = [repmat({'C'}, [numel(PFC1), 1]); ...
           repmat({'X'}, [numel(PFC2), 1]); ...
           repmat({'C'}, [numel(PFC1ext), 1]); ...
           repmat({'X'}, [numel(PFC2ext), 1])];
G = [repmat({'500 ms'}, [numel(PFC1) + numel(PFC2), 1]); ...
     repmat({'400 ms'}, [numel(PFC1ext) + numel(PFC2ext), 1])];
temp = [X_PFC; Y_PFC];
pANOVA_PFC = anovan(temp, {G, Monkeys});

%% 
[X_AC, Y_AC, X_PFC, Y_PFC];
