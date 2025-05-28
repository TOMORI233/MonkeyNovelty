ccc;

data1 = load("Prediction CC.mat");
data2 = load("Prediction XX.mat");

% data1 = load("Prediction CC ext.mat");
% data2 = load("Prediction XX ext.mat");
 
% data1 = load("Prediction Passive CC.mat");
% data2 = load("Prediction Passive XX.mat");

temp1 = data1.res_pw_fBand{1};
temp2 = data2.res_pw_fBand{1};

resMean = cellfun(@(x, y) mean(cat(1, x, y), 1), temp1, temp2, "UniformOutput", false);
resSE = cellfun(@(x, y) SE(cat(1, x, y), 1), temp1, temp2, "UniformOutput", false);

t = data1.t;
[t(:), cat(1, resMean{:})'];

% fit
tIdx = data1.tIdx;
p = cellfun(@(x) polyfit(t(tIdx), x(tIdx), 1), resMean, "UniformOutput", false);
fitLines = cellfun(@(x) polyval(x, t(tIdx)), p, "UniformOutput", false);

[t(tIdx)', cat(1, fitLines{:})'];

%% slope of wave tuning
AC1_wave  = data1.tuningSlopeAC;
PFC1_wave = data1.tuningSlopePFC;
AC2_wave  = data2.tuningSlopeAC;
PFC2_wave = data2.tuningSlopePFC;

Monkeys = [repmat({'C'}, [numel(AC1_wave), 1]); ...
           repmat({'X'}, [numel(AC2_wave), 1]); ...
           repmat({'C'}, [numel(PFC1_wave), 1]); ...
           repmat({'X'}, [numel(PFC2_wave), 1])];
Areas = [repmat({'AC'}, [numel(AC1_wave) + numel(AC2_wave), 1]); ...
         repmat({'PFC'}, [numel(PFC1_wave) + numel(PFC2_wave), 1])];

temp = [AC1_wave; AC2_wave; PFC1_wave; PFC2_wave];
p = anovan(temp, {Areas, Monkeys});

[[AC1_wave; AC2_wave], [PFC1_wave; PFC2_wave]];

%% slope of TFR
AC1_TFR  = cellfun(@(x) x(1), data1.p_fit_AC{1});
PFC1_TFR = cellfun(@(x) x(1), data1.p_fit_PFC{1});
AC2_TFR  = cellfun(@(x) x(1), data2.p_fit_AC{1});
PFC2_TFR = cellfun(@(x) x(1), data2.p_fit_PFC{1});

% AC1_TFR  = data1.rhoAC{1};
% PFC1_TFR = data1.rhoPFC{1};
% AC2_TFR  = data2.rhoAC{1};
% PFC2_TFR = data2.rhoPFC{1};

% AC1_TFR = AC1_TFR(data1.pAC{1} < 0.05);
% PFC1_TFR = PFC1_TFR(data1.pPFC{1} < 0.05);
% AC2_TFR = AC2_TFR(data2.pAC{1} < 0.05);
% PFC2_TFR = PFC2_TFR(data2.pPFC{1} < 0.05);

% AC1_TFR = AC1_TFR(AC1_TFR < 0);
% AC2_TFR = AC2_TFR(AC2_TFR < 0);
% PFC1_TFR = PFC1_TFR(PFC1_TFR < 0);
% PFC2_TFR = PFC2_TFR(PFC2_TFR < 0);

% AC1_TFR = AC1_TFR(AC1_TFR > 0);
% AC2_TFR = AC2_TFR(AC2_TFR > 0);
% PFC1_TFR = PFC1_TFR(PFC1_TFR > 0);
% PFC2_TFR = PFC2_TFR(PFC2_TFR > 0);

Monkeys = [repmat({'C'}, [numel(AC1_TFR), 1]); ...
           repmat({'X'}, [numel(AC2_TFR), 1]); ...
           repmat({'C'}, [numel(PFC1_TFR), 1]); ...
           repmat({'X'}, [numel(PFC2_TFR), 1])];
Areas = [repmat({'AC'}, [numel(AC1_TFR) + numel(AC2_TFR), 1]); ...
         repmat({'PFC'}, [numel(PFC1_TFR) + numel(PFC2_TFR), 1])];

temp = [AC1_TFR; AC2_TFR; PFC1_TFR; PFC2_TFR];
p = anovan(temp, {Areas, Monkeys});

[AC1_TFR(AC1_TFR > 0); AC2_TFR(AC2_TFR > 0)];
[AC1_TFR(AC1_TFR < 0); AC2_TFR(AC2_TFR < 0)];
[PFC1_TFR(PFC1_TFR > 0); PFC2_TFR(PFC2_TFR > 0)];
[PFC1_TFR(PFC1_TFR < 0); PFC2_TFR(PFC2_TFR < 0)];
[mean([AC1_TFR(AC1_TFR > 0); AC2_TFR(AC2_TFR > 0)]), ...
 mean([AC1_TFR(AC1_TFR < 0); AC2_TFR(AC2_TFR < 0)]), ...
 mean([PFC1_TFR(PFC1_TFR > 0); PFC2_TFR(PFC2_TFR > 0)]), ...
 mean([PFC1_TFR(PFC1_TFR < 0); PFC2_TFR(PFC2_TFR < 0)])];

%% 
[~, p_corrAC1] = corr(AC1_wave, AC1_TFR, "type", "Pearson");
[~, p_corrAC2] = corr(AC2_wave, AC2_TFR, "type", "Pearson");
[~, p_corrAC] = corr([AC1_wave; AC2_wave], [AC1_TFR; AC2_TFR], "type", "Pearson");

[~, p_corrPFC1] = corr(PFC1_wave, PFC1_TFR, "type", "Pearson");
[~, p_corrPFC2] = corr(PFC2_wave, PFC2_TFR, "type", "Pearson");
[~, p_corrPFC] = corr([PFC1_wave; PFC2_wave], [PFC1_TFR; PFC2_TFR], "type", "Pearson");

figure;
mSubplot(1, 2, 1, "shape", "square-min");
scatter(AC1_wave, AC1_TFR, 100, "red", "DisplayName", "Monkey C");
hold on;
scatter(AC2_wave, AC2_TFR, 100, "blue", "DisplayName", "Monkey X");
legend;
xlabel("Pearson's \rho between average response and sound order");
ylabel("Spectrum power slope");
title("AC");

mSubplot(1, 2, 2, "shape", "square-min");
scatter(PFC1_wave, PFC1_TFR, 100, "red", "DisplayName", "Monkey C");
hold on;
scatter(PFC2_wave, PFC2_TFR, 100, "blue", "DisplayName", "Monkey X");
legend;
xlabel("Pearson's \rho between average response and sound order");
ylabel("Spectrum power slope");
title("PFC");



