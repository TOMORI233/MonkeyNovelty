ccc;

%% Paths
CWTPATHs = dir("..\MAT Data\cwt result\Prediction\single\XX\7-10Freq Active\**\*.mat");
CWTPATHs = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs, "UniformOutput", false);

RAWPATHsAC = dir("..\MAT Data\pre\single\XX\7-10Freq Active\**\Prediction Data_AC.mat");
RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = dir("..\MAT Data\pre\single\XX\7-10Freq Active\**\Prediction Data_PFC.mat");
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

exampleChAC = 35;
exampleChPFC = 16;

ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:64)'));

%% 
CWTPATHsAC = CWTPATHs(contains(CWTPATHs, ['cwtres_AC-CH', ord(exampleChAC, :)]));
CWTPATHsPFC = CWTPATHs(contains(CWTPATHs, ['cwtres_PFC-CH', ord(exampleChPFC, :)]));

%% Load
dataRawAC = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

dataCwtAC = cellfun(@load, CWTPATHsAC);
dataCwtPFC = cellfun(@load, CWTPATHsPFC);

%% Raw wave
ISI = dataRawAC(1).ISI;
fs = dataRawAC(1).fs;
windowP = dataRawAC(1).windowP;

% AC
trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
nSTDs = unique([trialAll.stdNum])';
[~, chMean, ~, window] = joinSTD(trialAll, trialsECOG_AC, fs);
plotRawWave(chMean(exampleChAC, :), [], window);
title(['AC-', num2str(exampleChAC)]);
scaleAxes("x", [0, max(nSTDs) * ISI]);
scaleAxes("y", "on", "symOpt", "max");
addLines2Axes(struct("X", num2cell(ISI * (0:max(nSTDs) - 1)'), "width", 2));

% PFC
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
[~, chMean, ~, window] = joinSTD(trialAll, trialsECOG_PFC, fs);
plotRawWave(chMean(exampleChPFC, :), [], window);
title(['PFC-', num2str(exampleChPFC)]);
scaleAxes("x", [0, max(nSTDs) * ISI]);
scaleAxes("y", "on", "symOpt", "max");
addLines2Axes(struct("X", num2cell(ISI * (0:max(nSTDs) - 1)'), "width", 2));

%% TFR
f = dataCwtAC(1).f;
t = dataCwtAC(1).t;

tIdx = arrayfun(@(x) find(t > ISI * (x - 1) & t <= ISI * x), nSTDs, "UniformOutput", false);
tIdx{1} = find(t >= 0 & t <= ISI * nSTDs(1));
trialIdx = arrayfun(@(x) [trialAll.stdNum] >= x, nSTDs, "UniformOutput", false);

% AC
cwtres = cat(1, dataCwtAC.cwtres);
cwtres = abs(cwtres);
cwtres = cellfun(@(x, y) mean(cwtres(x, :, :, y), 1), trialIdx, tIdx, "UniformOutput", false);
cwtres = cat(4, cwtres{:});
plotTFA(cwtres, f, [], [t(1), t(end)]);
title(['AC-', num2str(exampleChAC)]);
addLines2Axes(struct("X", num2cell(ISI * (0:nSTDs(end) - 1)'), "color", "w", "width", 2));

% PFC
cwtres = cat(1, dataCwtPFC.cwtres);
cwtres = abs(cwtres);
cwtres = cellfun(@(x, y) mean(cwtres(x, :, :, y), 1), trialIdx, tIdx, "UniformOutput", false);
cwtres = cat(4, cwtres{:});
plotTFA(cwtres, f, [], [t(1), t(end)]);
title(['PFC-', num2str(exampleChPFC)]);
addLines2Axes(struct("X", num2cell(ISI * (0:nSTDs(end) - 1)'), "color", "w", "width", 2));

%% Prediction tuning
foi = 1000 / ISI + [-0.1, 0.1];

f = dataCwtAC(1).f;
t = dataCwtAC(1).t;
X = 1:nSTDs(end);
fIdx = arrayfun(@(x) dsearchn(f, x), foi);
fIdx = fIdx(2):fIdx(1);
tIdx = arrayfun(@(x) t >= ISI * (x - 1) & t <= ISI * x, X, "UniformOutput", false)';

% AC
cwtres = cat(1, dataCwtAC.cwtres);
cwtres = abs(cwtres);
[tuningMeanAC, tuningErrAC] = deal(zeros(length(X), 1));
for index = 1:length(X)
    temp = squeeze(mean(cwtres([trialAll.stdNum] >= X(index), :, fIdx, tIdx{index}), [3, 4]));
    tuningMeanAC(index) = mean(temp);
    tuningErrAC(index) = SE(temp);
end

% PFC
cwtres = cat(1, dataCwtPFC.cwtres);
cwtres = abs(cwtres);
[tuningMeanPFC, tuningErrPFC] = deal(zeros(length(X), 1));
for index = 1:length(X)
    temp = squeeze(mean(cwtres([trialAll.stdNum] >= X(index), :, fIdx, tIdx{index}), [3, 4]));
    tuningMeanPFC(index) = mean(temp);
    tuningErrPFC(index) = SE(temp);
end

% plot
figure;
mSubplot(1, 2, 1, "shape", "square-min");
errorbar(X, tuningMeanAC, tuningErrAC, "Color", "r", "LineWidth", 2);
xlim([0.5, X(end) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title(['AC-', num2str(exampleChAC)]);

mSubplot(1, 2, 2, "shape", "square-min");
errorbar(X, tuningMeanPFC, tuningErrPFC, "Color", "r", "LineWidth", 2);
xlim([0.5, X(end) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title(['PFC-', num2str(exampleChPFC)]);

%% std trials, nSTD = 11
idx = [trialAll.stdNum] == nSTDs(end) & [trialAll.oddballType] == "STD";
t0 = linspace(windowP(1), windowP(2), size(trialsECOG_AC{1}, 2));
X = 1:nSTDs(end) + 3;

% raw wave & TFR
temp = trialsECOG_AC(idx);
temp = changeCellRowNum(temp);
temp = changeCellRowNum(temp(exampleChAC));
[cwtresStdAC, f0, coi] = cwtAny(temp, fs, 20, "mode", "GPU", "outType", "power");

temp = trialsECOG_PFC(idx);
temp = changeCellRowNum(temp);
temp = changeCellRowNum(temp(exampleChPFC));
[cwtresStdPFC, ~, ~] = cwtAny(temp, fs, 20, "mode", "GPU", "outType", "power");

figure;
mSubplot(2, 2, 1);
temp = calchMean(trialsECOG_AC(idx));
plot(t0, temp(exampleChAC, :), "Color", "r", "LineWidth", 2);
title(['AC-', num2str(exampleChAC)]);

mSubplot(2, 2, 2);
temp = calchMean(trialsECOG_PFC(idx));
plot(t0, temp(exampleChAC, :), "Color", "r", "LineWidth", 2);
title(['PFC-', num2str(exampleChPFC)]);

mSubplot(2, 2, 3);
imagesc("XData", t0, "YData", f0, "CData", squeeze(mean(cwtresStdAC, 1)));
set(gca, "YScale", "log");
set(gca, "XLimitMethod", "tight");
set(gca, "YLimitMethod", "tight");
yticks([0, 2.^(0:nextpow2(max(f0)) - 1)]);

mSubplot(2, 2, 4);
imagesc("XData", t0, "YData", f0, "CData", squeeze(mean(cwtresStdPFC, 1)));
set(gca, "YScale", "log");
set(gca, "XLimitMethod", "tight");
set(gca, "YLimitMethod", "tight");
yticks([0, 2.^(0:nextpow2(max(f0)) - 1)]);

colormap('jet');
scaleAxes("x", [0, ISI * X(end)]);
addLines2Axes(struct("X", num2cell(ISI * (X - 1)'), "color", "k", "width", 2));

% tuning
fIdx = arrayfun(@(x) dsearchn(f0, x), foi);
fIdx = fIdx(2):fIdx(1);
tIdx = arrayfun(@(x) t0 >= ISI * (x - 1) & t0 <= ISI * x, X, "UniformOutput", false)';

cwtres = cellfun(@(x) mean(cwtresStdAC(:, :, :, x), 4), tIdx, "UniformOutput", false);
cwtres = cat(4, cwtres{:});
tuning = mean(cwtres(:, :, fIdx, :), 3);
tuningStdMeanAC = squeeze(mean(tuning, 1));
tuningStdErrAC = squeeze(SE(tuning, 1));

cwtres = cellfun(@(x) mean(cwtresStdPFC(:, :, :, x), 4), tIdx, "UniformOutput", false);
cwtres = cat(4, cwtres{:});
tuning = mean(cwtres(:, :, fIdx, :), 3);
tuningStdMeanPFC = squeeze(mean(tuning, 1));
tuningStdErrPFC = squeeze(SE(tuning, 1));

figure;
mSubplot(1, 2, 1, "shape", "square-min");
errorbar(X, tuningStdMeanAC, tuningStdErrAC, "Color", "r", "LineWidth", 2);
xlim([0.5, X(end) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title(['AC-', num2str(exampleChAC)]);

mSubplot(1, 2, 2, "shape", "square-min");
errorbar(X, tuningStdMeanPFC, tuningStdErrPFC, "Color", "r", "LineWidth", 2);
xlim([0.5, X(end) + 0.5]);
xlabel("Order of standard sound");
ylabel("Power of FOI (\muV^2)");
title(['PFC-', num2str(exampleChPFC)]);

%% 
nChAC = 64;
nChPFC = 64;
X = 1:nSTDs(end);

if exist("temp_XX.mat", "file")
    load("temp_XX.mat");
else
    fIdx = arrayfun(@(x) dsearchn(f, x), foi);
    fIdx = fIdx(2):fIdx(1);
    tIdx = arrayfun(@(x) t >= ISI * (x - 1) & t <= ISI * x, X, "UniformOutput", false)';
    [tuningMeanAC, tuningErrAC] = deal(zeros(nChAC, length(X)));
    [tuningMeanPFC, tuningErrPFC] = deal(zeros(nChPFC, length(X)));
    
    for cIndex = 1:nChAC
        disp(['Current: AC-', num2str(cIndex)]);
        temp = CWTPATHs(contains(CWTPATHs, ['cwtres_AC-CH', num2str(ord(cIndex, :))]));
        cwtres = cellfun(@(x) load(x).cwtres, temp, "UniformOutput", false);
        cwtres = cat(1, cwtres{:});
        cwtres = abs(cwtres);
    
        for index = 1:length(X)
            temp = squeeze(mean(cwtres([trialAll.stdNum] >= X(index), :, fIdx, tIdx{index}), [3, 4]));
            tuningMeanAC(cIndex, index) = mean(temp);
            tuningErrAC(cIndex, index) = SE(temp);
        end
    
    end
    
    for cIndex = 1:nChPFC
        disp(['Current: PFC-', num2str(cIndex)]);
        temp = CWTPATHs(contains(CWTPATHs, ['cwtres_PFC-CH', num2str(ord(cIndex, :))]));
        cwtres = cellfun(@(x) load(x).cwtres, temp, "UniformOutput", false);
        cwtres = cat(1, cwtres{:});
        cwtres = abs(cwtres);
    
        for index = 1:length(X)
            temp = squeeze(mean(cwtres([trialAll.stdNum] >= X(index), :, fIdx, tIdx{index}), [3, 4]));
            tuningMeanPFC(cIndex, index) = mean(temp);
            tuningErrPFC(cIndex, index) = SE(temp);
        end
    
    end
    save("temp_XX.mat", "tuningMeanAC", "tuningMeanPFC", "tuningErrAC", "tuningErrPFC");
end

[rhoAC, pAC] = rowFcn(@(x) corr(X(4:end)', x(4:end)', "tail", "right"), tuningMeanAC);
[rhoPFC, pPFC] = rowFcn(@(x) corr(X(4:end)', x(4:end)', "tail", "right"), tuningMeanPFC);

figure;
mSubplot(1, 2, 1, "shape", "square-min");
plotTopo(gca, rhoAC, [8, 8], "contourOpt", "on", "contourVal", pAC < alphaVal);
plotLayout(gca, 1);

mSubplot(1, 2, 2, "shape", "square-min");
plotTopo(gca, rhoPFC, [8, 8], "contourOpt", "on", "contourVal", pPFC < alphaVal);
temp = get(gca, "Position");
cb = colorbar("Position", [temp(1) + temp(3) + 0.01, temp(2), 0.01, temp(4)]);
cb.Label.String = 'Spearman''s \rho';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.Rotation = -90;
cb.Label.VerticalAlignment = 'bottom';
plotLayout(gca, 2);

scaleAxes("c", [-1, 1]);
