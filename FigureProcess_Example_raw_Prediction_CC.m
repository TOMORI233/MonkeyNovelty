ccc;

%% Paths
CWTPATHs = dir("..\MAT Data\cwt result\Prediction\**\single\CC\7-10Freq Active\**\*.mat");
CWTPATHs = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs, "UniformOutput", false);

RAWPATHsAC = dir("..\MAT Data\pre\single\CC\7-10Freq Active\**\Prediction Data_AC.mat");
RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = dir("..\MAT Data\pre\single\CC\7-10Freq Active\**\Prediction Data_PFC.mat");
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

exampleChAC = 15;
exampleChPFC = 15;

ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:64)'));

%% 
CWTPATHsAC = CWTPATHs(contains(CWTPATHs, ['cwtres_AC-CH', ord(exampleChAC, :)]));
CWTPATHsPFC = CWTPATHs(contains(CWTPATHs, ['cwtres_PFC-CH', ord(exampleChPFC, :)]));

[~, nSTDs] = cellfun(@(x) getLastDirPath(x, 5), CWTPATHsAC, "UniformOutput", false);
nSTDs = cellfun(@(x) str2double(x{1}), nSTDs);
nSTD = unique(nSTDs);

%% Load
dataRawAC = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

dataCwtAC = cellfun(@load, CWTPATHsAC);
dataCwtPFC = cellfun(@load, CWTPATHsPFC);

%% Raw wave & TFR
ISI = dataRawAC(1).ISI;
fs = dataRawAC(1).fs;
windowP = dataRawAC(1).windowP;
t0 = linspace(windowP(1), windowP(2), size(dataRawAC(1).trialsECOG{1}, 2));
f = dataCwtAC(1).f;

% AC
trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
figure("Color", "w");
clearvars mAxes
for index = 1:length(nSTD)
    % Raw wave
    trialsECOG_temp = trialsECOG_AC([trialAll.stdNum] == nSTD(index));
    chMean = calchMean(trialsECOG_temp);
    chErr = calchStd(trialsECOG_temp);
    tIdx = t0 >= 0 & t0 <= ISI * nSTD(index);
    chMean = chMean(exampleChAC, tIdx);
    chErr = chErr(exampleChAC, tIdx);
    tTemp = t0(tIdx);

    mAxes(index, 1) = mSubplot(length(nSTD), 2, 2 * index - 1);
    hold on;
    y1 = chMean + chErr;
    y2 = chMean - chErr;
    fill([tTemp(:)', fliplr(tTemp(:)')], [y1(:)', fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
    plot(tTemp, chMean, "Color", "r", "LineWidth", 2);
    if index < length(nSTD)
        xticklabels('');
    end

    % TFR
    cwtres = abs(cat(1, dataCwtAC(nSTDs == nSTD(index)).cwtres));
    cwtres = squeeze(mean(cwtres, 1));
    
    mAxes(index, 2) = mSubplot(length(nSTD), 2, 2 * index);
    imagesc("XData", tTemp, "YData", f, "CData", cwtres);
    set(gca, "YScale", "log");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
    if index < length(nSTD)
        xticklabels('');
    end

end
temp1 = get(mAxes(1, 2), "Position");
temp2 = get(mAxes(end, end), "Position");
cb = colorbar("Location", "west");
cb.Position = [temp1(1) + temp1(3) + 0.01, temp2(2), 0.01, temp1(2) - temp2(2) + temp1(4)];
cb.Label.String = 'Power';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.VerticalAlignment = 'bottom';
cb.Label.Rotation = -90;
colormap('jet');
scaleAxes(mAxes, "x", [0, ISI * max(nSTD)]);
scaleAxes(mAxes(:, 1), "y", "on", "symOpt", "max");
scaleAxes(mAxes(:, 2), "c", "on");
addLines2Axes(mAxes(:, 1), struct("X", num2cell(ISI * (1:max(nSTD) - 1)'), "width", 2, "color", "k"));
addLines2Axes(mAxes(:, 2), struct("X", num2cell(ISI * (1:max(nSTD) - 1)'), "width", 2, "color", "w"));

% PFC
trialAll = cat(1, dataRawPFC.trialAll);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
figure("Color", "w");
clearvars mAxes
for index = 1:length(nSTD)
    % Raw wave
    trialsECOG_temp = trialsECOG_PFC([trialAll.stdNum] == nSTD(index));
    chMean = calchMean(trialsECOG_temp);
    chErr = calchStd(trialsECOG_temp);
    tIdx = t0 >= 0 & t0 <= ISI * nSTD(index);
    chMean = chMean(exampleChPFC, tIdx);
    chErr = chErr(exampleChPFC, tIdx);
    tTemp = t0(tIdx);

    mAxes(index, 1) = mSubplot(length(nSTD), 2, 2 * index - 1);
    hold on;
    y1 = chMean + chErr;
    y2 = chMean - chErr;
    fill([tTemp(:)', fliplr(tTemp(:)')], [y1(:)', fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
    plot(tTemp, chMean, "Color", "r", "LineWidth", 2);
    if index < length(nSTD)
        xticklabels('');
    end

    % TFR
    cwtres = abs(cat(1, dataCwtPFC(nSTDs == nSTD(index)).cwtres));
    cwtres = squeeze(mean(cwtres, 1));
    
    mAxes(index, 2) = mSubplot(length(nSTD), 2, 2 * index);
    imagesc("XData", tTemp, "YData", f, "CData", cwtres);
    set(gca, "YScale", "log");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
    if index < length(nSTD)
        xticklabels('');
    end

end
temp1 = get(mAxes(1, 2), "Position");
temp2 = get(mAxes(end, end), "Position");
cb = colorbar("Location", "west");
cb.Position = [temp1(1) + temp1(3) + 0.01, temp2(2), 0.01, temp1(2) - temp2(2) + temp1(4)];
cb.Label.String = 'Power';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.VerticalAlignment = 'bottom';
cb.Label.Rotation = -90;
colormap('jet');
scaleAxes(mAxes, "x", [0, ISI * max(nSTD)]);
scaleAxes(mAxes(:, 1), "y", "on", "symOpt", "max");
scaleAxes(mAxes(:, 2), "c", "on");
addLines2Axes(mAxes(:, 1), struct("X", num2cell(ISI * (1:max(nSTD) - 1)'), "width", 2, "color", "k"));
addLines2Axes(mAxes(:, 2), struct("X", num2cell(ISI * (1:max(nSTD) - 1)'), "width", 2, "color", "w"));

%% Prediction tuning
foi = 1000 / ISI + [-0.1, 0.1];

f = dataCwtAC(1).f;
X = 1:max(nSTD);
fIdx = arrayfun(@(x) dsearchn(f, x), foi);
fIdx = fIdx(2):fIdx(1);

% AC
[tuningMeanAC, tuningErrAC] = deal(zeros(length(X), 1));
for index = 1:length(X)
    temp = dataCwtAC(nSTDs >= X(index));
    tTemp = temp(1).t;
    tIdx = tTemp >= ISI * (X(index) - 1) & tTemp <= ISI * X(index);
    temp = arrayfun(@(x) x.cwtres(:, :, :, tIdx), temp, "UniformOutput", false);
    cwtres = cat(1, temp{:});
    cwtres = abs(cwtres);
    cwtres = squeeze(mean(cwtres(:, :, fIdx, :), [3, 4]));
    tuningMeanAC(index) = mean(cwtres);
    tuningErrAC(index) = SE(cwtres);
end

% PFC
[tuningMeanPFC, tuningErrPFC] = deal(zeros(length(X), 1));
for index = 1:length(X)
    temp = dataCwtPFC(nSTDs >= X(index));
    tTemp = temp(1).t;
    tIdx = tTemp >= ISI * (X(index) - 1) & tTemp <= ISI * X(index);
    temp = arrayfun(@(x) x.cwtres(:, :, :, tIdx), temp, "UniformOutput", false);
    cwtres = cat(1, temp{:});
    cwtres = abs(cwtres);
    cwtres = squeeze(mean(cwtres(:, :, fIdx, :), [3, 4]));
    tuningMeanPFC(index) = mean(cwtres);
    tuningErrPFC(index) = SE(cwtres);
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

if exist("temp_CC.mat", "file")
    load("temp_CC.mat");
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
    save("temp_CC.mat", "tuningMeanAC", "tuningMeanPFC", "tuningErrAC", "tuningErrPFC");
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
