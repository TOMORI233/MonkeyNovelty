ccc;

%% Settings
% XX
MONKEY = 'XX';
exampleChAC = 27;  % positive
exampleChPFC = 50; % positive, Figure 2C
exampleChAC_neg = 40;  % negative

%% Paths
RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_AC.mat' ]);
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);

RAWPATHsAC  = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

fRange = [0, 70]; % Hz
T = 10e3; % ms
step = 100; % ms
binSize = 100; % ms

% for tuning correlation
order_selected = 5:9;

ncmb = 20;

colors = {[0 0 0], [0.5, 0.5, 0.5], ...
          [0.96 0.5 0.2], [0.98 0.64 0.39], [0.99 0.76 0.58], [1 0.89 0.81], ...
          [0.98 0.8 0.81], [0.96 0.58 0.6], [0.95 0.42 0.44], [0.93 0.17 0.18]}';

%% Load
dataRawAC  = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs = unique([trialAll.stdNum])';
window = [0, max(nSTDs) * ISI];
t = window(1):1 / fs * 1000:window(2);

trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
channelsAC = 1:size(trialsECOG_AC{1}, 1);
channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

%% Save as MAT
mu.save("..\MAT Data\figure data\figure 2-XX.mat", "dataRawAC", "dataRawPFC", "nSTDs", "window", "t", "-v7.3");

%% Grand average
% AC
temp = arrayfun(@(x) mu.cutdata(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanAC = mu.calchMean(temp, "tail");
chErrAC = mu.calchFunc(@mu.se, temp, "tail");
[cwtresAC0, f, ~] = mu.cwt(chMeanAC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresAC0 = squeeze(cwtresAC0);

% PFC
temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), nSTDs, "UniformOutput", false);
temp = cat(1, temp{:});
chMeanPFC = mu.calchMean(temp, "tail");
chErrPFC = mu.calchFunc(@mu.se, temp, "tail");
[cwtresPFC0, ~, ~] = mu.cwt(chMeanPFC, fs, "outType", "power", "tPad", T / 1e3, "mode", "GPU");
cwtresPFC0 = squeeze(cwtresPFC0);

%% Smooth
[trialsECOG_stdNum_AC, trialsECOG_stdNum_PFC] = deal(cell(length(nSTDs), 1));
for nIndex = 1:length(nSTDs)
    trialsECOG_stdNum_AC{nIndex} = mu.cutdata(trialsECOG_AC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
    trialsECOG_stdNum_PFC{nIndex} = mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);

    if ~isempty(ncmb)
        temp = floor(length(trialsECOG_stdNum_AC{nIndex}) / ncmb);
        temp = mat2cell(trialsECOG_stdNum_AC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_AC{nIndex}) - ncmb * temp]);
        if length(temp{end}) < ncmb
            temp = temp(1:end - 1);
        end
        trialsECOG_stdNum_AC{nIndex} = cellfun(@mu.calchMean, temp, "UniformOutput", false);

        temp = floor(length(trialsECOG_stdNum_PFC{nIndex}) / ncmb);
        temp = mat2cell(trialsECOG_stdNum_PFC{nIndex}, [ncmb * ones(temp, 1); length(trialsECOG_stdNum_PFC{nIndex}) - ncmb * temp]);
        if length(temp{end}) < ncmb
            temp = temp(1:end - 1);
        end
        trialsECOG_stdNum_PFC{nIndex} = cellfun(@mu.calchMean, temp, "UniformOutput", false);
    end

end

%% Response aligned to onset of each std
% segment
[trialsECOG_single_AC, trialsECOG_single_PFC, ...
 waveMean_AC, waveSE_AC, waveMean_PFC, waveSE_PFC] = deal(cell(max(nSTDs), 1));
for nIndex = 1:max(nSTDs)
    if nIndex <= min(nSTDs)
        temp = mu.rowfun(@(x, y) mu.cutdata(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_AC, nSTDs, "UniformOutput", false);
        trialsECOG_single_AC{nIndex} = cat(1, temp{:});

        temp = mu.rowfun(@(x, y) mu.cutdata(x{1}, [0, y * ISI], [nIndex - 1, nIndex] * ISI), trialsECOG_stdNum_PFC, nSTDs, "UniformOutput", false);
        trialsECOG_single_PFC{nIndex} = cat(1, temp{:});
    else
        trialsECOG_single_AC{nIndex} = mu.cutdata(trialsECOG_stdNum_AC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
        trialsECOG_single_PFC{nIndex} = mu.cutdata(trialsECOG_stdNum_PFC{nSTDs == nIndex}, [0, nIndex * ISI], [nIndex - 1, nIndex] * ISI);
    end

    waveMean_AC{nIndex} = mu.calchMean(trialsECOG_single_AC{nIndex});
    waveSE_AC{nIndex} = mu.calchErr(trialsECOG_single_AC{nIndex});

    waveMean_PFC{nIndex} = mu.calchMean(trialsECOG_single_PFC{nIndex});
    waveSE_PFC{nIndex} = mu.calchErr(trialsECOG_single_PFC{nIndex});
end

chDataAC = struct("chMean", waveMean_AC, "chErr", waveSE_AC, "color", colors, "legend", compose('%d', (1:max(nSTDs))'));
chDataPFC = struct("chMean", waveMean_PFC, "chErr", waveSE_PFC, "color", colors, "legend", compose('%d', (1:max(nSTDs))'));

%% Prediction tuning - TFR
foi = fRanges;

% binned
edges = (order_selected(1) - 1:order_selected(end) - 1) * ISI;

tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;
[rhoAC, rhoPFC, pAC, pPFC, p_fit_AC, p_fit_PFC, res_pw_fBand] = deal(cell(length(foi), 1));

for fIndex = 1:length(foi)
    fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
    fIdx = fIdx(2):fIdx(1);

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    p_fit_AC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresAC, "UniformOutput", false);
    p_fit_PFC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx), x(tIdx), 1), cwtresPFC, "UniformOutput", false);

    [rhoAC{fIndex}, pAC{fIndex}] = mu.rowfun(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresAC);
    [rhoPFC{fIndex}, pPFC{fIndex}] = mu.rowfun(@(x) corr(x(tIdx)', t(tIdx)', "tail", "both", "type", "Spearman"), cwtresPFC);

    % vAC = rhoAC{fIndex};
    % vPFC = rhoPFC{fIndex};

    vAC = cellfun(@(x) x(1), p_fit_AC{fIndex});
    vPFC = cellfun(@(x) x(1), p_fit_PFC{fIndex});

    cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
    cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

    if fIndex == 1
        pwAC = cwtresAC;
        pwPFC = cwtresPFC;
    end

    res_pw_fBand{fIndex, 1} = [{cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} > 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} > 0, :)}; ...
                               {cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} < 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} < 0, :)}; ...
                               {cwtresAC(~fdr_bh(pAC{fIndex}, alphaVal, 'pdep'), :)}; ...
                               {cwtresPFC(~fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'), :)}];
    
end

save(['Prediction ', MONKEY, '.mat'], "res_pw_fBand", "t", "rhoAC", "rhoPFC", "pAC", "pPFC", "p_fit_AC", "p_fit_PFC", "tIdx");

%% Prediction tuning - RMS (example channels)
X = 1:max(nSTDs);
params = {"Color", [0, 0, 0], "LineWidth", 0.75, "CapSize", 3};

% AC_neg
windowTuning = [60, 120]; % ms
tuningAC = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuning), "UniformOutput", false), trialsECOG_single_AC, "UniformOutput", false);
tuningAC = cellfun(@(x) cat(2, x{:}), tuningAC, "UniformOutput", false);
tuningMeanAC = cellfun(@(x) mean(x, 2), tuningAC, "UniformOutput", false);
tuningErrAC  = cellfun(@(x) mu.se(x, 2), tuningAC, "UniformOutput", false);
tuningMeanAC = cat(2, tuningMeanAC{:});
tuningErrAC  = cat(2, tuningErrAC {:});

figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(X, tuningMeanAC(exampleChAC_neg, :), tuningErrAC(exampleChAC_neg, :), params{:});
xlim([0.5, max(X) + 0.5]);
ylim([0.2, 1]);
yticks(0.2:0.4:1);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2D RMS tuning.pdf', 80, 40);

% AC_pos
windowTuning = [190, 250]; % ms
tuningAC = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuning), "UniformOutput", false), trialsECOG_single_AC, "UniformOutput", false);
tuningAC = cellfun(@(x) cat(2, x{:}), tuningAC, "UniformOutput", false);
tuningMeanAC = cellfun(@(x) mean(x, 2), tuningAC, "UniformOutput", false);
tuningErrAC  = cellfun(@(x) mu.se(x, 2), tuningAC, "UniformOutput", false);
tuningMeanAC = cat(2, tuningMeanAC{:});
tuningErrAC  = cat(2, tuningErrAC {:});

figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(X, tuningMeanAC(exampleChAC, :), tuningErrAC(exampleChAC, :), params{:});
xlim([0.5, max(X) + 0.5]);
ylim([0.2, 0.6]);
yticks(0.2:0.2:0.6);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2E RMS tuning.pdf', 80, 40);

% PFC_pos
windowTuning = [0, 500]; % ms
tuningPFC = cellfun(@(x) cellfun(@(y) rms(y, 2), mu.cutdata(x, [0, ISI], windowTuning), "UniformOutput", false), trialsECOG_single_PFC, "UniformOutput", false);
tuningPFC = cellfun(@(x) cat(2, x{:}), tuningPFC, "UniformOutput", false);
tuningMeanPFC = cellfun(@(x) mean(x, 2), tuningPFC, "UniformOutput", false);
tuningErrPFC  = cellfun(@(x) mu.se(x, 2), tuningPFC, "UniformOutput", false);
tuningMeanPFC = cat(2, tuningMeanPFC{:});
tuningErrPFC  = cat(2, tuningErrPFC {:});

figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.6]);
errorbar(X, tuningMeanPFC(exampleChPFC, :), tuningErrPFC(exampleChPFC, :), params{:});
xlim([0.5, max(X) + 0.5]);
ylim([0.15, 0.3]);
yticks(0.15:0.05:0.3);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2F RMS tuning.pdf', 80, 40);

%% Wave & TFR (example channels)
% AC - neg
Fig = mu_plotTFR(cwtresAC0, f, window, "Channels", exampleChAC_neg, "GridSize", [1, 1]);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 1, "color", "w", "style", "-"));
mu.addLines(struct("Y", 1000/ISI, "width", 1, "color", "w", "style", "-"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
mu.colorbar;
clim([0, 0.2]);
xticks(0:2*ISI:max(nSTDs)*ISI);
temp = compose('%d', (0:2*ISI:max(nSTDs)*ISI) / 1e3);
xticklabels(temp);
yticks(2.^(-1:2:5));
title('');
set(gca, "YMinorTick", "off");
mu.setAxes(gca, "default", "FontWeight", "normal");
close(Fig);
ax = mu.subplot(1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(t, chMeanAC(exampleChAC_neg, :), chErrAC(exampleChAC_neg, :), "Color", [0, 0, 0]);
plot(t, chMeanAC(exampleChAC_neg, :), "Color", [0, 0, 0], "LineWidth", 0.75);
ylim([-1, inf]);
yticks(-1:1);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 0.5, "color", [0, 0, 0]));
mu.setAxes(ax, "default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2A.pdf', 100, 80);

Fig = mu_plotWaveArray(rmfield(chDataAC, "chErr"), [0, ISI], "Channels", exampleChAC_neg, "GridSize", [1, 1], "LineWidth", 0.5);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
mu.setAxes("default");
ylim([-1, inf]);
yticks(-1:1);
xticks([0, 250, 500]);
title('');
close(Fig);
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2D Wave.pdf', 80, 40);

% AC - pos
Fig = mu_plotTFR(cwtresAC0, f, window, "Channels", exampleChAC, "GridSize", [1, 1]);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 1, "color", "w", "style", "-"));
mu.addLines(struct("Y", 1000/ISI, "width", 1, "color", "w", "style", "-"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
mu.colorbar;
clim([0, 0.32]);
xticks(0:2*ISI:max(nSTDs)*ISI);
temp = compose('%d', (0:2*ISI:max(nSTDs)*ISI) / 1e3);
xticklabels(temp);
yticks(2.^(-1:2:5));
title('');
set(gca, "YMinorTick", "off");
mu.setAxes(gca, "default", "FontWeight", "normal");
close(Fig);
ax = mu.subplot(1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(t, chMeanAC(exampleChAC, :), chErrAC(exampleChAC, :), "Color", [0, 0, 0]);
plot(t, chMeanAC(exampleChAC, :), "Color", [0, 0, 0], "LineWidth", 0.75);
ylim([-1, inf]);
yticks([-1, 0, 1]);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 0.5, "color", [0, 0, 0]));
mu.setAxes(ax, "default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2B.pdf', 100, 80);

Fig = mu_plotWaveArray(rmfield(chDataAC, "chErr"), [0, ISI], "Channels", exampleChAC, "GridSize", [1, 1], "LineWidth", 0.5);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
mu.setAxes("default");
ylim([-1, inf]);
yticks([-1, 0, 1]);
xticks([0, 250, 500]);
title('');
close(Fig);
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2E Wave.pdf', 80, 40);

% PFC - pos
Fig = mu_plotTFR(cwtresPFC0, f, window, "Channels", exampleChPFC, "GridSize", [1, 1]);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 1, "color", "w", "style", "-"));
mu.addLines(struct("Y", 1000/ISI, "width", 1, "color", "w", "style", "-"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
mu.colorbar;
clim([0, 5.5e-2]);
xticks(0:2*ISI:max(nSTDs)*ISI);
temp = compose('%d', (0:2*ISI:max(nSTDs)*ISI) / 1e3);
xticklabels(temp);
yticks(2.^(-1:2:5));
title('');
set(gca, "YMinorTick", "off");
mu.setAxes(gca, "default", "FontWeight", "normal");
close(Fig);
ax = mu.subplot(1, 1, 1, "nSize", [0.8, 0.3], "alignment", "center-top", "padding_bottom", 0.2);
mu.addWaveError(t, chMeanPFC(exampleChPFC, :), chErrPFC(exampleChPFC, :), "Color", [0, 0, 0]);
plot(t, chMeanPFC(exampleChPFC, :), "Color", [0, 0, 0], "LineWidth", 0.75);
ylim([-.3, .3]);
yticks([-.3, 0, .3]);
ax.XAxis.Visible = 'off';
mu.addLines(ax, struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 0.5, "color", [0, 0, 0]));
mu.setAxes(ax, "default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2C.pdf', 100, 80);

Fig = mu_plotWaveArray(rmfield(chDataPFC, "chErr"), [0, ISI], "Channels", exampleChPFC, "GridSize", [1, 1], "LineWidth", 0.5);
ax = gca;
figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
mu.copyaxes(ax, gca);
mu.setAxes("default");
yticks([-0.2, 0, 0.2]);
xticks([0, 250, 500]);
title('');
close(Fig);
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2F Wave.pdf', 80, 40);

%% TFR fit
colors = {[153, 103, 167], [159, 37, 114], [18, 169, 82]};
colors = cellfun(@(x) x./255, colors, "UniformOutput", false);

% Figure 2G
scaleFactor = 1e2;

figure;
mu.subplot(1, 1, 1, "nSize", [0.6, 0.8]);
hold on;
plot(t, scaleFactor * pwAC(exampleChAC_neg, :), "Color", colors{1}, "LineWidth", 0.75);
plot(t, scaleFactor * pwAC(exampleChAC, :)    , "Color", colors{2}, "LineWidth", 0.75);
plot(t, scaleFactor * pwPFC(exampleChPFC, :)  , "Color", colors{3}, "LineWidth", 0.75);
tTemp = t(tIdx);
plot(tTemp, scaleFactor * polyval(p_fit_AC{1}{exampleChAC_neg}, tTemp), "Color", colors{1}, "LineWidth", 0.75, "LineStyle", "--");
plot(tTemp, scaleFactor * polyval(p_fit_AC{1}{exampleChAC}, tTemp)    , "Color", colors{2}, "LineWidth", 0.75, "LineStyle", "--");
plot(tTemp, scaleFactor * polyval(p_fit_PFC{1}{exampleChPFC}, tTemp)  , "Color", colors{3}, "LineWidth", 0.75, "LineStyle", "--");
yRange = ylim(gca);
plot(ISI * [order_selected(1) - 1, order_selected(end)], ones(1, 2) * yRange(1) + diff(yRange) * 0.01, "Color", [0.99 0.73 0.2], "LineWidth", 2);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs) - 1)'), "width", 0.5, "color", [0, 0, 0]));
xlim([0, ISI * order_selected(end)]);
xticks(0:1e3:4e3);
temp = compose('%d', 0:4);
xticklabels(temp);
mu.setAxes("default");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 2G.pdf', 100, 50);
