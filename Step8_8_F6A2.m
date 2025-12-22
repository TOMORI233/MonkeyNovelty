ccc;

%% Settings
% CC
% MONKEY = 'CC';
% exampleChAC = 1;
% exampleChPFC = 22;
% exampleChAC_neg = 40;  % negative
% exampleChPFC_neg = 32; % negative
% posIndex = [1, 2];

% XX
MONKEY = 'XX';
exampleChAC = 27;  % positive
exampleChPFC = 47; % positive
exampleChAC_neg = 40;  % negative
exampleChPFC_neg = 32; % negative

%% Paths
RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Passive\**\Prediction Data_AC.mat' ]);
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Passive\**\Prediction Data_PFC.mat']);

RAWPATHsAC  = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

fRange = [0, 70]; % Hz
T = 10e3; % ms

% for tuning correlation
order_selected = 5:9;

ncmb = 20;

%% Load
load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs = unique([trialAll.stdNum])';
window = [0, max(nSTDs) * ISI];
t = window(1):1 / fs * 1000:window(2);

dataRawAC = cellfun(@load, RAWPATHsAC);
dataRawPFC = cellfun(@load, RAWPATHsPFC);

trialAll = cat(1, dataRawAC.trialAll);
trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
channelsAC = 1:size(trialsECOG_AC{1}, 1);
channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

colors = {[0 0 0], [0.5, 0.5, 0.5], ...
          [0.96 0.5 0.2], [0.98 0.64 0.39], [0.99 0.76 0.58], [1 0.89 0.81], ...
          [0.98 0.8 0.81], [0.96 0.58 0.6], [0.95 0.42 0.44], [0.93 0.17 0.18]}';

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

%% Prediction tuning - TFR
foi = fRanges;

% binned
% edges = (order_selected(1) - 1) * ISI:step:order_selected(2) * ISI - binSize;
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

    res_pw_fBand{fIndex, 1} = [{cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} > 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} > 0, :)}; ...
                               {cwtresAC(fdr_bh(pAC{fIndex}, alphaVal, 'pdep') & rhoAC{fIndex} < 0, :)}; ...
                               {cwtresPFC(fdr_bh(pPFC{fIndex}, alphaVal, 'pdep') & rhoPFC{fIndex} < 0, :)}; ...
                               {cwtresAC(~fdr_bh(pAC{fIndex}, alphaVal, 'pdep'), :)}; ...
                               {cwtresPFC(~fdr_bh(pPFC{fIndex}, alphaVal, 'pdep'), :)}];
    
end

save(['Prediction Passive ', MONKEY, '.mat'], "res_pw_fBand", "t", "rhoAC", "rhoPFC", "pAC", "pPFC", "p_fit_AC", "p_fit_PFC", "tIdx");

%% Plot example channel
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
xticks(0:1e3:5e3);
temp = compose('%d', (0:1e3:5e3) / 1e3);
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
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 6A-2.pdf', 100, 80);
