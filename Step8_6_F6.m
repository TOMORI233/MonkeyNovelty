%%% Figure 6
% Active vs passive repetition-related and deviance-related responses.
%
% Structure:
%   1) Compute/load all data needed for Figure 6A-G
%   2) Draw all panels
%   3) Save one independent MAT file per panel for Zenodo
%
% Notes:
%   - No local functions.
%   - Heavy passive prediction bootstrap is cached in:
%       ..\MAT Data\figure data\Prediction Passive XX.mat
%       ..\MAT Data\figure data\Prediction Passive CC.mat
%   - Passive PE CBPT/stat summaries are cached in:
%       ..\MAT Data\figure data\PE XX passive.mat
%       ..\MAT Data\figure data\PE CC passive.mat
%   - Active prediction/PE summaries are read from upstream scripts:
%       Prediction XX.mat, Prediction CC.mat, PE XX.mat, PE CC.mat

ccc;

%% ========================================================================
% Settings
%% ========================================================================
run("private\plotConfig.m");

alphaVal = 0.05;
scaleFactor = 1e2;

MONKEYs = ["XX", "CC"];
monkeyLabels = ["X", "C"];

% Figure 6A example
exampleChPFC_F6A = 47; % monkey X, PFC

% Figure 6E examples, passive deviance responses
exampleChAC_F6E = 38;  % monkey X, AC
exampleChPFC_F6E = 47; % monkey X, PFC

% Passive prediction examples used in the original scripts
exampleChPFC_passive = containers.Map({'XX', 'CC'}, {47, 22});

fRange = [0, 70]; % Hz
Tpad_ms = 10e3;

order_selected = 5:9;
nbootstrap = 1e3;

windowStat = [0, 350];

colorsRatio = {[35 71 153], [244 179 179], [240 133 25], [233 90 111], [230 33 41]};
colorsRatio = cellfun(@(x) x / 255, colorsRatio, "UniformOutput", false);

colorsArea = {[0.53 0.16 0.55], [0.3 0.72 0.28]}; % AC, PFC

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Figure_06");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% ========================================================================
% 1) Compute Figure 6A behavioral PFC TFR, monkey X
%% ========================================================================
MONKEY = 'XX';
RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Active\**\Prediction Data_PFC.mat']);
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

load(RAWPATHsPFC{1}, "trialAll", "ISI", "windowP", "fs");
nSTDs_active = unique([trialAll.stdNum])';
window_active = [0, max(nSTDs_active) * ISI];
t_active = window_active(1):1 / fs * 1000:window_active(2);

dataRawPFC = cellfun(@load, RAWPATHsPFC);
trialAll = cat(1, dataRawPFC.trialAll);
trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);

temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), ...
    nSTDs_active, "UniformOutput", false);
temp = cat(1, temp{:});

chMeanPFC_active = mu.calchMean(temp, "tail");
chErrPFC_active = mu.calchFunc(@mu.se, temp, "tail");
[cwtresPFC0_active, f_active, ~] = mu.cwt(chMeanPFC_active, fs, ...
    "outType", "amp", "tPad", Tpad_ms / 1e3, "mode", "GPU");
cwtresPFC0_active = squeeze(cwtresPFC0_active);

F6A_active = struct();
F6A_active.MONKEY = "XX";
F6A_active.monkeyLabel = "X";
F6A_active.area = "PFC";
F6A_active.channel = exampleChPFC_F6A;
F6A_active.condition = "Behavioral";
F6A_active.t_ms = t_active(:);
F6A_active.f_Hz = f_active(:);
F6A_active.window_ms = window_active;
F6A_active.ISI_ms = ISI;
F6A_active.nSTDs = nSTDs_active;
F6A_active.chMean = chMeanPFC_active(exampleChPFC_F6A, :).';
F6A_active.chErr = chErrPFC_active(exampleChPFC_F6A, :).';
F6A_active.tfrMagnitude = squeeze(cwtresPFC0_active(exampleChPFC_F6A, :, :));
F6A_active.cLim = [0, 0.07];

%% ========================================================================
% 2) Compute passive prediction data for XX and CC
%% ========================================================================
PassivePred = struct([]);

for mIndex = 1:numel(MONKEYs)

    MONKEY = char(MONKEYs(mIndex));
    monkeyLabel = monkeyLabels(mIndex);

    RAWPATHsAC  = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Passive\**\Prediction Data_AC.mat']);
    RAWPATHsPFC = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Passive\**\Prediction Data_PFC.mat']);

    RAWPATHsAC  = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC,  "UniformOutput", false);
    RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

    load(RAWPATHsAC{1}, "trialAll", "ISI", "windowP", "fs");
    nSTDs = unique([trialAll.stdNum])';
    window = [0, max(nSTDs) * ISI];
    t = window(1):1 / fs * 1000:window(2);
    windowSlope = [order_selected(1) - 1, order_selected(end)] * ISI;

    dataRawAC = cellfun(@load, RAWPATHsAC);
    dataRawPFC = cellfun(@load, RAWPATHsPFC);

    trialAll = cat(1, dataRawAC.trialAll);
    trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
    trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);

    channelsAC = 1:size(trialsECOG_AC{1}, 1);
    channelsPFC = 1:size(trialsECOG_PFC{1}, 1);

    [trialsECOG_AC_bs, trialsECOG_PFC_bs] = deal(cell(numel(nSTDs), 1));
    for nIndex = 1:numel(nSTDs)
        trialsECOG_AC_bs{nIndex} = mu.cutdata(trialsECOG_AC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
        trialsECOG_PFC_bs{nIndex} = mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == nSTDs(nIndex)), windowP, [0, ISI * nSTDs(nIndex)]);
    end

    %% Grand average, passive
    temp = arrayfun(@(x) mu.cutdata(trialsECOG_AC([trialAll.stdNum] == x), windowP, [0, ISI * x]), ...
        nSTDs, "UniformOutput", false);
    temp = cat(1, temp{:});
    chMeanAC = mu.calchMean(temp, "tail");
    chErrAC = mu.calchFunc(@mu.se, temp, "tail");
    [cwtresAC0, f, ~] = mu.cwt(chMeanAC, fs, "outType", "amp", "tPad", Tpad_ms / 1e3, "mode", "GPU");
    cwtresAC0 = squeeze(cwtresAC0);

    temp = arrayfun(@(x) mu.cutdata(trialsECOG_PFC([trialAll.stdNum] == x), windowP, [0, ISI * x]), ...
        nSTDs, "UniformOutput", false);
    temp = cat(1, temp{:});
    chMeanPFC = mu.calchMean(temp, "tail");
    chErrPFC = mu.calchFunc(@mu.se, temp, "tail");
    [cwtresPFC0, ~, ~] = mu.cwt(chMeanPFC, fs, "outType", "amp", "tPad", Tpad_ms / 1e3, "mode", "GPU");
    cwtresPFC0 = squeeze(cwtresPFC0);

    %% 1.8-2.2 Hz magnitude slope
    foi = fRanges;
    tIdx = t >= (order_selected(1) - 1) * ISI & t < order_selected(end) * ISI;

    p_fit_AC = cell(length(foi), 1);
    p_fit_PFC = cell(length(foi), 1);

    for fIndex = 1:length(foi)
        fIdx = arrayfun(@(x) dsearchn(f, x), foi{fIndex});
        fIdx = fIdx(2):fIdx(1);

        cwtresAC = squeeze(mean(cwtresAC0(:, fIdx, :), 2));
        cwtresPFC = squeeze(mean(cwtresPFC0(:, fIdx, :), 2));

        p_fit_AC{fIndex, 1}  = mu.rowfun(@(x) polyfit(t(tIdx) * 1e-3, x(tIdx), 1), cwtresAC,  "UniformOutput", false);
        p_fit_PFC{fIndex, 1} = mu.rowfun(@(x) polyfit(t(tIdx) * 1e-3, x(tIdx), 1), cwtresPFC, "UniformOutput", false);

        if fIndex == 1
            pwAC = cwtresAC;
            pwPFC = cwtresPFC;
        end
    end

    %% Bootstrap cache for passive slope significance
    cachePath = fullfile("..", "MAT Data", "figure data", sprintf("Prediction Passive %s.mat", MONKEY));
    reuseBootstrap = false;

    if exist(cachePath, "file")
        cache = load(cachePath);
        if isfield(cache, "slopeAC_bs") && isfield(cache, "slopePFC_bs") && ...
           size(cache.slopeAC_bs, 1) == numel(channelsAC) && ...
           size(cache.slopePFC_bs, 1) == numel(channelsPFC) && ...
           size(cache.slopeAC_bs, 2) == nbootstrap && ...
           size(cache.slopePFC_bs, 2) == nbootstrap
            slopeAC_bs = cache.slopeAC_bs;
            slopePFC_bs = cache.slopePFC_bs;
            reuseBootstrap = true;
        end
    end

    if ~reuseBootstrap
        [slopeAC_bs, slopePFC_bs] = deal(nan(numel(channelsAC), nbootstrap));
        for bootIndex = 1:nbootstrap
            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_AC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopeAC_bs(:, bootIndex) = calSlope(temp, fs, t, fRanges{1}, windowSlope);

            temp = cellfun(@(x) x(randi(numel(x), 1, numel(x))), trialsECOG_PFC_bs, "UniformOutput", false);
            temp = cat(1, temp{:});
            slopePFC_bs(:, bootIndex) = calSlope(temp, fs, t, fRanges{1}, windowSlope);
        end
    end

    slopeAC  = cellfun(@(x) x(1), p_fit_AC{1});
    slopePFC = cellfun(@(x) x(1), p_fit_PFC{1});

    pSlopeAC = min(1, 2 * min(sum(slopeAC_bs > 0, 2),  sum(slopeAC_bs < 0, 2))  / size(slopeAC_bs, 2));
    pSlopePFC = min(1, 2 * min(sum(slopePFC_bs > 0, 2), sum(slopePFC_bs < 0, 2)) / size(slopePFC_bs, 2));

    isSigSlopeAC = pSlopeAC < alphaVal;
    isSigSlopePFC = pSlopePFC < alphaVal;

    slopeInfo = struct();
    slopeInfo.figure = "Figure 6";
    slopeInfo.panels = ["A", "B", "C", "D"];
    slopeInfo.monkeyCode = string(MONKEY);
    slopeInfo.monkeyLabel = monkeyLabel;
    slopeInfo.condition = "Passive";
    slopeInfo.ISI_ms = ISI;
    slopeInfo.freqBand_Hz = fRanges{1};
    slopeInfo.orderSelected = order_selected;
    slopeInfo.windowSlope_ms = windowSlope;
    slopeInfo.nbootstrap = nbootstrap;
    slopeInfo.alpha = alphaVal;
    slopeInfo.pValueType = "two-tailed bootstrap p = 2 * min(P(slope <= 0), P(slope >= 0))";
    slopeInfo.rawUnit = "magnitude slope, s^-1";
    slopeInfo.displayUnit = "magnitude slope, x10^-2 s^-1";

    save(cachePath, ...
        "t", "f", "tIdx", ...
        "slopeAC", "slopePFC", ...
        "pSlopeAC", "pSlopePFC", ...
        "isSigSlopeAC", "isSigSlopePFC", ...
        "slopeAC_bs", "slopePFC_bs", ...
        "p_fit_AC", "p_fit_PFC", ...
        "pwAC", "pwPFC", ...
        "slopeInfo", "-v7.3");

    PassivePred(mIndex).MONKEY = string(MONKEY);
    PassivePred(mIndex).monkeyLabel = monkeyLabel;
    PassivePred(mIndex).t_ms = t(:);
    PassivePred(mIndex).f_Hz = f(:);
    PassivePred(mIndex).window_ms = window;
    PassivePred(mIndex).ISI_ms = ISI;
    PassivePred(mIndex).nSTDs = nSTDs;
    PassivePred(mIndex).freqBand_Hz = fRanges{1};
    PassivePred(mIndex).fitOrders = order_selected;
    PassivePred(mIndex).slopeAC = slopeAC(:);
    PassivePred(mIndex).slopePFC = slopePFC(:);
    PassivePred(mIndex).pSlopeAC = pSlopeAC(:);
    PassivePred(mIndex).pSlopePFC = pSlopePFC(:);
    PassivePred(mIndex).isSigSlopeAC = isSigSlopeAC(:);
    PassivePred(mIndex).isSigSlopePFC = isSigSlopePFC(:);
    PassivePred(mIndex).slopeAC_bs = slopeAC_bs;
    PassivePred(mIndex).slopePFC_bs = slopePFC_bs;
    PassivePred(mIndex).chMeanPFC_example = chMeanPFC(exampleChPFC_passive(MONKEY), :).';
    PassivePred(mIndex).chErrPFC_example = chErrPFC(exampleChPFC_passive(MONKEY), :).';
    PassivePred(mIndex).exampleChPFC = exampleChPFC_passive(MONKEY);
    PassivePred(mIndex).cwtresPFC0_example = squeeze(cwtresPFC0(exampleChPFC_passive(MONKEY), :, :));
end

%% ========================================================================
% 3) Load active prediction slope data and prepare slope summaries
%% ========================================================================
dataA_CC = load("..\MAT Data\figure data\Prediction CC.mat");
dataA_XX = load("..\MAT Data\figure data\Prediction XX.mat");

if isfield(dataA_CC, "slopeAC")
    vA_CC_AC_raw = dataA_CC.slopeAC(:);
else
    vA_CC_AC_raw = cellfun(@(x) x(1), dataA_CC.p_fit_AC{1});
end
if isfield(dataA_CC, "slopePFC")
    vA_CC_PFC_raw = dataA_CC.slopePFC(:);
else
    vA_CC_PFC_raw = cellfun(@(x) x(1), dataA_CC.p_fit_PFC{1});
end
if isfield(dataA_XX, "slopeAC")
    vA_XX_AC_raw = dataA_XX.slopeAC(:);
else
    vA_XX_AC_raw = cellfun(@(x) x(1), dataA_XX.p_fit_AC{1});
end
if isfield(dataA_XX, "slopePFC")
    vA_XX_PFC_raw = dataA_XX.slopePFC(:);
else
    vA_XX_PFC_raw = cellfun(@(x) x(1), dataA_XX.p_fit_PFC{1});
end

vP_XX_AC_raw = PassivePred(1).slopeAC(:);
vP_XX_PFC_raw = PassivePred(1).slopePFC(:);
vP_CC_AC_raw = PassivePred(2).slopeAC(:);
vP_CC_PFC_raw = PassivePred(2).slopePFC(:);

vA_CC_AC = scaleFactor * vA_CC_AC_raw;
vA_CC_PFC = scaleFactor * vA_CC_PFC_raw;
vA_XX_AC = scaleFactor * vA_XX_AC_raw;
vA_XX_PFC = scaleFactor * vA_XX_PFC_raw;

vP_CC_AC = scaleFactor * vP_CC_AC_raw;
vP_CC_PFC = scaleFactor * vP_CC_PFC_raw;
vP_XX_AC = scaleFactor * vP_XX_AC_raw;
vP_XX_PFC = scaleFactor * vP_XX_PFC_raw;

if isfield(dataA_CC, "pSlopeAC")
    pA_CC_AC = dataA_CC.pSlopeAC(:);
else
    nbs = size(dataA_CC.slopeAC_bs, 2);
    pA_CC_AC = min(1, 2 * min(sum(dataA_CC.slopeAC_bs > 0, 2), sum(dataA_CC.slopeAC_bs < 0, 2)) / nbs);
end
if isfield(dataA_CC, "pSlopePFC")
    pA_CC_PFC = dataA_CC.pSlopePFC(:);
else
    nbs = size(dataA_CC.slopePFC_bs, 2);
    pA_CC_PFC = min(1, 2 * min(sum(dataA_CC.slopePFC_bs > 0, 2), sum(dataA_CC.slopePFC_bs < 0, 2)) / nbs);
end
if isfield(dataA_XX, "pSlopeAC")
    pA_XX_AC = dataA_XX.pSlopeAC(:);
else
    nbs = size(dataA_XX.slopeAC_bs, 2);
    pA_XX_AC = min(1, 2 * min(sum(dataA_XX.slopeAC_bs > 0, 2), sum(dataA_XX.slopeAC_bs < 0, 2)) / nbs);
end
if isfield(dataA_XX, "pSlopePFC")
    pA_XX_PFC = dataA_XX.pSlopePFC(:);
else
    nbs = size(dataA_XX.slopePFC_bs, 2);
    pA_XX_PFC = min(1, 2 * min(sum(dataA_XX.slopePFC_bs > 0, 2), sum(dataA_XX.slopePFC_bs < 0, 2)) / nbs);
end

pP_XX_AC = PassivePred(1).pSlopeAC(:);
pP_XX_PFC = PassivePred(1).pSlopePFC(:);
pP_CC_AC = PassivePred(2).pSlopeAC(:);
pP_CC_PFC = PassivePred(2).pSlopePFC(:);

%% Statistics for Figure 6C
AC_P_CC = vP_CC_AC(CC_chs2AvgAC);
AC_P_XX = vP_XX_AC(XX_chs2AvgAC);
AC_A_CC = vA_CC_AC(CC_chs2AvgAC);
AC_A_XX = vA_XX_AC(XX_chs2AvgAC);

AC_P = [AC_P_CC(:); AC_P_XX(:)];
AC_A = [AC_A_CC(:); AC_A_XX(:)];
Monkey_AC = [repmat("C", numel(AC_P_CC), 1); repmat("X", numel(AC_P_XX), 1)];

valid = ~isnan(AC_P) & ~isnan(AC_A);
AC_P = AC_P(valid);
AC_A = AC_A(valid);
Monkey_AC = categorical(Monkey_AC(valid));

tblAC = table(AC_P, AC_A, Monkey_AC, 'VariableNames', {'Passive', 'Behavioral', 'Monkey'});
within = table(categorical(["Passive"; "Behavioral"]), 'VariableNames', {'Context'});
rmAC = fitrm(tblAC, 'Passive-Behavioral ~ Monkey', 'WithinDesign', within);
ranovatbl_AC = ranova(rmAC, 'WithinModel', 'Context');

rowNames = string(ranovatbl_AC.Properties.RowNames);
idxContext = find(rowNames == "(Intercept):Context", 1);
idxError = find(rowNames == "Error(Context)", 1);

F_context_AC = ranovatbl_AC.F(idxContext);
p_context_AC = ranovatbl_AC.pValue(idxContext);
df1_context_AC = ranovatbl_AC.DF(idxContext);
df2_context_AC = ranovatbl_AC.DF(idxError);
eta2p_context_AC = ranovatbl_AC.SumSq(idxContext) / ...
    (ranovatbl_AC.SumSq(idxContext) + ranovatbl_AC.SumSq(idxError));

PFC_P_CC = vP_CC_PFC(CC_chs2AvgPFC);
PFC_P_XX = vP_XX_PFC(XX_chs2AvgPFC);
PFC_A_CC = vA_CC_PFC(CC_chs2AvgPFC);
PFC_A_XX = vA_XX_PFC(XX_chs2AvgPFC);

PFC_P = [PFC_P_CC(:); PFC_P_XX(:)];
PFC_A = [PFC_A_CC(:); PFC_A_XX(:)];
Monkey_PFC = [repmat("C", numel(PFC_P_CC), 1); repmat("X", numel(PFC_P_XX), 1)];

valid = ~isnan(PFC_P) & ~isnan(PFC_A);
PFC_P = PFC_P(valid);
PFC_A = PFC_A(valid);
Monkey_PFC = categorical(Monkey_PFC(valid));

tblPFC = table(PFC_P, PFC_A, Monkey_PFC, 'VariableNames', {'Passive', 'Behavioral', 'Monkey'});
rmPFC = fitrm(tblPFC, 'Passive-Behavioral ~ Monkey', 'WithinDesign', within);
ranovatbl_PFC = ranova(rmPFC, 'WithinModel', 'Context');

rowNames = string(ranovatbl_PFC.Properties.RowNames);
idxContext = find(rowNames == "(Intercept):Context", 1);
idxError = find(rowNames == "Error(Context)", 1);

F_context_PFC = ranovatbl_PFC.F(idxContext);
p_context_PFC = ranovatbl_PFC.pValue(idxContext);
df1_context_PFC = ranovatbl_PFC.DF(idxContext);
df2_context_PFC = ranovatbl_PFC.DF(idxError);
eta2p_context_PFC = ranovatbl_PFC.SumSq(idxContext) / ...
    (ranovatbl_PFC.SumSq(idxContext) + ranovatbl_PFC.SumSq(idxError));

%% Figure 6D enhancement/suppression proportions
% Build labeled channel-level tables before excluding missing or exactly zero
% slopes. This preserves the monkey/channel pairing of every candidate
% replicate and records explicitly which rows contribute to Figure 6D.
channelAC = [CC_chs2AvgAC(:); XX_chs2AvgAC(:)];
monkeyAC = [repmat("C", numel(CC_chs2AvgAC), 1); repmat("X", numel(XX_chs2AvgAC), 1)];
sBeh_AC_raw_all = [vA_CC_AC_raw(CC_chs2AvgAC(:)); vA_XX_AC_raw(XX_chs2AvgAC(:))];
sPas_AC_raw_all = [vP_CC_AC_raw(CC_chs2AvgAC(:)); vP_XX_AC_raw(XX_chs2AvgAC(:))];
pBeh_AC_all = [pA_CC_AC(CC_chs2AvgAC(:)); pA_XX_AC(XX_chs2AvgAC(:))];
pPas_AC_all = [pP_CC_AC(CC_chs2AvgAC(:)); pP_XX_AC(XX_chs2AvgAC(:))];
validAC = isfinite(sBeh_AC_raw_all) & isfinite(sPas_AC_raw_all) & ...
          sBeh_AC_raw_all ~= 0 & sPas_AC_raw_all ~= 0;

classificationBehavioralAC = repmat("Not included", numel(channelAC), 1);
classificationPassiveAC = repmat("Not included", numel(channelAC), 1);
classificationBehavioralAC(validAC & sBeh_AC_raw_all > 0) = "Enhancement";
classificationBehavioralAC(validAC & sBeh_AC_raw_all < 0) = "Suppression";
classificationPassiveAC(validAC & sPas_AC_raw_all > 0) = "Enhancement";
classificationPassiveAC(validAC & sPas_AC_raw_all < 0) = "Suppression";

T_Fig6D_AC = table( ...
    repmat("AC", numel(channelAC), 1), ...
    monkeyAC, ...
    channelAC, ...
    sBeh_AC_raw_all, ...
    sPas_AC_raw_all, ...
    scaleFactor * sBeh_AC_raw_all, ...
    scaleFactor * sPas_AC_raw_all, ...
    pBeh_AC_all, ...
    pPas_AC_all, ...
    classificationBehavioralAC, ...
    classificationPassiveAC, ...
    validAC, ...
    'VariableNames', ...
    {'area', 'monkey', 'channel', 'slopeBehavioral', 'slopePassive', ...
     'slopeBehavioral_display', 'slopePassive_display', ...
     'pBootstrapBehavioral', 'pBootstrapPassive', ...
     'classificationBehavioral', 'classificationPassive', ...
     'includedInPanel'} ...
);

channelPFC = [CC_chs2AvgPFC(:); XX_chs2AvgPFC(:)];
monkeyPFC = [repmat("C", numel(CC_chs2AvgPFC), 1); repmat("X", numel(XX_chs2AvgPFC), 1)];
sBeh_PFC_raw_all = [vA_CC_PFC_raw(CC_chs2AvgPFC(:)); vA_XX_PFC_raw(XX_chs2AvgPFC(:))];
sPas_PFC_raw_all = [vP_CC_PFC_raw(CC_chs2AvgPFC(:)); vP_XX_PFC_raw(XX_chs2AvgPFC(:))];
pBeh_PFC_all = [pA_CC_PFC(CC_chs2AvgPFC(:)); pA_XX_PFC(XX_chs2AvgPFC(:))];
pPas_PFC_all = [pP_CC_PFC(CC_chs2AvgPFC(:)); pP_XX_PFC(XX_chs2AvgPFC(:))];
validPFC = isfinite(sBeh_PFC_raw_all) & isfinite(sPas_PFC_raw_all) & ...
           sBeh_PFC_raw_all ~= 0 & sPas_PFC_raw_all ~= 0;

classificationBehavioralPFC = repmat("Not included", numel(channelPFC), 1);
classificationPassivePFC = repmat("Not included", numel(channelPFC), 1);
classificationBehavioralPFC(validPFC & sBeh_PFC_raw_all > 0) = "Enhancement";
classificationBehavioralPFC(validPFC & sBeh_PFC_raw_all < 0) = "Suppression";
classificationPassivePFC(validPFC & sPas_PFC_raw_all > 0) = "Enhancement";
classificationPassivePFC(validPFC & sPas_PFC_raw_all < 0) = "Suppression";

T_Fig6D_PFC = table( ...
    repmat("PFC", numel(channelPFC), 1), ...
    monkeyPFC, ...
    channelPFC, ...
    sBeh_PFC_raw_all, ...
    sPas_PFC_raw_all, ...
    scaleFactor * sBeh_PFC_raw_all, ...
    scaleFactor * sPas_PFC_raw_all, ...
    pBeh_PFC_all, ...
    pPas_PFC_all, ...
    classificationBehavioralPFC, ...
    classificationPassivePFC, ...
    validPFC, ...
    'VariableNames', ...
    {'area', 'monkey', 'channel', 'slopeBehavioral', 'slopePassive', ...
     'slopeBehavioral_display', 'slopePassive_display', ...
     'pBootstrapBehavioral', 'pBootstrapPassive', ...
     'classificationBehavioral', 'classificationPassive', ...
     'includedInPanel'} ...
);

sBeh_AC = sBeh_AC_raw_all(validAC);
sPas_AC = sPas_AC_raw_all(validAC);
sBeh_PFC = sBeh_PFC_raw_all(validPFC);
sPas_PFC = sPas_PFC_raw_all(validPFC);

enhBeh_AC = sBeh_AC > 0;
enhPas_AC = sPas_AC > 0;
enhBeh_PFC = sBeh_PFC > 0;
enhPas_PFC = sPas_PFC > 0;

propAC = [mean(~enhBeh_AC) * 100, mean(enhBeh_AC) * 100; ...
          mean(~enhPas_AC) * 100, mean(enhPas_AC) * 100];
propPFC = [mean(~enhBeh_PFC) * 100, mean(enhBeh_PFC) * 100; ...
           mean(~enhPas_PFC) * 100, mean(enhPas_PFC) * 100];

bAC = sum(enhBeh_AC == 1 & enhPas_AC == 0);
cAC = sum(enhBeh_AC == 0 & enhPas_AC == 1);
nAC_discordant = bAC + cAC;
if nAC_discordant == 0
    pMcNemar_AC = 1;
else
    pMcNemar_AC = min(1, 2 * binocdf(min(bAC, cAC), nAC_discordant, 0.5));
end

bPFC = sum(enhBeh_PFC == 1 & enhPas_PFC == 0);
cPFC = sum(enhBeh_PFC == 0 & enhPas_PFC == 1);
nPFC_discordant = bPFC + cPFC;
if nPFC_discordant == 0
    pMcNemar_PFC = 1;
else
    pMcNemar_PFC = min(1, 2 * binocdf(min(bPFC, cPFC), nPFC_discordant, 0.5));
end

%% ========================================================================
% 4) Passive deviance-response data for Figure 6E/F/G
%% ========================================================================
PEPassive = struct([]);
PEPassiveExample = struct();

for mIndex = 1:numel(MONKEYs)

    MONKEY = char(MONKEYs(mIndex));
    monkeyLabel = monkeyLabels(mIndex);

    MATPATHs = dir(['..\MAT Data\pre (re-referenced)\single\', MONKEY, '\7-10Freq Passive\*\PE Data_*.mat']);
    AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), ...
        MATPATHs, "UniformOutput", false));
    MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

    SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
    SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));
    cellfun(@mkdir, SAVEPATHs);

    for aIndex = 1:length(AREAs)

        data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREAs{aIndex}, '.mat'])));
        windowPE = data(1).windowPE;
        dRatio = data(1).dRatio;
        dRatioAll = cat(2, data.dRatioAll);
        trialsECOG = cat(1, data.trialsECOG);
        tPE = linspace(windowPE(1), windowPE(2), size(trialsECOG{1}, 2));

        clearvars chData trialsECOG_group
        for dIndex = 1:length(dRatio)
            trialsECOG_group{dIndex, 1} = trialsECOG(dRatioAll == dRatio(dIndex));
            chData(dIndex, 1).chMean = mu.calchMean(trialsECOG_group{dIndex});
            chData(dIndex).chErr = mu.calchErr(trialsECOG_group{dIndex});
            chData(dIndex).color = colorsRatio{dIndex};
            chData(dIndex).legend = num2str(dRatio(dIndex));
        end

        if exist(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "file")
            stat = load(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat'])).stat;
        else
            cfg = [];
            cfg.minnbchan = 1;
            stat = mu_cbpt(cfg, trialsECOG_group{:});
            save(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
        end

        if strcmpi(MONKEY, "XX")
            if strcmpi(AREAs{aIndex}, "AC")
                exampleCh = exampleChAC_F6E;
                PEPassiveExample.AC.area = "AC";
                PEPassiveExample.AC.channel = exampleCh;
                PEPassiveExample.AC.t_ms = tPE(:);
                PEPassiveExample.AC.window_ms = windowPE;
                PEPassiveExample.AC.dRatio = dRatio(:);
                PEPassiveExample.AC.chData = chData;
                PEPassiveExample.AC.stat = stat;
                PEPassiveExample.AC.mask = stat.mask(exampleCh, :).';
            else
                exampleCh = exampleChPFC_F6E;
                PEPassiveExample.PFC.area = "PFC";
                PEPassiveExample.PFC.channel = exampleCh;
                PEPassiveExample.PFC.t_ms = tPE(:);
                PEPassiveExample.PFC.window_ms = windowPE;
                PEPassiveExample.PFC.dRatio = dRatio(:);
                PEPassiveExample.PFC.chData = chData;
                PEPassiveExample.PFC.stat = stat;
                PEPassiveExample.PFC.mask = stat.mask(exampleCh, :).';
            end
        end
    end

    statAC = load(fullfile(SAVEPATHs{1}, 'PE stat_AC.mat')).stat;
    statPFC = load(fullfile(SAVEPATHs{1}, 'PE stat_PFC.mat')).stat;

    maskAC = statAC.mask;
    fAC = statAC.stat .* maskAC;
    temp = mu.rowfun(@(x) find(x > 0, 1), fAC, "UniformOutput", false);
    temp(cellfun(@isempty, temp)) = {1000};
    temp = cat(1, temp{:});
    fmaxAC = max(statAC.stat(:, tPE >= windowStat(1) & tPE <= windowStat(2)), [], 2);
    fMaskAC = tPE(temp) < windowStat(2);

    maskPFC = statPFC.mask;
    fPFC = statPFC.stat .* maskPFC;
    temp = mu.rowfun(@(x) find(x > 0, 1), fPFC, "UniformOutput", false);
    temp(cellfun(@isempty, temp)) = {1000};
    temp = cat(1, temp{:});
    fmaxPFC = max(statPFC.stat(:, tPE >= windowStat(1) & tPE <= windowStat(2)), [], 2);
    fMaskPFC = tPE(temp) < windowStat(2);

    save(fullfile("..", "MAT Data", "figure data", sprintf("PE %s passive.mat", MONKEY)), ...
        "fmaxAC", "fmaxPFC", "fMaskAC", "fMaskPFC", "tPE", "windowStat", "-v7.3");

    PEPassive(mIndex).MONKEY = string(MONKEY);
    PEPassive(mIndex).monkeyLabel = monkeyLabel;
    PEPassive(mIndex).t_ms = tPE(:);
    PEPassive(mIndex).fmaxAC = fmaxAC(:);
    PEPassive(mIndex).fmaxPFC = fmaxPFC(:);
    PEPassive(mIndex).fMaskAC = fMaskAC(:);
    PEPassive(mIndex).fMaskPFC = fMaskPFC(:);
end

%% Load active PE summaries
PEActive_CC = load("..\MAT Data\figure data\PE CC.mat");
PEActive_XX = load("..\MAT Data\figure data\PE XX.mat");

%% ========================================================================
% 5) Plot Figure 6A
%% ========================================================================
Fig6A1_temp = mu_plotTFR(cwtresPFC0_active, f_active, window_active, ...
    "Channels", exampleChPFC_F6A, "GridSize", [1, 1]);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs_active) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(struct("Y", 1000 / ISI, "linewidth", 1, "color", [1 1 1], "linestyle", "--"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;

Fig6A1 = figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
clim([0, 0.07]);
xticks(0:2*ISI:max(nSTDs_active)*ISI);
xticklabels(compose('%g', (0:2*ISI:max(nSTDs_active)*ISI) / 1e3));
yticks(2.^(-1:2:5));
title('');
xlabel("Time (s)");
ylabel("F (Hz)");
set(gca, "YMinorTick", "off");
close(Fig6A1_temp);
mu.setPlotMode(Fig6A1, "pdf");
mu.exportFigure2PDF(Fig6A1, '..\Docs\Figures\pdf\single\Figure 6A-1.pdf', 80, 40);

idxXX = find([PassivePred.MONKEY] == "XX", 1);
Fig6A2_temp = mu_plotTFR(permute(PassivePred(idxXX).cwtresPFC0_example, [3, 1, 2]), f_active, window_active);
mu.addLines(struct("X", num2cell(ISI * (1:max(nSTDs_active) - 1)'), "linewidth", 1, "color", "w", "linestyle", "--"));
mu.addLines(struct("Y", 1000 / ISI, "linewidth", 1, "color", [1 1 1], "linestyle", "--"));
mu.scaleAxes("y", [-inf, fRange(2)]);
ax = gca;

Fig6A2 = figure;
mu.subplot(1, 1, 1, "nSize", [0.8, 0.65], "alignment", "center-bottom", "padding_bottom", 0.2);
mu.copyaxes(ax, gca);
colormap('jet');
clim([0, 0.07]);
xticks(0:2*ISI:max(nSTDs_active)*ISI);
xticklabels(compose('%g', (0:2*ISI:max(nSTDs_active)*ISI) / 1e3));
yticks(2.^(-1:2:5));
title('');
xlabel("Time (s)");
ylabel("F (Hz)");
set(gca, "YMinorTick", "off");
close(Fig6A2_temp);
mu.setPlotMode(Fig6A2, "pdf");
mu.exportFigure2PDF(Fig6A2, '..\Docs\Figures\pdf\single\Figure 6A-2.pdf', 80, 40);

%% ========================================================================
% 6) Plot Figure 6B
%% ========================================================================
paramsTopoSlope = {"ContourTh", 0.4, ...
                   "Marker", "o", ...
                   "MarkerSize", 8, ...
                   "ContourLineWidth", 0.5, ...
                   "MarkerLineWidth", 0.1};

Fig6B = figure;

% AC
mu.subplot(4, 6, 1, "shape", "square-min");
mu_topoplotArray(vA_XX_AC, topoSizeAC, "ContourVal", pA_XX_AC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 2, "shape", "square-min");
mu_topoplotArray(vA_CC_AC, topoSizeAC, "ContourVal", pA_CC_AC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 7, "shape", "square-min");
mu_topoplotArray(vP_XX_AC, topoSizeAC, "ContourVal", pP_XX_AC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 8, "shape", "square-min");
mu_topoplotArray(vP_CC_AC, topoSizeAC, "ContourVal", pP_CC_AC < alphaVal, paramsTopoSlope{:});

% PFC
mu.subplot(4, 6, 13, "shape", "square-min");
mu_topoplotArray(vA_XX_PFC, topoSizePFC, "ContourVal", pA_XX_PFC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 14, "shape", "square-min");
mu_topoplotArray(vA_CC_PFC, topoSizePFC, "ContourVal", pA_CC_PFC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 19, "shape", "square-min");
mu_topoplotArray(vP_XX_PFC, topoSizePFC, "ContourVal", pP_XX_PFC < alphaVal, paramsTopoSlope{:});
mu.subplot(4, 6, 20, "shape", "square-min");
mu_topoplotArray(vP_CC_PFC, topoSizePFC, "ContourVal", pP_CC_PFC < alphaVal, paramsTopoSlope{:});

colormap(Fig6B, flipud(slanCM('RdYlBu')));
mu.scaleAxes(Fig6B, "c", [-2.7, 2.7]);
mu.setPlotMode(Fig6B, "Axes.Visible", "off");
mu.exportFigure2PDF(Fig6B, '..\Docs\Figures\pdf\single\Figure 6B.pdf', 60, 100, "expandMode", "keepratio-width");

%% ========================================================================
% 7) Plot Figure 6C
%% ========================================================================
Fig6C(1) = figure;
mu.subplot(1, 1, 1, [0.6, 0.6], "shape", "square-min");
scatter(vP_CC_AC(CC_chs2AvgAC), vA_CC_AC(CC_chs2AvgAC), 60, ...
    "Marker", "o", "MarkerFaceColor", colorsArea{1}, ...
    "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", [1, 1, 1]);
hold on;
scatter(vP_XX_AC(XX_chs2AvgAC), vA_XX_AC(XX_chs2AvgAC), 60, ...
    "Marker", "^", "MarkerFaceColor", colorsArea{1}, ...
    "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", [1, 1, 1]);
xlabel(sprintf("Slope_{Passive} (×10^{-%d} s^{-1})", log10(scaleFactor)));
ylabel(sprintf("Slope_{Behavioral} (×10^{-%d} s^{-1})", log10(scaleFactor)));

Fig6C(2) = figure;
mu.subplot(1, 1, 1, [0.6, 0.6], "shape", "square-min");
scatter(vP_CC_PFC(CC_chs2AvgPFC), vA_CC_PFC(CC_chs2AvgPFC), 60, ...
    "Marker", "o", "MarkerFaceColor", colorsArea{2}, ...
    "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", [1, 1, 1]);
hold on;
scatter(vP_XX_PFC(XX_chs2AvgPFC), vA_XX_PFC(XX_chs2AvgPFC), 60, ...
    "Marker", "^", "MarkerFaceColor", colorsArea{2}, ...
    "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", [1, 1, 1]);
xlabel(sprintf("Slope_{Passive} (×10^{-%d} s^{-1})", log10(scaleFactor)));
ylabel(sprintf("Slope_{Behavioral} (×10^{-%d} s^{-1})", log10(scaleFactor)));

xyRange = [-4, 4];
mu.scaleAxes(Fig6C, "x", xyRange);
mu.scaleAxes(Fig6C, "y", xyRange);
mu.setAxes(Fig6C, "XTick", -4:2:4);
mu.setAxes(Fig6C, "YTick", -4:2:4);
mu.addLines(Fig6C, struct("X", 0, "color", [0.5, 0.5, 0.5], "linewidth", 0.3, "linestyle", "--"));
mu.addLines(Fig6C, struct("Y", 0, "color", [0.5, 0.5, 0.5], "linewidth", 0.3, "linestyle", "--"));
mu.addLines(Fig6C, struct("color", [0.5, 0.5, 0.5], "linewidth", 0.3, "linestyle", "--"));
mu.addLines(Fig6C, struct("X", xyRange, "Y", flip(xyRange), "color", [0.5, 0.5, 0.5], "linewidth", 0.3, "linestyle", "--"));

mu.setPlotMode(Fig6C, "pdf", "Scatter.SizeData", 20, "Scatter.LineWidth", 0.1);
objs = findobj(Fig6C, "Type", "scatter");
if numel(objs) >= 3
    set(objs([1, 3]), "SizeData", 24, "LineWidth", 0.05);
end
mu.exportFigure2PDF(Fig6C(1), '..\Docs\Figures\pdf\single\Figure 6C-1.pdf', 45, 45, "expandMode", "keepratio-height");
mu.exportFigure2PDF(Fig6C(2), '..\Docs\Figures\pdf\single\Figure 6C-2.pdf', 45, 45, "expandMode", "keepratio-height");

%% ========================================================================
% 8) Plot Figure 6D
%% ========================================================================
colSup = [0.72, 0.72, 0.72];
colEnh = [1, 1, 1];

Fig6D1 = figure;
axD1 = mu.subplot(2, 1, 1);
b = bar(propAC, "stacked", "BarWidth", 0.65, "LineWidth", 0.4);
b(1).FaceColor = colSup;
b(2).FaceColor = colEnh;
ylim([0, 112]);
xlim([0.4, 2.6]);
yticks(0:50:100);
xticks(1:2);
xticklabels({"Behavioral", "Passive"});
ylabel("% Channels");
box off;

for i = 1:2
    if propAC(i, 1) > 4
        text(i, propAC(i, 1) / 2, sprintf("%.0f%%", propAC(i, 1)), ...
            "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 7);
    end
    if propAC(i, 2) > 4
        text(i, propAC(i, 1) + propAC(i, 2) / 2, sprintf("%.0f%%", propAC(i, 2)), ...
            "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 7);
    end
end

Fig6D2 = figure;
axD2 = mu.subplot(2, 1, 2);
b = bar(propPFC, "stacked", "BarWidth", 0.65, "LineWidth", 0.4);
b(1).FaceColor = colSup;
b(2).FaceColor = colEnh;
ylim([0, 112]);
xlim([0.4, 2.6]);
yticks(0:50:100);
xticks(1:2);
xticklabels({"Behavioral", "Passive"});
ylabel("% Channels");
box off;

for i = 1:2
    if propPFC(i, 1) > 4
        text(i, propPFC(i, 1) / 2, sprintf("%.0f%%", propPFC(i, 1)), ...
            "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 7);
    end
    if propPFC(i, 2) > 4
        text(i, propPFC(i, 1) + propPFC(i, 2) / 2, sprintf("%.0f%%", propPFC(i, 2)), ...
            "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 7);
    end
end

mu.setPlotMode(Fig6D1, "pdf", "Axes.Box", "off");
mu.exportFigure2PDF(Fig6D1, '..\Docs\Figures\pdf\single\Figure 6D-1.pdf', 45, 20);
mu.setPlotMode(Fig6D2, "pdf", "Axes.Box", "off");
mu.exportFigure2PDF(Fig6D2, '..\Docs\Figures\pdf\single\Figure 6D-2.pdf', 45, 20);

%% ========================================================================
% 9) Plot Figure 6E
%% ========================================================================
Fig6E = gobjects(2, 1);
yRange6E = [];

areasE = ["AC", "PFC"];

for eIndex = 1:2
    area = areasE(eIndex);

    if area == "AC"
        S = PEPassiveExample.AC;
        exportName = '..\Docs\Figures\pdf\single\Figure 6E-1.pdf';
    else
        S = PEPassiveExample.PFC;
        exportName = '..\Docs\Figures\pdf\single\Figure 6E-2.pdf';
    end

    chDataTemp = S.chData;
    for dIndex = 1:numel(chDataTemp)
        chDataTemp(dIndex).chMean = S.chData(dIndex).chMean(S.channel, :);
        chDataTemp(dIndex).chErr = S.chData(dIndex).chErr(S.channel, :);
    end

    FigTmp = mu_plotWaveArray(chDataTemp, S.window_ms, "LineParameters", {"LineWidth", 0.75});
    mu.scaleAxes("x", [0, 800]);
    mu.scaleAxes("y", "on");

    ax = gca;
    Fig6E(eIndex) = figure;
    mu.subplot(1, 1, 1, [0.6, 0.8]);
    mu.copyaxes(ax, gca);
    close(FigTmp);

    xlim([0, 400]);
    xticks(0:100:400);
    tempLabel = compose('%d', 0:100:400);
    tempLabel(2:2:end) = {''};
    xticklabels(tempLabel);

    if eIndex == 1
        yRange6E = mu.scaleAxes("y", "on", [-1, inf]);
    else
        ylim(yRange6E);
    end

    yticks(-1:0.5:1);
    tempLabel = compose('%d', -1:0.5:1);
    tempLabel(2:2:end) = {''};
    yticklabels(tempLabel);

    hold on;
    plot(S.t_ms(S.mask), ...
        (yRange6E(1) + diff(yRange6E) * 0.01) * ones(nnz(S.mask), 1), ...
        "Marker", "square", ...
        "MarkerEdgeColor", "none", ...
        "LineStyle", "none", ...
        "MarkerFaceColor", [0.99 0.73 0.2], ...
        "MarkerSize", 4, ...
        "Tag", "setPlotModeExclusion");

    title('');
    xlabel("Time (ms)");
    ylabel("Norm Resp");
    mu.setPlotMode(Fig6E(eIndex), "pdf", "Line.LineWidth", 0.75);
    mu.exportFigure2PDF(Fig6E(eIndex), exportName, 50, 25);
end

%% ========================================================================
% 10) Plot Figure 6F
%% ========================================================================
dataA_PE(1) = PEActive_CC;
dataA_PE(2) = PEActive_XX;
dataP_PE(1).fmaxAC = PEPassive(2).fmaxAC;
dataP_PE(1).fmaxPFC = PEPassive(2).fmaxPFC;
dataP_PE(1).fMaskAC = PEPassive(2).fMaskAC;
dataP_PE(1).fMaskPFC = PEPassive(2).fMaskPFC;
dataP_PE(2).fmaxAC = PEPassive(1).fmaxAC;
dataP_PE(2).fmaxPFC = PEPassive(1).fmaxPFC;
dataP_PE(2).fMaskAC = PEPassive(1).fMaskAC;
dataP_PE(2).fMaskPFC = PEPassive(1).fMaskPFC;

paramsF = {"marker", "o", ...
           "MarkerSize", 10, ...
           "ContourTh", 0.4, ...
           "ContourLineWidth", 0.5, ...
           "MarkerLineWidth", 0.5};

Fig6F = figure;
colormap(Fig6F, slanCM('YlOrRd'));

clearvars ax

ax(1) = mu.subplot(2, 4, 1, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataA_PE(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", dataA_PE(2).fMaskAC, paramsF{:});
ax(2) = mu.subplot(2, 4, 5, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataP_PE(2).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", dataP_PE(2).fMaskAC, paramsF{:});
cRangeAC_XX = mu.scaleAxes(ax, "c", "off", [0, inf]);

ax(1) = mu.subplot(2, 4, 2, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataA_PE(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", dataA_PE(1).fMaskAC, paramsF{:});
ax(2) = mu.subplot(2, 4, 6, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataP_PE(1).fmaxAC, [8, 8], "contourOpt", "on", "contourVal", dataP_PE(1).fMaskAC, paramsF{:});
cRangeAC_CC = mu.scaleAxes(ax, "c", "off", [0, inf]);

ax(1) = mu.subplot(2, 4, 3, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataA_PE(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", dataA_PE(2).fMaskPFC, paramsF{:});
ax(2) = mu.subplot(2, 4, 7, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataP_PE(2).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", dataP_PE(2).fMaskPFC, paramsF{:});
cRangePFC_XX = mu.scaleAxes(ax, "c", "off", [0, inf]);

ax(1) = mu.subplot(2, 4, 4, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataA_PE(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", dataA_PE(1).fMaskPFC, paramsF{:});
ax(2) = mu.subplot(2, 4, 8, [0.6, 0.6], "shape", "square-min");
mu_topoplotArray(dataP_PE(1).fmaxPFC, [8, 8], "contourOpt", "on", "contourVal", dataP_PE(1).fMaskPFC, paramsF{:});
cRangePFC_CC = mu.scaleAxes(ax, "c", "off", [0, inf]);

mu.setPlotMode(Fig6F, "pdf", "Axes.Visible", "off", "Scatter.SizeData", 10);
mu.exportFigure2PDF(Fig6F, '..\Docs\Figures\pdf\single\Figure 6F.pdf', 160, 70, "expandMode", "keepratio-height");

%% ========================================================================
% 11) Plot Figure 6G
%% ========================================================================
statfcn = @mu.ttest;
paramsG = {"SizeData", 40, ...
           "LineWidth", 0.1, ...
           "MarkerEdgeColor", [0, 0, 0], ...
           "MarkerFaceColor", "w"};

Fig6G = figure;

mu.subplot(1, 4, 2, [0.8, 0.8], "shape", "square-min");
X = dataP_PE(1).fmaxAC(CC_chs2AvgAC);
Y = dataA_PE(1).fmaxAC(CC_chs2AvgAC);
[pAC_CC, statsAC_CC, rAC_CC] = statfcn(X, Y);
scatter(X, Y, paramsG{:});
mu.syncXY;
mu.addLines(gca, struct("linewidth", 0.5, "color", [0 0 0]));

mu.subplot(1, 4, 1, [0.8, 0.8], "shape", "square-min");
X = dataP_PE(2).fmaxAC(XX_chs2AvgAC);
Y = dataA_PE(2).fmaxAC(XX_chs2AvgAC);
[pAC_XX, statsAC_XX, rAC_XX] = statfcn(X, Y);
scatter(X, Y, paramsG{:});
mu.syncXY;
mu.addLines(gca, struct("linewidth", 0.5, "color", [0 0 0]));
ylabel("F-value (Behavioral)");

mu.subplot(1, 4, 4, [0.8, 0.8], "shape", "square-min");
X = dataP_PE(1).fmaxPFC(CC_chs2AvgPFC);
Y = dataA_PE(1).fmaxPFC(CC_chs2AvgPFC);
[pPFC_CC, statsPFC_CC, rPFC_CC] = statfcn(X, Y);
scatter(X, Y, paramsG{:});
mu.syncXY;
mu.addLines(gca, struct("linewidth", 0.5, "color", [0 0 0]));

mu.subplot(1, 4, 3, [0.8, 0.8], "shape", "square-min");
X = dataP_PE(2).fmaxPFC(XX_chs2AvgPFC);
Y = dataA_PE(2).fmaxPFC(XX_chs2AvgPFC);
[pPFC_XX, statsPFC_XX, rPFC_XX] = statfcn(X, Y);
scatter(X, Y, paramsG{:});
mu.syncXY;
mu.addLines(gca, struct("linewidth", 0.5, "color", [0 0 0]));

mu.setPlotMode(Fig6G, "pdf", "Scatter.SizeData", 16);
mu.exportFigure2PDF(Fig6G, '..\Docs\Figures\pdf\single\Figure 6G.pdf', 120, 30, "expandMode", "keepratio-height");

%% ========================================================================
% 12) Save one MAT file per Figure 6 panel
%% ========================================================================

% Figure 6A
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "A";
D.meta.description = "Example PFC channel showing repetition-related magnitude during behavioral and passive conditions.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.area = "PFC";
D.meta.channel = exampleChPFC_F6A;
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.behavioral = F6A_active;
D.passive.MONKEY = "XX";
D.passive.monkeyLabel = "X";
D.passive.area = "PFC";
D.passive.channel = PassivePred(idxXX).exampleChPFC;
D.passive.condition = "Passive";
D.passive.t_ms = PassivePred(idxXX).t_ms;
D.passive.f_Hz = PassivePred(idxXX).f_Hz;
D.passive.window_ms = PassivePred(idxXX).window_ms;
D.passive.ISI_ms = PassivePred(idxXX).ISI_ms;
D.passive.nSTDs = PassivePred(idxXX).nSTDs;
D.passive.tfrMagnitude = PassivePred(idxXX).cwtresPFC0_example;
D.passive.cLim = [0, 0.07];
D.plot.colormap = "jet";
D.plot.freqRangeShown_Hz = fRange;
D.plot.repeatRateLine_Hz = 2;
save(fullfile(figDir, "Fig6A_PFC47_behavioral_passive_TFR.mat"), "D", "-v7.3");

% Figure 6B
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "B";
D.meta.description = "Topographic maps of 1.8-2.2 Hz magnitude slopes in behavioral and passive conditions.";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.freqBand_Hz = fRanges{1};
D.fitOrders = order_selected;
D.alpha = alphaVal;
D.rawUnit = "magnitude slope, s^-1";
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.monkeyX.AC.behavioral.slope_display = vA_XX_AC(:);
D.monkeyX.AC.behavioral.pBootstrap = pA_XX_AC(:);
D.monkeyX.AC.passive.slope_display = vP_XX_AC(:);
D.monkeyX.AC.passive.pBootstrap = pP_XX_AC(:);
D.monkeyC.AC.behavioral.slope_display = vA_CC_AC(:);
D.monkeyC.AC.behavioral.pBootstrap = pA_CC_AC(:);
D.monkeyC.AC.passive.slope_display = vP_CC_AC(:);
D.monkeyC.AC.passive.pBootstrap = pP_CC_AC(:);
D.monkeyX.PFC.behavioral.slope_display = vA_XX_PFC(:);
D.monkeyX.PFC.behavioral.pBootstrap = pA_XX_PFC(:);
D.monkeyX.PFC.passive.slope_display = vP_XX_PFC(:);
D.monkeyX.PFC.passive.pBootstrap = pP_XX_PFC(:);
D.monkeyC.PFC.behavioral.slope_display = vA_CC_PFC(:);
D.monkeyC.PFC.behavioral.pBootstrap = pA_CC_PFC(:);
D.monkeyC.PFC.passive.slope_display = vP_CC_PFC(:);
D.monkeyC.PFC.passive.pBootstrap = pP_CC_PFC(:);
D.topoSizeAC = topoSizeAC;
D.topoSizePFC = topoSizePFC;
D.plot.colorLimit_display = [-2.7, 2.7];
D.plot.colormap = "flipud(slanCM('RdYlBu'))";
save(fullfile(figDir, "Fig6B_slope_topomap_behavioral_passive.mat"), "D", "-v7.3");

% Figure 6C
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "C";
D.meta.description = "Site-wise comparison of 1.8-2.2 Hz magnitude slopes between passive and behavioral conditions.";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.freqBand_Hz = fRanges{1};
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.AC.passive = AC_P;
D.AC.behavioral = AC_A;
D.AC.monkey = Monkey_AC;
D.PFC.passive = PFC_P;
D.PFC.behavioral = PFC_A;
D.PFC.monkey = Monkey_PFC;
D.statistics.AC.ranovatbl = ranovatbl_AC;
D.statistics.AC.F_context = F_context_AC;
D.statistics.AC.p_context = p_context_AC;
D.statistics.AC.df1_context = df1_context_AC;
D.statistics.AC.df2_context = df2_context_AC;
D.statistics.AC.eta2p_context = eta2p_context_AC;
D.statistics.PFC.ranovatbl = ranovatbl_PFC;
D.statistics.PFC.F_context = F_context_PFC;
D.statistics.PFC.p_context = p_context_PFC;
D.statistics.PFC.df1_context = df1_context_PFC;
D.statistics.PFC.df2_context = df2_context_PFC;
D.statistics.PFC.eta2p_context = eta2p_context_PFC;
D.plot.axisLimit_display = xyRange;
save(fullfile(figDir, "Fig6C_slope_behavioral_vs_passive_scatter.mat"), "D", "-v7.3");

% Figure 6D
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "D";
D.meta.description = "Proportions of repetition enhancement and suppression channels during behavioral and passive conditions.";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.classificationDefinition = "Enhancement = positive 1.8-2.2 Hz magnitude slope; suppression = negative slope.";
D.inclusionDefinition = "Channels selected for the area with finite, nonzero slopes in both behavioral and passive conditions.";
D.freqBand_Hz = fRanges{1};
D.fitOrders = order_selected;
D.rawUnit = "magnitude slope, s^-1";
D.displayUnit = "magnitude slope, x10^-2 s^-1";
D.scaleFactorForDisplay = scaleFactor;
D.table = [T_Fig6D_AC; T_Fig6D_PFC];
D.AC.table = T_Fig6D_AC;
D.AC.prop = propAC;
D.AC.n = numel(enhBeh_AC);
D.AC.nCandidate = height(T_Fig6D_AC);
D.AC.nDiscordant = nAC_discordant;
D.AC.pMcNemar = pMcNemar_AC;
D.AC.enhBehavioral = enhBeh_AC;
D.AC.enhPassive = enhPas_AC;
D.PFC.table = T_Fig6D_PFC;
D.PFC.prop = propPFC;
D.PFC.n = numel(enhBeh_PFC);
D.PFC.nCandidate = height(T_Fig6D_PFC);
D.PFC.nDiscordant = nPFC_discordant;
D.PFC.pMcNemar = pMcNemar_PFC;
D.PFC.enhBehavioral = enhBeh_PFC;
D.PFC.enhPassive = enhPas_PFC;
D.plot.columns = ["Suppression", "Enhancement"];
D.plot.rows = ["Behavioral", "Passive"];
save(fullfile(figDir, "Fig6D_enhancement_suppression_proportion.mat"), "D", "-v7.3");

% Figure 6E
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "E";
D.meta.description = "Passive deviance-related normalized responses for example AC and PFC channels in monkey X.";
D.meta.monkeyCode = "XX";
D.meta.monkeyLabel = "X";
D.meta.condition = "Passive";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.AC = PEPassiveExample.AC;
D.PFC = PEPassiveExample.PFC;
D.plot.xlim_ms = [0, 400];
D.plot.yRange = yRange6E;
D.plot.colors = colorsRatio;
save(fullfile(figDir, "Fig6E_passive_deviance_response_examples_XX.mat"), "D", "-v7.3");

% Figure 6F
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "F";
D.meta.description = "Topographic maps of maximum deviance-related F-values in behavioral and passive conditions.";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.windowStat_ms = windowStat;
D.monkeyX.AC.behavioral.fmax = dataA_PE(2).fmaxAC(:);
D.monkeyX.AC.behavioral.mask = dataA_PE(2).fMaskAC(:);
D.monkeyX.AC.passive.fmax = dataP_PE(2).fmaxAC(:);
D.monkeyX.AC.passive.mask = dataP_PE(2).fMaskAC(:);
D.monkeyC.AC.behavioral.fmax = dataA_PE(1).fmaxAC(:);
D.monkeyC.AC.behavioral.mask = dataA_PE(1).fMaskAC(:);
D.monkeyC.AC.passive.fmax = dataP_PE(1).fmaxAC(:);
D.monkeyC.AC.passive.mask = dataP_PE(1).fMaskAC(:);
D.monkeyX.PFC.behavioral.fmax = dataA_PE(2).fmaxPFC(:);
D.monkeyX.PFC.behavioral.mask = dataA_PE(2).fMaskPFC(:);
D.monkeyX.PFC.passive.fmax = dataP_PE(2).fmaxPFC(:);
D.monkeyX.PFC.passive.mask = dataP_PE(2).fMaskPFC(:);
D.monkeyC.PFC.behavioral.fmax = dataA_PE(1).fmaxPFC(:);
D.monkeyC.PFC.behavioral.mask = dataA_PE(1).fMaskPFC(:);
D.monkeyC.PFC.passive.fmax = dataP_PE(1).fmaxPFC(:);
D.monkeyC.PFC.passive.mask = dataP_PE(1).fMaskPFC(:);
D.plot.cRange.AC_XX = cRangeAC_XX;
D.plot.cRange.AC_CC = cRangeAC_CC;
D.plot.cRange.PFC_XX = cRangePFC_XX;
D.plot.cRange.PFC_CC = cRangePFC_CC;
D.plot.colormap = "slanCM('YlOrRd')";
save(fullfile(figDir, "Fig6F_deviance_Fvalue_topomap_behavioral_passive.mat"), "D", "-v7.3");

% Figure 6G
D = struct();
D.meta.figure = "Figure 6";
D.meta.panel = "G";
D.meta.description = "Site-wise comparison of maximum deviance-related F-values between passive and behavioral conditions.";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.windowStat_ms = windowStat;
D.AC.monkeyC.passive = dataP_PE(1).fmaxAC(CC_chs2AvgAC);
D.AC.monkeyC.behavioral = dataA_PE(1).fmaxAC(CC_chs2AvgAC);
D.AC.monkeyX.passive = dataP_PE(2).fmaxAC(XX_chs2AvgAC);
D.AC.monkeyX.behavioral = dataA_PE(2).fmaxAC(XX_chs2AvgAC);
D.PFC.monkeyC.passive = dataP_PE(1).fmaxPFC(CC_chs2AvgPFC);
D.PFC.monkeyC.behavioral = dataA_PE(1).fmaxPFC(CC_chs2AvgPFC);
D.PFC.monkeyX.passive = dataP_PE(2).fmaxPFC(XX_chs2AvgPFC);
D.PFC.monkeyX.behavioral = dataA_PE(2).fmaxPFC(XX_chs2AvgPFC);
D.statistics.AC_CC.p = pAC_CC;
D.statistics.AC_CC.stats = statsAC_CC;
D.statistics.AC_CC.r = rAC_CC;
D.statistics.AC_XX.p = pAC_XX;
D.statistics.AC_XX.stats = statsAC_XX;
D.statistics.AC_XX.r = rAC_XX;
D.statistics.PFC_CC.p = pPFC_CC;
D.statistics.PFC_CC.stats = statsPFC_CC;
D.statistics.PFC_CC.r = rPFC_CC;
D.statistics.PFC_XX.p = pPFC_XX;
D.statistics.PFC_XX.stats = statsPFC_XX;
D.statistics.PFC_XX.r = rPFC_XX;
D.plot.test = "two-tailed paired t-test";
save(fullfile(figDir, "Fig6G_deviance_Fvalue_behavioral_vs_passive_scatter.mat"), "D", "-v7.3");

fprintf("Saved Figure 6 panel data to:\n%s\n", figDir);
