%%% Figure 4
% Figure 4A-D
% Workflow: compute all data -> plot Figure 4 panels -> save panel-level Zenodo data

ccc;

%% Settings
run("private\plotConfig.m");

monkeys = ["XX", "CC"];
alphaVal = 0.05;
windowStat = [0, 350]; % ms

exampleCh.XX.AC = 38;
exampleCh.XX.PFC = 47;

T = 10e3; % ms, kept for compatibility with original scripts
colors = {[35 71 153], [244 179 179], [240 133 25], [233 90 111], [230 33 41]};
colors = cellfun(@(x) x / 255, colors, "UniformOutput", false);

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Figure_04");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Compute all data
R = struct();

for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));

    MATPATHs0 = dir(fullfile("..", "MAT Data", "pre (re-referenced)", "single", MONKEY, "7-10Freq Active", "*", "PE Data_*.mat"));
    AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs0, "UniformOutput", false));
    MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs0, "UniformOutput", false);

    SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
    SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));
    cellfun(@mkdir, SAVEPATHs);

    R.(MONKEY).MONKEY = MONKEY;
    R.(MONKEY).SAVEPATHs = SAVEPATHs;
    R.(MONKEY).AREAs = AREAs;

    for aIndex = 1:numel(AREAs)
        AREA = AREAs{aIndex};

        data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREA, '.mat'])));
        window = data(1).windowPE;
        fs = data(1).fs;
        dRatio = data(1).dRatio;
        dRatioAll = cat(2, data.dRatioAll);
        trialsECOG = cat(1, data.trialsECOG);
        channels = 1:size(trialsECOG{1}, 1);
        t = linspace(window(1), window(2), size(trialsECOG{1}, 2));

        clear trialsECOG_group chData
        for dIndex = 1:numel(dRatio)
            trialsECOG_group{dIndex, 1} = trialsECOG(dRatioAll == dRatio(dIndex));
            chData(dIndex, 1).chMean = mu.calchMean(trialsECOG_group{dIndex});
            chData(dIndex).chErr = mu.calchErr(trialsECOG_group{dIndex});
            chData(dIndex).color = colors{dIndex};
            chData(dIndex).legend = num2str(dRatio(dIndex));
        end

        statPath = fullfile(SAVEPATHs{1}, ['PE stat_', AREA, '.mat']);
        if exist(statPath, "file")
            load(statPath, "stat");
        else
            cfg = [];
            cfg.minnbchan = 1;
            stat = mu_cbpt(cfg, trialsECOG_group{:});
            save(statPath, "stat");
        end

        R.(MONKEY).(AREA).data = data;
        R.(MONKEY).(AREA).window = window;
        R.(MONKEY).(AREA).fs = fs;
        R.(MONKEY).(AREA).dRatio = dRatio;
        R.(MONKEY).(AREA).dRatioAll = dRatioAll;
        R.(MONKEY).(AREA).channels = channels;
        R.(MONKEY).(AREA).t = t;
        R.(MONKEY).(AREA).chData = chData;
        R.(MONKEY).(AREA).stat = stat;
        R.(MONKEY).(AREA).statPath = statPath;
    end

    % Statistics derived from AC and PFC cluster-permutation results
    t = R.(MONKEY).AC.t;
    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);

    statAC = R.(MONKEY).AC.stat;
    statPFC = R.(MONKEY).PFC.stat;

    % Use one explicit 0-350 ms significance definition for both panels C
    % and D. A channel is included when stat.mask contains at least one
    % significant sample in this window. Its first significant time is
    % searched only within the same window; non-significant channels retain
    % NaN instead of being assigned the final sample in the epoch.
    tIdxStat = t >= windowStat(1) & t <= windowStat(2);
    tSampleIdxStat = find(tIdxStat);

    maskAC = logical(statAC.mask);
    fAC = statAC.stat .* maskAC;
    maskACStat = maskAC(:, tIdxStat);
    fMaskAC = any(maskACStat, 2);
    firstIdxAC = nan(size(maskAC, 1), 1);
    firstSigTimeAC_ms = nan(size(maskAC, 1), 1);
    for chIndex = 1:size(maskAC, 1)
        firstIdxInWindow = find(maskACStat(chIndex, :), 1, "first");
        if ~isempty(firstIdxInWindow)
            firstIdxAC(chIndex) = tSampleIdxStat(firstIdxInWindow);
            firstSigTimeAC_ms(chIndex) = t(firstIdxAC(chIndex));
        end
    end
    fmaxAC = max(statAC.stat(:, tIdxStat), [], 2);

    maskPFC = logical(statPFC.mask);
    fPFC = statPFC.stat .* maskPFC;
    maskPFCStat = maskPFC(:, tIdxStat);
    fMaskPFC = any(maskPFCStat, 2);
    firstIdxPFC = nan(size(maskPFC, 1), 1);
    firstSigTimePFC_ms = nan(size(maskPFC, 1), 1);
    for chIndex = 1:size(maskPFC, 1)
        firstIdxInWindow = find(maskPFCStat(chIndex, :), 1, "first");
        if ~isempty(firstIdxInWindow)
            firstIdxPFC(chIndex) = tSampleIdxStat(firstIdxInWindow);
            firstSigTimePFC_ms(chIndex) = t(firstIdxPFC(chIndex));
        end
    end
    fmaxPFC = max(statPFC.stat(:, tIdxStat), [], 2);

    [firstSigTimeAC_sorted, chIdxAC_sorted] = sort(firstSigTimeAC_ms, "ascend");
    [firstSigTimePFC_sorted, chIdxPFC_sorted] = sort(firstSigTimePFC_ms, "ascend");

    R.(MONKEY).summary.t = t;
    R.(MONKEY).summary.chs2AvgAC = chs2AvgAC(:);
    R.(MONKEY).summary.chs2AvgPFC = chs2AvgPFC(:);
    R.(MONKEY).summary.fAC = fAC;
    R.(MONKEY).summary.fPFC = fPFC;
    R.(MONKEY).summary.firstIdxAC = firstIdxAC;
    R.(MONKEY).summary.firstIdxPFC = firstIdxPFC;
    R.(MONKEY).summary.firstSigTimeAC_ms = firstSigTimeAC_ms;
    R.(MONKEY).summary.firstSigTimePFC_ms = firstSigTimePFC_ms;
    R.(MONKEY).summary.firstSigTimeAC_sorted_ms = firstSigTimeAC_sorted;
    R.(MONKEY).summary.firstSigTimePFC_sorted_ms = firstSigTimePFC_sorted;
    R.(MONKEY).summary.chIdxAC_sorted = chIdxAC_sorted;
    R.(MONKEY).summary.chIdxPFC_sorted = chIdxPFC_sorted;
    R.(MONKEY).summary.fmaxAC = fmaxAC;
    R.(MONKEY).summary.fmaxPFC = fmaxPFC;
    R.(MONKEY).summary.fMaskAC = fMaskAC;
    R.(MONKEY).summary.fMaskPFC = fMaskPFC;

    % Compatibility cache for downstream scripts
    save(fullfile("..", "MAT Data", "figure data", ['PE ', MONKEY, '.mat']), ...
        "fmaxAC", "fmaxPFC", "fMaskAC", "fMaskPFC");
end

%% Plot Figure 4A-B, example responses in monkey X
fig4Example = struct();
yRangeFig4AB = [];

for aIndex = 1:2
    if aIndex == 1
        AREA = 'AC';
        panelID = "A";
        exampleChannel = exampleCh.XX.AC;
        pdfPath = '..\Docs\Figures\pdf\single\Figure 4A.pdf';
    else
        AREA = 'PFC';
        panelID = "B";
        exampleChannel = exampleCh.XX.PFC;
        pdfPath = '..\Docs\Figures\pdf\single\Figure 4B.pdf';
    end

    t = R.XX.(AREA).t;
    window = R.XX.(AREA).window;
    chData = R.XX.(AREA).chData;
    stat = R.XX.(AREA).stat;

    chDataTemp = chData;
    chDataTemp = mu.addfield(chDataTemp, "chMean", arrayfun(@(x) x.chMean(exampleChannel, :), chData, "UniformOutput", false));
    chDataTemp = mu.addfield(chDataTemp, "chErr", arrayfun(@(x) x.chErr(exampleChannel, :), chData, "UniformOutput", false));

    FigWave0 = mu_plotWaveArray(chDataTemp, window, "LineParameters", {"LineWidth", 0.75});
    mu.scaleAxes("x", [0, 800]);
    mu.scaleAxes("y", "on");

    ax0 = gca;
    Fig = figure;
    mu.subplot(1, 1, 1, [0.6, 0.8]);
    mu.copyaxes(ax0, gca);
    close(FigWave0);

    xlim([0, 400]);
    xticks(0:100:400);
    tempTick = compose('%d', 0:100:400);
    tempTick(2:2:end) = {''};
    xticklabels(tempTick);

    if aIndex == 1
        yRangeFig4AB = mu.scaleAxes("y", "on", [-1, inf]);
    else
        ylim(yRangeFig4AB);
    end

    yticks(-1:0.5:1);
    tempTick = compose('%d', -1:0.5:1);
    tempTick(2:2:end) = {''};
    yticklabels(tempTick);

    hold on;
    plot(t(stat.mask(exampleChannel, :)), ...
         (yRangeFig4AB(1) + diff(yRangeFig4AB) * 0.01) * ones(nnz(stat.mask(exampleChannel, :)), 1), ...
         "Marker", "square", ...
         "MarkerEdgeColor", "none", ...
         "LineStyle", "none", ...
         "MarkerFaceColor", [0.99 0.73 0.2], ...
         "MarkerSize", 4);

    title('');
    xlabel('Time (ms)');
    ylabel('Norm Resp');
    mu.setAxes("default");
    mu.setPlotMode(Fig, "pdf");
    mu.exportFigure2PDF(Fig, pdfPath, 65, 45);

    fig4Example.(AREA).panelID = panelID;
    fig4Example.(AREA).exampleChannel = exampleChannel;
    fig4Example.(AREA).t = t;
    fig4Example.(AREA).window = window;
    fig4Example.(AREA).dRatio = R.XX.(AREA).dRatio;
    fig4Example.(AREA).chData = chData;
    fig4Example.(AREA).statMask = stat.mask(exampleChannel, :);
    fig4Example.(AREA).statF = stat.stat(exampleChannel, :);
    fig4Example.(AREA).yRange = yRangeFig4AB;
end

%% Plot Figure 4C-D, histograms for each monkey
for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));
    t = R.(MONKEY).summary.t;
    chs2AvgAC = R.(MONKEY).summary.chs2AvgAC;
    chs2AvgPFC = R.(MONKEY).summary.chs2AvgPFC;
    firstSigTimeAC = R.(MONKEY).summary.firstSigTimeAC_ms;
    firstSigTimePFC = R.(MONKEY).summary.firstSigTimePFC_ms;
    fmaxAC = R.(MONKEY).summary.fmaxAC;
    fmaxPFC = R.(MONKEY).summary.fmaxPFC;
    fMaskAC = R.(MONKEY).summary.fMaskAC;
    fMaskPFC = R.(MONKEY).summary.fMaskPFC;

    Fig = figure;

    % Figure 4C
    mu.subplot(2, 1, 1, [0.6, 0.8]);
    X_sigtime = {firstSigTimeAC(chs2AvgAC); firstSigTimePFC(chs2AvgPFC)};
    X_sigtime = cellfun(@(x) x(isfinite(x)), X_sigtime, "UniformOutput", false);
    mu.histogram(X_sigtime, ...
        "BinWidth", 50, ...
        "FaceColor", {[0.53 0.16 0.55], [0.3 0.72 0.28]}, ...
        "DisplayName", {'AC', 'PFC'}, ...
        "BinSpace", 0.2, ...
        "EdgeColor", "none");

    legend off;
    xlim([0, 400]);
    xticks(0:100:400);
    tempTick = compose('%d', 0:100:400);
    tempTick(2:2:end) = {''};
    xticklabels(tempTick);

    if strcmp(MONKEY, "XX")
        ylim([0, 40]);
        yticks(0:20:40);
    else
        ylim([0, 30]);
        yticks(0:15:30);
    end

    xlabel("First significant time (ms)");
    ylabel("Channel count");

    [p_sigtime, stats_sigtime, effectSize_sigtime] = mu.ranksum( ...
        X_sigtime{1}, X_sigtime{2});

    fprintf("AC vs. PFC of Monkey %s: \n", MONKEY);
    fprintf("First significant time: Z=%.2f, p=%.2g, r=%.2f\n", ...
        stats_sigtime.zval, p_sigtime, effectSize_sigtime);

    % Figure 4D
    mu.subplot(2, 1, 2, [0.6, 0.8]);
    sigChAC = chs2AvgAC(fMaskAC(chs2AvgAC));
    sigChPFC = chs2AvgPFC(fMaskPFC(chs2AvgPFC));
    X_fmax = {fmaxAC(sigChAC); fmaxPFC(sigChPFC)};

    mu.histogram(X_fmax, ...
        "FaceColor", {[0.53 0.16 0.55], [0.3 0.72 0.28]}, ...
        "BinSpace", 0.2, ...
        "EdgeColor", "none");

    if strcmp(MONKEY, "XX")
        xlim([0, 80]);
        xticks(0:20:80);
        ylim([0, 40]);
        yticks(0:20:40);
    else
        xlim([0, 15]);
        xticks(0:5:15);
        ylim([0, 30]);
        yticks(0:15:30);
    end

    xlabel("Maximum F-value");
    ylabel("Channel count");

    [p_fval, stats_fval, effectSize_fval] = mu.ranksum(X_fmax{1}, X_fmax{2});
    fprintf("Maximum F-value: Z=%.2f, p=%.2g, r=%.2f\n", ...
        stats_fval.zval, p_fval, effectSize_fval);

    R.(MONKEY).summary.fig4C.X = X_sigtime;
    R.(MONKEY).summary.fig4C.p = p_sigtime;
    R.(MONKEY).summary.fig4C.stats = stats_sigtime;
    R.(MONKEY).summary.fig4C.effectSize = effectSize_sigtime;

    R.(MONKEY).summary.fig4D.X = X_fmax;
    R.(MONKEY).summary.fig4D.p = p_fval;
    R.(MONKEY).summary.fig4D.stats = stats_fval;
    R.(MONKEY).summary.fig4D.effectSize = effectSize_fval;

    mu.setPlotMode(Fig, "pdf");
    mu.exportFigure2PDF(Fig, sprintf('..\\Docs\\Figures\\pdf\\single\\Figure 4C&D-%s.pdf', MONKEY), 65, 60);
end

%% Save panel-level Zenodo data
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

% Figure 4A
D = struct();
D.meta.figure = "Figure 4";
D.meta.panel = "A";
D.meta.description = "Example AC channel from monkey X showing ratio-dependent deviance-related responses.";
D.meta.monkey = "X";
D.meta.area = "AC";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.channel = fig4Example.AC.exampleChannel;
D.time_ms = fig4Example.AC.t(:);
D.targetStandardRatio = fig4Example.AC.dRatio(:);
D.responseMean = cell2mat(arrayfun(@(x) x.chMean(fig4Example.AC.exampleChannel, :), fig4Example.AC.chData, "UniformOutput", false)');
D.responseSE = cell2mat(arrayfun(@(x) x.chErr(fig4Example.AC.exampleChannel, :), fig4Example.AC.chData, "UniformOutput", false)');
D.significance.mask = fig4Example.AC.statMask(:);
D.significance.F = fig4Example.AC.statF(:);
D.statWindow_ms = windowStat;
D.plot.ylim = fig4Example.AC.yRange;
D.plot.xlim = [0, 400];
save(fullfile(figDir, "Fig4A_XX_AC38_deviance_response.mat"), "D", "-v7.3");

% Figure 4B
D = struct();
D.meta.figure = "Figure 4";
D.meta.panel = "B";
D.meta.description = "Example PFC channel from monkey X showing ratio-dependent deviance-related responses.";
D.meta.monkey = "X";
D.meta.area = "PFC";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.channel = fig4Example.PFC.exampleChannel;
D.time_ms = fig4Example.PFC.t(:);
D.targetStandardRatio = fig4Example.PFC.dRatio(:);
D.responseMean = cell2mat(arrayfun(@(x) x.chMean(fig4Example.PFC.exampleChannel, :), fig4Example.PFC.chData, "UniformOutput", false)');
D.responseSE = cell2mat(arrayfun(@(x) x.chErr(fig4Example.PFC.exampleChannel, :), fig4Example.PFC.chData, "UniformOutput", false)');
D.significance.mask = fig4Example.PFC.statMask(:);
D.significance.F = fig4Example.PFC.statF(:);
D.statWindow_ms = windowStat;
D.plot.ylim = fig4Example.PFC.yRange;
D.plot.xlim = [0, 400];
save(fullfile(figDir, "Fig4B_XX_PFC47_deviance_response.mat"), "D", "-v7.3");

% Figure 4C
D = struct();
D.meta.figure = "Figure 4";
D.meta.panel = "C";
D.meta.description = "Distribution of first significant times for deviance-related responses in AC and PFC.";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.statWindow_ms = windowStat;
D.significanceDefinition = "A channel is significant when stat.mask contains at least one significant sample from 0 to 350 ms, inclusive.";
D.table = table();
for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));
    monkeyLabel = strrep(MONKEY, "XX", "X");
    monkeyLabel = strrep(monkeyLabel, "CC", "C");
    fieldMonkey = sprintf("monkey%s", monkeyLabel);

    channelsAC = R.(MONKEY).summary.chs2AvgAC(:);
    channelsPFC = R.(MONKEY).summary.chs2AvgPFC(:);
    isSignificantAC = R.(MONKEY).summary.fMaskAC(channelsAC);
    isSignificantPFC = R.(MONKEY).summary.fMaskPFC(channelsPFC);
    firstTimeAC = R.(MONKEY).summary.firstSigTimeAC_ms(channelsAC);
    firstTimePFC = R.(MONKEY).summary.firstSigTimePFC_ms(channelsPFC);

    tableAC = table( ...
        repmat(string(monkeyLabel), numel(channelsAC), 1), ...
        repmat("AC", numel(channelsAC), 1), ...
        channelsAC, ...
        isSignificantAC, ...
        firstTimeAC, ...
        isSignificantAC, ...
        'VariableNames', ...
        {'monkey', 'area', 'channel', 'isSignificantWithinWindow', ...
         'firstSignificantTime_ms', 'includedInPanel'} ...
    );
    tablePFC = table( ...
        repmat(string(monkeyLabel), numel(channelsPFC), 1), ...
        repmat("PFC", numel(channelsPFC), 1), ...
        channelsPFC, ...
        isSignificantPFC, ...
        firstTimePFC, ...
        isSignificantPFC, ...
        'VariableNames', ...
        {'monkey', 'area', 'channel', 'isSignificantWithinWindow', ...
         'firstSignificantTime_ms', 'includedInPanel'} ...
    );

    if mIndex == 1
        D.table = [tableAC; tablePFC];
    else
        D.table = [D.table; tableAC; tablePFC];
    end
    D.(fieldMonkey).AC.channel = channelsAC;
    D.(fieldMonkey).AC.isSignificantWithinWindow = isSignificantAC;
    D.(fieldMonkey).AC.firstSignificantTime_ms = firstTimeAC;
    D.(fieldMonkey).PFC.channel = channelsPFC;
    D.(fieldMonkey).PFC.isSignificantWithinWindow = isSignificantPFC;
    D.(fieldMonkey).PFC.firstSignificantTime_ms = firstTimePFC;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.p = R.(MONKEY).summary.fig4C.p;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.stats = R.(MONKEY).summary.fig4C.stats;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.effectSize = R.(MONKEY).summary.fig4C.effectSize;
end
D.plot.binWidth_ms = 50;
D.plot.xlim_ms = [0, 400];
save(fullfile(figDir, "Fig4C_first_significant_time.mat"), "D", "-v7.3");

% Figure 4D
D = struct();
D.meta.figure = "Figure 4";
D.meta.panel = "D";
D.meta.description = "Distribution of maximum F-values for deviance-related responses in AC and PFC.";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.statWindow_ms = windowStat;
D.significanceDefinition = "The same channels marked significant within 0-350 ms for Figure 4C are included; maximum F is calculated from the unmasked stat.stat values in that window.";
D.table = table();
for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));
    monkeyLabel = strrep(MONKEY, "XX", "X");
    monkeyLabel = strrep(monkeyLabel, "CC", "C");
    fieldMonkey = sprintf("monkey%s", monkeyLabel);

    channelsAC = R.(MONKEY).summary.chs2AvgAC(:);
    channelsPFC = R.(MONKEY).summary.chs2AvgPFC(:);
    isSignificantAC = R.(MONKEY).summary.fMaskAC(channelsAC);
    isSignificantPFC = R.(MONKEY).summary.fMaskPFC(channelsPFC);
    maxF_AC_all = R.(MONKEY).summary.fmaxAC(channelsAC);
    maxF_PFC_all = R.(MONKEY).summary.fmaxPFC(channelsPFC);

    tableAC = table( ...
        repmat(string(monkeyLabel), numel(channelsAC), 1), ...
        repmat("AC", numel(channelsAC), 1), ...
        channelsAC, ...
        isSignificantAC, ...
        maxF_AC_all, ...
        isSignificantAC, ...
        'VariableNames', ...
        {'monkey', 'area', 'channel', 'isSignificantWithinWindow', ...
         'maximumFValue', 'includedInPanel'} ...
    );
    tablePFC = table( ...
        repmat(string(monkeyLabel), numel(channelsPFC), 1), ...
        repmat("PFC", numel(channelsPFC), 1), ...
        channelsPFC, ...
        isSignificantPFC, ...
        maxF_PFC_all, ...
        isSignificantPFC, ...
        'VariableNames', ...
        {'monkey', 'area', 'channel', 'isSignificantWithinWindow', ...
         'maximumFValue', 'includedInPanel'} ...
    );

    if mIndex == 1
        D.table = [tableAC; tablePFC];
    else
        D.table = [D.table; tableAC; tablePFC];
    end
    D.(fieldMonkey).AC.channel = channelsAC;
    D.(fieldMonkey).AC.isSignificantWithinWindow = isSignificantAC;
    D.(fieldMonkey).AC.maximumFValue = maxF_AC_all;
    D.(fieldMonkey).PFC.channel = channelsPFC;
    D.(fieldMonkey).PFC.isSignificantWithinWindow = isSignificantPFC;
    D.(fieldMonkey).PFC.maximumFValue = maxF_PFC_all;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.p = R.(MONKEY).summary.fig4D.p;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.stats = R.(MONKEY).summary.fig4D.stats;
    D.(sprintf("monkey%s", monkeyLabel)).statistics.effectSize = R.(MONKEY).summary.fig4D.effectSize;
end
D.plot.xlim_monkeyX = [0, 80];
D.plot.xlim_monkeyC = [0, 15];
save(fullfile(figDir, "Fig4D_maximum_F_value.mat"), "D", "-v7.3");

fprintf("Saved Figure 4 panel data to:\n%s\n", figDir);
