%%% Step8_6_SF7
% Supplementary Figure 7A-D

ccc;

%% Settings
run("private\plotConfig.m");

monkeys = ["XX", "CC"];
alphaVal = 0.05;
windowStat = [0, 350]; % ms
T = 10e3; % ms

exampleCh.XX.AC = 38;
exampleCh.XX.PFC = 47;

colors.XX = {[35 71 153], [244 179 179], [240 133 25], [233 90 111], [230 33 41]};
colors.XX = cellfun(@(x) x / 255, colors.XX, "UniformOutput", false);
colors.CC = cellfun(@(x) x / 255, {[128 128 128], [0 0 0], [40 90 169], [255 128 0], [255 0 0]}, "UniformOutput", false);

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_07");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Compute all CWT data
R = struct();

for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));

    MATPATHs0 = dir(fullfile("..", "MAT Data", "pre (re-referenced)", "single", MONKEY, "7-10Freq Active", "*", "PE Data_*.mat"));
    AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs0, "UniformOutput", false));
    MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs0, "UniformOutput", false);

    R.(MONKEY).MONKEY = MONKEY;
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
            chData(dIndex).color = colors.(MONKEY){dIndex};
            chData(dIndex).legend = num2str(dRatio(dIndex));
        end

        [~, f] = mu.cwt(chData(1).chMean(1, :), fs, ...
            "tPad", T / 1e3, ...
            "mode", "CPU", ...
            "outType", "freq");

        cwtres = cellfun(@(x) mu.cwt(x, fs, 10, ...
            "tPad", T / 1e3, ...
            "mode", "GPU", ...
            "outType", "amp"), ...
            {chData.chMean}', ...
            "UniformOutput", false);

        cwtres = cellfun(@squeeze, cwtres, "UniformOutput", false);
        dcwtres = cellfun(@(x) x - cwtres{1}, cwtres(2:end), "UniformOutput", false);

        R.(MONKEY).(AREA).data = data;
        R.(MONKEY).(AREA).window = window;
        R.(MONKEY).(AREA).fs = fs;
        R.(MONKEY).(AREA).dRatio = dRatio;
        R.(MONKEY).(AREA).dRatioAll = dRatioAll;
        R.(MONKEY).(AREA).channels = channels;
        R.(MONKEY).(AREA).t = t;
        R.(MONKEY).(AREA).f = f;
        R.(MONKEY).(AREA).chData = chData;
        R.(MONKEY).(AREA).cwtres = cwtres;
        R.(MONKEY).(AREA).dcwtres = dcwtres;
    end
end

%% Plot SFigure 7A-B, example delta-magnitude TFR maps in monkey X
sf7Example = struct();

for aIndex = 1:2
    if aIndex == 1
        AREA = 'AC';
        panelID = "A";
        exampleChannel = exampleCh.XX.AC;
        pdfPath = '..\Docs\Figures\pdf\single\SFigure 7A.pdf';
    else
        AREA = 'PFC';
        panelID = "B";
        exampleChannel = exampleCh.XX.PFC;
        pdfPath = '..\Docs\Figures\pdf\single\SFigure 7B.pdf';
    end

    t = R.XX.(AREA).t;
    f = R.XX.(AREA).f;
    window = R.XX.(AREA).window;
    dRatio = R.XX.(AREA).dRatio;
    dcwtres = R.XX.(AREA).dcwtres;

    Figs = cellfun(@(x) mu_plotTFR(x, f, window, ...
        "Channels", exampleChannel, ...
        "GridSize", [1, 1]), ...
        dcwtres);

    mu.scaleAxes(Figs, "x", [0, 400]);
    mu.scaleAxes(Figs, "y", [-inf, 70]);
    cRange = mu.scaleAxes(Figs, "c", "symOpt", "max");

    ax0 = findall(Figs, "Type", "Axes");
    FigInt = figure;

    for dIndex = 2:numel(dRatio)
        ax = mu.subplot(1, numel(dRatio) - 1, dIndex - 1, [0.9, 0.4]);
        ax = mu.copyaxes(ax0(dIndex - 1), ax);
        title(ax, num2str(dRatio(dIndex)));
        yticks(ax, 2.^(-1:2:5));
        set(ax, "YMinorTick", "off");
        ax.XTickLabelRotationMode = "manual";
        xticks(ax, 0:100:400);
        tempTick = compose('%g', 0:100:400);
        tempTick(2:2:end) = {''};
        xticklabels(ax, tempTick);

        if dIndex == 2
            ylabel("F (Hz)");
        else
            yticklabels('');
        end
    end

    colormap('jet');
    close(Figs);
    mu.setPlotMode(FigInt, "pdf");
    mu.exportFigure2PDF(FigInt, pdfPath, 140, 40);

    sf7Example.(AREA).panelID = panelID;
    sf7Example.(AREA).exampleChannel = exampleChannel;
    sf7Example.(AREA).t = t;
    sf7Example.(AREA).f = f;
    sf7Example.(AREA).window = window;
    sf7Example.(AREA).dRatio = dRatio;
    sf7Example.(AREA).dcwtres = dcwtres;
    sf7Example.(AREA).cRange = cRange;
end

%% Plot SFigure 7C-D, band-level statistics
for mIndex = 1:numel(monkeys)
    MONKEY = char(monkeys(mIndex));

    if strcmp(MONKEY, "XX")
        panelID = "C";
        panelPrefix = "SFigure 7CD-CC";
    else
        panelID = "D";
        panelPrefix = "SFigure 7CD-XX";
    end

    for aIndex = 1:numel(R.(MONKEY).AREAs)
        AREA = R.(MONKEY).AREAs{aIndex};
        cwtres = R.(MONKEY).(AREA).cwtres;
        f = R.(MONKEY).(AREA).f;
        t = R.(MONKEY).(AREA).t;

        FigStat = figure;
        mu.subplot(FigStat, 1, 1, 1, "shape", "square-min");

        resStat = plotPE_TFRBandStats(cwtres, f, t, ...
            "timeWin", windowStat, ...
            "chIdx", eval([MONKEY, '_chs2Avg', AREA]), ...
            "titleText", AREA, ...
            "test", "ttest", ...
            "doFDR", true, ...
            "showText", false);

        cRange = clim(gca);
        colormap(flipud(slanCM('RdYlBu')));
        mu.setPlotMode(FigStat, "pdf");
        mu.exportFigure2PDF(FigStat, ['..\Docs\Figures\pdf\single\', char(panelPrefix), '-', AREA, '.pdf'], 60, 65);

        R.(MONKEY).(AREA).bandStats.panelID = panelID;
        R.(MONKEY).(AREA).bandStats.resStat = resStat;
        R.(MONKEY).(AREA).bandStats.cRange = cRange;
    end
end

%% Save panel-level Zenodo data
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

% SFigure 7A
D = struct();
D.meta.figure = "Supplementary Figure 7";
D.meta.panel = "A";
D.meta.description = "Example AC channel from monkey X showing deviant-minus-standard time-frequency magnitude maps for each deviant ratio.";
D.meta.monkey = "X";
D.meta.area = "AC";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.channel = sf7Example.AC.exampleChannel;
D.time_ms = sf7Example.AC.t(:);
D.freq_Hz = sf7Example.AC.f(:);
D.targetStandardRatio = sf7Example.AC.dRatio(2:end).';
for dIndex = 1:numel(sf7Example.AC.dcwtres)
    D.deltaMagnitude{dIndex, 1} = squeeze(sf7Example.AC.dcwtres{dIndex}(sf7Example.AC.exampleChannel, :, :));
end
D.unit = "CWT magnitude difference, deviant minus standard";
D.plot.cLim = sf7Example.AC.cRange;
D.plot.xlim_ms = [0, 400];
D.plot.freqRange_Hz = [0, 70];
save(fullfile(figDir, "SFig7A_XX_AC38_delta_magnitude_TFR.mat"), "D", "-v7.3");

% SFigure 7B
D = struct();
D.meta.figure = "Supplementary Figure 7";
D.meta.panel = "B";
D.meta.description = "Example PFC channel from monkey X showing deviant-minus-standard time-frequency magnitude maps for each deviant ratio.";
D.meta.monkey = "X";
D.meta.area = "PFC";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.channel = sf7Example.PFC.exampleChannel;
D.time_ms = sf7Example.PFC.t(:);
D.freq_Hz = sf7Example.PFC.f(:);
D.targetStandardRatio = sf7Example.PFC.dRatio(2:end).';
for dIndex = 1:numel(sf7Example.PFC.dcwtres)
    D.deltaMagnitude{dIndex, 1} = squeeze(sf7Example.PFC.dcwtres{dIndex}(sf7Example.PFC.exampleChannel, :, :));
end
D.unit = "CWT magnitude difference, deviant minus standard";
D.plot.cLim = sf7Example.PFC.cRange;
D.plot.xlim_ms = [0, 400];
D.plot.freqRange_Hz = [0, 70];
save(fullfile(figDir, "SFig7B_XX_PFC47_delta_magnitude_TFR.mat"), "D", "-v7.3");

% SFigure 7C
D = struct();
D.meta.figure = "Supplementary Figure 7";
D.meta.panel = "C";
D.meta.description = "Band-level deviant-minus-standard time-frequency magnitude statistics for monkey X.";
D.meta.monkey = "X";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.statWindow_ms = windowStat;
D.AC.resStat = R.XX.AC.bandStats.resStat;
D.AC.cRange = R.XX.AC.bandStats.cRange;
D.PFC.resStat = R.XX.PFC.bandStats.resStat;
D.PFC.cRange = R.XX.PFC.bandStats.cRange;
D.test = "one-sample right-tailed t-test against zero with FDR correction, as implemented in plotPE_TFRBandStats";
save(fullfile(figDir, "SFig7C_XX_band_statistics.mat"), "D", "-v7.3");

% SFigure 7D
D = struct();
D.meta.figure = "Supplementary Figure 7";
D.meta.panel = "D";
D.meta.description = "Band-level deviant-minus-standard time-frequency magnitude statistics for monkey C.";
D.meta.monkey = "C";
D.meta.condition = "Active";
D.meta.createdAt = createdAt;
D.meta.sourceScript = sourceScript;
D.statWindow_ms = windowStat;
D.AC.resStat = R.CC.AC.bandStats.resStat;
D.AC.cRange = R.CC.AC.bandStats.cRange;
D.PFC.resStat = R.CC.PFC.bandStats.resStat;
D.PFC.cRange = R.CC.PFC.bandStats.cRange;
D.test = "one-sample right-tailed t-test against zero with FDR correction, as implemented in plotPE_TFRBandStats";
save(fullfile(figDir, "SFig7D_CC_band_statistics.mat"), "D", "-v7.3");

fprintf("Saved Supplementary Figure 7 panel data to:\n%s\n", figDir);
