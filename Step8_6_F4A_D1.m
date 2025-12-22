ccc;

% XX
MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\XX\7-10Freq Active\*\PE Data_*.mat");
exampleChAC = 38;
exampleChPFC = 47;
posIndex = [3, 4];
MONKEY = 'XX';

%% 
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

BEHAVIORPATHs = cellfun(@(x) fullfile(fileparts(strrep(x, '\pre (re-referenced)\', '\pre (granger)\')), 'Behavior.mat'), MATPATHs, "UniformOutput", false);
BEHAVIORPATHs = unique(BEHAVIORPATHs);

SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (re-referenced)\single\', '\stat\population\'));
cellfun(@mkdir, SAVEPATHs);

%%
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 350];

colors = cellfun(@(x) x / 255, {[128 128 128], [0 0 0], [40 90 169], [255 128 0], [255 0 0]}, "UniformOutput", false);

%% Behavior
bdata = cellfun(@load, BEHAVIORPATHs, "ErrorHandler", @mErrorFcn);
if isstruct(bdata)
    dRatio = bdata(1).dRatio;
    ratio = cat(2, bdata.ratio);
    RT = cat(2, bdata.RT);
    RT = mu.rowfun(@(x) cat(1, x{:}), RT, "UniformOutput", false);
    
    figure;
    mu.subplot(2, 2, 1);
    plot(1:length(dRatio), ratio, "r.-", "LineWidth", 2, "MarkerSize", 15);
    xticks(1:length(dRatio));
    xticklabels(num2str(dRatio'));
    xlabel("f_{DEV}/f_{STD}");
    ylabel("Ratio of deviant frequency detection");
    for dIndex = 2:length(dRatio)
        mu.subplot(length(dRatio) - 1, 2, 2 * (dIndex - 1), "margin_bottom", 0.35);
        rasterData.X = num2cell(RT{dIndex - 1});
        mu.rasterplot(rasterData, 30);
        xlim([0, 600]);
        xlabel("RT (ms)");
        yticklabels('');
        mu.addLines(gca, struct("X", mean(RT{dIndex - 1}), ...
            "color", "r", "style", "-", "width", 2));
        title(['f_{DEV}/f_{STD}=', num2str(dRatio(dIndex)), ' | mean at ', num2str(mean(RT{dIndex - 1})), ' ms']);
    
        yyaxis(gca, "right")
        histogram(RT{dIndex - 1}, "BinWidth", 25, "FaceColor", "b", "FaceAlpha", 0.1);
    end
end

%%
for aIndex = 1:length(AREAs)
    data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREAs{aIndex}, '.mat'])));
    window = data(1).windowPE;
    fs = data(1).fs;
    dRatio = data(1).dRatio;
    dRatioAll = cat(2, data.dRatioAll);
    trialsECOG = cat(1, data.trialsECOG);
    channels = 1:size(trialsECOG{1}, 1);
    t = linspace(window(1), window(2), size(trialsECOG{1}, 2));

    % raw wave - all channels
    clearvars chData
    for dIndex = 1:length(dRatio)
        trialsECOG_group{dIndex, 1} = trialsECOG(dRatioAll == dRatio(dIndex));
        chData(dIndex, 1).chMean = mu.calchMean(trialsECOG_group{dIndex});
        chData(dIndex).chErr = mu.calchErr(trialsECOG_group{dIndex});
        chData(dIndex).color = colors{dIndex};
        chData(dIndex).legend = num2str(dRatio(dIndex));
    end

    % plotRawWaveMulti(chData, window);
    % mu.scaleAxes("x", [0, 800]);
    % mu.scaleAxes("y", "on", "symOpt", "max");

    % raw wave - example channel
    exampleCh = eval(['exampleCh', AREAs{aIndex}]);
    chDataTemp = chData;
    chDataTemp = mu.addfield(chDataTemp, "chMean", arrayfun(@(x) x.chMean(exampleCh, :), chData, "UniformOutput", false));
    chDataTemp = mu.addfield(chDataTemp, "chErr", arrayfun(@(x) x.chErr(exampleCh, :), chData, "UniformOutput", false));
    mu_plotWaveArray(chDataTemp, window, "LineWidth", 0.75);
    mu.scaleAxes("x", [0, 800]);
    mu.scaleAxes("y", "on");

    % raw wave stat
    if exist(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "file")
        load(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    else
        cfg = [];
        cfg.minnbchan = 1;
        stat = CBPT(cfg, trialsECOG_group{:});
        save(fullfile(SAVEPATHs{1}, ['PE stat_', AREAs{aIndex}, '.mat']), "stat");
    end

    ax = gca;
    figure;
    mu.subplot(1, 1, 1, [0.6, 0.8]);
    mu.copyaxes(ax, gca);
    xlim([0, 400]);
    xticks(0:100:400);
    temp = compose('%d', 0:100:400);
    temp(2:2:end) = {''};
    xticklabels(temp);
    if aIndex == 1
        yRange = mu.scaleAxes("y", "on", [-1, inf]);
    else
        ylim(yRange);
    end
    yticks(-1:0.5:1);
    temp = compose('%d', -1:0.5:1);
    temp(2:2:end) = {''};
    yticklabels(temp);
    hold on;
    plot(t(stat.mask(exampleCh, :)), (yRange(1) + diff(yRange) * 0.01) * ones(nnz(stat.mask(exampleCh, :)), 1), ...
         "Marker", "square", ...
         "MarkerEdgeColor", "none", ...
         "LineStyle", "none", ...
         "MarkerFaceColor", [0.99 0.73 0.2], "MarkerSize", 4);
    title('');
    mu.setAxes("default");
    
    if aIndex == 1
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 4A.pdf', 80, 50);
    else
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 4B.pdf', 80, 50);
    end

end

%% 
statAC = load(fullfile(SAVEPATHs{1}, 'PE stat_AC.mat')).stat;
statPFC = load(fullfile(SAVEPATHs{1}, 'PE stat_PFC.mat')).stat;

% AC
maskAC = statAC.mask;
fAC = statAC.stat .* maskAC;
temp = mu.rowfun(@(x) find(x > 0, 1), fAC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxAC, chIdxAC] = sort(temp, "ascend");
fmaxAC = max(statAC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskAC = t(temp) < windowStat(2);

% PFC
maskPFC = statPFC.mask;
fPFC = statPFC.stat .* maskPFC;
temp = mu.rowfun(@(x) find(x > 0, 1), fPFC, "UniformOutput", false);
temp(cellfun(@isempty, temp)) = {1000};
temp = cat(1, temp{:});
[sigTimeIdxPFC, chIdxPFC] = sort(temp, "ascend");
fmaxPFC = max(statPFC.stat(:, t >= windowStat(1) & t <= windowStat(2)), [], 2);
fMaskPFC = t(temp) < windowStat(2);

save(['PE ', MONKEY, '.mat'], "fmaxAC", "fmaxPFC", "fMaskAC", "fMaskPFC");

%% Sig time / F value hist
figure;
mu.subplot(2, 1, 1, [0.6, 0.8]);
X = [t(sigTimeIdxAC); t(sigTimeIdxPFC)];
mu.histogram(X, "BinWidth", 50, ...
    "FaceColor", {[0.53 0.16 0.55], [0.3 0.72 0.28]}, ...
    "DisplayName", {'AC', 'PFC'}, ...
    "BinSpace", 0.2);
xlim([0, 400]);
xticks(0:100:400);
temp = compose('%d', 0:100:400);
temp(2:2:end) = {''};
xticklabels(temp);
ylim([0, 40]);
yticks(0:20:40);
[p_sigtime, stats_sigtime, effectSize_sigtime] = mu.ranksum(X(1, X(1, :) <= windowStat(2)), X(2, X(2, :) <= windowStat(2)));

mu.subplot(2, 1, 2, [0.6, 0.8]);
tIdx = t >= windowStat(1) & t <= windowStat(2);
X = [max(fAC(:, tIdx), [], 2)'; max(fPFC(:, tIdx), [], 2)'];
X = mu.rowfun(@(x) x(x > 0)', X, "UniformOutput", false);
mu.histogram(X, "FaceColor", {[0.53 0.16 0.55], [0.3 0.72 0.28]}, "BinSpace", 0.2);
xlim([0, 80]);
xticks(0:20:80);
ylim([0, 40]);
yticks(0:20:40);
[p_fval, stats_fval, effectSize_fval] = mu.ranksum(X{1}, X{2});
mu.setAxes(gcf, "default");
mu.exportFigure2PDF(gcf, sprintf('..\\Figures\\final output\\Figure 4C&D-%s.pdf', MONKEY), 80, 60);
