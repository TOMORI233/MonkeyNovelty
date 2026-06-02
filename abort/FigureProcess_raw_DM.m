ccc;
% clear; clc;

% CC
MATPATHs = dir("..\MAT Data\pre (granger)\single\CC\7-10Freq Active\*\DM zscore Data_*.mat");
exampleChAC = 6;
exampleChPFC = 12;
posIndex = [1, 2];
MONKEY = 'CC';

% XX
% MATPATHs = dir("..\MAT Data\pre (granger)\single\XX\7-10Freq Active\*\DM zscore Data_*.mat");
% exampleChAC = 42;
% exampleChPFC = 20;
% posIndex = [3, 4];
% MONKEY = 'XX';

%%
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

SAVEPATHs = cellfun(@(x) mu.getrootpath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre (granger)\single\', '\stat\population\'));
cellfun(@mkdir, SAVEPATHs);

%%
run("private\plotConfig.m");

alphaVal = 0.05;
windowStat = [0, 500];
step = 50;
binSize = 100;
edges = windowStat(1) + binSize / 2:step:windowStat(2) - binSize / 2;
nperm = 1e3;

tuningFcn = @mean;

colors = cellfun(@(x) x / 255, {[200 200 200], [0 0 0], [0 0 255], [255 128 0], [255 0 0]}, "UniformOutput", false);

%%
for aIndex = 1:length(AREAs)
    data = cellfun(@load, MATPATHs(contains(MATPATHs, ['_', AREAs{aIndex}, '.mat'])));
    window = data(1).windowDM;
    fs = data(1).fs;
    trialsECOG_C = cat(1, data.trialsECOG_C);
    trialsECOG_W = cat(1, data.trialsECOG_W);
    channels = 1:size(trialsECOG_C{1}, 1);
    t = linspace(window(1), window(2), size(trialsECOG_C{1}, 2));

    %% raw wave - all channels
    chData(1).chMean = calchMean(trialsECOG_C);
    chData(1).chErr = calchErr(trialsECOG_C);
    chData(1).color = "r";
    chData(1).legend = "Correct";
    chData(2).chMean = calchMean(trialsECOG_W);
    chData(2).chErr = calchErr(trialsECOG_W);
    chData(2).color = "k";
    chData(2).legend = "Incorrect";

    plotRawWaveMulti(chData, window);
    scaleAxes("x", [0, 500]);
    scaleAxes("y", "on", "symOpt", "max");

    %% raw wave - example channel
    exampleCh = eval(['exampleCh', AREAs{aIndex}]);
    chDataTemp = chData;
    chDataTemp = addfield(chDataTemp, "chMean", arrayfun(@(x) x.chMean(exampleCh, :), chData, "UniformOutput", false));
    chDataTemp = addfield(chDataTemp, "chErr", arrayfun(@(x) x.chErr(exampleCh, :), chData, "UniformOutput", false));
    plotRawWaveMulti(chDataTemp, window);
    title([AREAs{aIndex}, ' #', num2str(exampleCh)]);
    scaleAxes("x", [0, 500]);
    scaleAxes("y", "on");

    res_chMean{aIndex, 1} = [t(:), cat(1, chDataTemp.chMean)'];

    %% raw wave stat
    % if exist(fullfile(SAVEPATHs{1}, ['DM stat_', AREAs{aIndex}, '.mat']), "file")
    %     load(fullfile(SAVEPATHs{1}, ['DM stat_', AREAs{aIndex}, '.mat']), "stat");
    % else
    %     cfg = [];
    %     cfg.minnbchan = 1;
    %     stat = mu_cbpt(cfg, trialsECOG_C, trialsECOG_W);
    %     save(fullfile(SAVEPATHs{1}, ['DM stat_', AREAs{aIndex}, '.mat']), "stat");
    % end
    % addBars2Axes(t(stat.mask(exampleCh, :)), "y");

    %% choice probability
    if exist(fullfile(SAVEPATHs{1}, ['DM dp_', AREAs{aIndex}, '.mat']), "file")
        load(fullfile(SAVEPATHs{1}, ['DM dp_', AREAs{aIndex}, '.mat']), "resDP");
    else
        resDP = struct("v", cell(length(edges), 1), ...
                       "p", cell(length(edges), 1), ...
                       "window", cell(length(edges), 1));
        for wIndex = 1:length(edges)
            windowDRP = [edges(wIndex) - binSize / 2, edges(wIndex) + binSize / 2];
            tempC = mu.cutdata(trialsECOG_C, window, windowDRP);
            tempW = mu.cutdata(trialsECOG_W, window, windowDRP);
    
            nTrialC = length(tempC);
            nTrialW = length(tempW);
            G = [ones(nTrialC, 1); zeros(nTrialW, 1)];
    
            % convert to channel-by-trial
            tempC = changeCellRowNum(tempC);
            tempW = changeCellRowNum(tempW);
    
            % average
            tempC = cellfun(@(x) mean(x, 2), tempC, "UniformOutput", false);
            tempW = cellfun(@(x) mean(x, 2), tempW, "UniformOutput", false);
    
            % loop for each channel
            temp = cellfun(@(x, y) DPcal([[x; y], G], nperm), tempC, tempW);
    
            resDP(wIndex).v = [temp.value]';
            resDP(wIndex).p = [temp.p]';
            resDP(wIndex).window = windowDRP;
        end
        save(fullfile(SAVEPATHs{1}, ['DM dp_', AREAs{aIndex}, '.mat']), "resDP");
    end

    FigDRP = figure;
    maximizeFig(FigDRP);
    sz = 80;
    for cIndex = 1:length(channels)
        mAxe = mu.subplot(FigDRP, 8, 8, cIndex);
        hold(mAxe, "on");
        V_s = [];
        W_s = [];
        V_ns = [];
        W_ns = [];
        for wIndex = 1:length(resDP)
            if resDP(wIndex).p(cIndex) < alphaVal
                V_s = [V_s; resDP(wIndex).v(cIndex)];
                W_s = [W_s; mean(resDP(wIndex).window)];
            else
                V_ns = [V_ns; resDP(wIndex).v(cIndex)];
                W_ns = [W_ns; mean(resDP(wIndex).window)];
            end
        end
        scatter(W_s, V_s, sz, "black", "filled");
        scatter(W_ns, V_ns, sz, "black");
        X = cellfun(@mean, {resDP.window});
        Y = cellfun(@(x) x(cIndex), {resDP.v});
        plot(X, Y, "k", "LineWidth", 1);

        if ~ismember(cIndex, eval(['badChs', MONKEY, '_', AREAs{aIndex}]))
            title(['CH ', num2str(cIndex)]);
        else
            title(['CH ', num2str(cIndex), ' (bad)']);
        end

        if cIndex < 57
            xticklabels('');
        end

        if cIndex == exampleCh
            res_dp_s{aIndex, 1} = [W_s, V_s];
            res_dp_ns{aIndex, 1} = [W_ns, V_ns];
            res_dp_all{aIndex, 1} = [edges(:), arrayfun(@(x) x.v(cIndex), resDP)];
        end
    end
    scaleAxes(FigDRP, "y");
    lines = struct("Y", 0.5);
    mu.addLines(FigDRP, lines);

    %% 
    mu.rowfun(@(x, y) abs(x(find(y < alphaVal, 1)) - 0.5), [resDP.v], [resDP.p], "UniformOutput", false);
    mu.rowfun(@(x) edges(find(x < alphaVal, 1)), [resDP.p], "UniformOutput", false);

    %% Topo of DP
    % figure;
    % for wIndex = 1:length(resDP)
    %     ax(wIndex) = mu.subplot(1, length(resDP), wIndex, "shape", "square-min");
    %     plotTopo(abs(resDP(wIndex).v - 0.5), [8, 8], "contourOpt", "on", "contourVal", resDP(wIndex).p < alphaVal, "contourTh", 0.45);
    %     % title(['[', num2str(resDP(wIndex).window(1)), ' ', num2str(resDP(wIndex).window(2)), ']']);
    %     % if wIndex == length(resDP)
    %     %     mColorbar;
    %     % end
    %     layAx(wIndex) = plotLayout(gca, posIndex(aIndex));
    % end
    % cRange = scaleAxes(ax, "c", "on", "ignoreInvisible", false);
    % 
    % for wIndex = 1:length(resDP)
    %     mExportgraphics([ax(wIndex), layAx(wIndex)], ['..\Figures\granger final output\', MONKEY, '\DM dp topo ', AREAs{aIndex}, '-', num2str(wIndex), '.jpg'], ...
    %                    "Resolution", 600);
    % end
    % exportcolorbar(cRange, ['..\Figures\granger final output\', MONKEY, '\DM dp topo ', AREAs{aIndex}, ' colorbar.jpg']);
    % mu.print(gcf, ['..\Figures\granger final output\', MONKEY, '\DM dp topo ', AREAs{aIndex}, '.jpg'], "-djpeg", "-r600");
end