ccc;

%%
MATPATHs = dir("..\MAT Data\pre\single\**\*Active\**\PE Data_*.mat");
AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));

MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

[~, temp] = cellfun(@(x) getLastDirPath(x, 3), MATPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

SAVEPATHs = cellfun(@(x) getRootDirPath(fileparts(x), 1), MATPATHs, "UniformOutput", false);
SAVEPATHs = unique(strrep(SAVEPATHs, '\pre\single\', '\stat\population\'));
cellfun(@mkdir, SAVEPATHs);

%%
run("private\plotConfig.m");

windowStat = [0, 800];
step = 50;
binSize = 100;

tuningFcn = @mean;

colors = cellfun(@(x) x / 255, {[200 200 200], [0 0 0], [0 0 255], [255 128 0], [255 0 0]}, "UniformOutput", false);

%%
% for each monkey
for mIndex = 1:length(MONKEYs)
    close all;
    MATPATHsTemp = MATPATHs(contains(MATPATHs, ['\', MONKEYs{mIndex}, '\']));
    SAVEPATH = SAVEPATHs(contains(SAVEPATHs, ['\', MONKEYs{mIndex}, '\']));
    SAVEPATH = SAVEPATH{1};

    % for each area
    for aIndex = 1:length(AREAs)
        data = cellfun(@load, MATPATHsTemp(contains(MATPATHsTemp, ['_', AREAs{aIndex}, '.mat'])));
        window = data(1).windowPE;
        fs = data(1).fs;
        dRatio = data(1).dRatio;
        dRatioAll = cat(2, data.dRatioAll);
        trialsECOG = cat(1, data.trialsECOG);
        channels = 1:size(trialsECOG{1}, 1);
        t = linspace(window(1), window(2), size(trialsECOG{1}, 2));

        %% raw data wave
        clearvars chData
        for dIndex = 1:length(dRatio)
            temp = trialsECOG(dRatioAll == dRatio(dIndex));
            chData(dIndex, 1).chMean = calchMean(temp);
            chData(dIndex).chErr = calchErr(temp);
            chData(dIndex).color = colors{dIndex};
            chData(dIndex).legend = num2str(dRatio(dIndex));
        end

        plotRawWaveMulti(chData, window);
        scaleAxes("x", windowStat);
        scaleAxes("y", "on", "symOpt", "max");

        %% CBPT
        tStat = t(t >= windowStat(1) & t <= windowStat(2));
        pool = 2:length(dRatio);

        if exist(fullfile(SAVEPATH, ['PE stat_', AREAs{aIndex}, '.mat']), "file")
            load(fullfile(SAVEPATH, ['PE stat_', AREAs{aIndex}, '.mat']));
        else
            dataStat = [];

            for dIndex = 1:length(pool)
                temp = trialsECOG(dRatioAll == dRatio(pool(dIndex)));
                temp = cutData(temp, window, windowStat);

                % time 1*nSample
                dataStat(dIndex).time = tStat(:)' / 1000;
                % label nCh*1 cell
                dataStat(dIndex).label = cellfun(@(x) num2str(x), num2cell(channels(:)), 'UniformOutput', false);
                % trial nTrial*nCh*nSample
                dataStat(dIndex).trial = cell2mat(cellfun(@(x) permute(x, [3, 1, 2]), temp, "UniformOutput", false));
                % trialinfo nTrial*1
                dataStat(dIndex).trialinfo = repmat(dIndex, [length(temp), 1]);
            end
            stat = CBPT(dataStat);
            save(fullfile(SAVEPATH, ['PE stat_', AREAs{aIndex}, '.mat']), 'stat');
        end

        p = stat.stat;
        mask = stat.mask;
        V0 = p .* mask;
        windowSortCh = [0, 500];
        tIdx = fix((windowSortCh(1) - windowStat(1)) / 1000 * fs) + 1:fix((windowSortCh(2) - windowStat(1)) / 1000 * fs);
        [rankVs, chIdx] = sort(sum(mask(:, tIdx), 2), 'descend');
        rankVsTemp = sort(sum(abs(V0(:, tIdx)), 2), 'descend');
        rankV = unique(rankVs);
        rankV = rankV(arrayfun(@(x) length(rankVs(rankVs == x)) > 1, rankV));
        for index = 1:length(rankV)
            chIdxTemp = chIdx(rankVs == rankV(index));
            chIdx(rankVs == rankV(index)) = chIdxTemp(obtainArgoutN(@sort, 2, rankVsTemp(rankVs == rankV(index)), 'descend'));
        end
        V = V0(chIdx, :);

        FigMCP = figure("WindowState", "maximized");
        mSubplot(1, 1, 1, 1, [0, 0, 0, 0], [0.03, 0.01, 0.06, 0.03]);
        imagesc("XData", tStat, "YData", channels, "CData", V);
        set(gca, "XLimitMethod", "tight");
        set(gca, "YLimitMethod", "tight");
        yticks(channels);
        yticklabels(num2str(channels(chIdx)'));
        cmSig = colormap('jet');
        cmSig(1:129, :) = repmat([1 1 1], [129, 1]);
        colormap(cmSig);
        title('Raw | F-value of comparison among 4 deviant frequency ratio in all channels (significant)');
        ylabel('Ranked channels');
        xlabel('Time (ms)');
        cb = colorbar;
        cb.Label.String = '\bf{{\it{F}}-value}';
        cb.Label.Interpreter = 'latex';
        cb.Label.FontSize = 12;
        cb.Label.Position = [2.5, 0];
        cb.Label.Rotation = -90;
        scaleAxes("c", "symOpts", "max");

        %% tuning
        edges = (windowStat(1) + binSize / 2:step:windowStat(2) - binSize / 2)';
        tRanges = mat2cell([edges - binSize / 2, edges + binSize / 2], ones(length(edges), 1));
        tuning = cellfun(@(x) cellfun(@(y) tuningFcn(y(:, t >= x(1) & t <= x(2)) - chData(1).chMean(:, t >= x(1) & t <= x(2)), 2), trialsECOG, "UniformOutput", false), tRanges, "UniformOutput", false);
        tuning = cellfun(@(x) cat(2, x{:}), tuning, "UniformOutput", false);
        dIdx = arrayfun(@(x) dRatioAll == x, dRatio(:), "UniformOutput", false);
        tuning = cellfun(@(x) cellfun(@(y) x(:, y), dIdx, "UniformOutput", false), tuning, "UniformOutput", false);
        tuning = changeCellRowNum(tuning);
        tuning = cellfun(@(x) cat(3, x{:}), tuning, "UniformOutput", false); % dRatio*1 cell with nch_ntrial_ntimebin
        tuningMean = cellfun(@(x) squeeze(mean(x, 2)), tuning, "UniformOutput", false);
        tuningMean = cat(3, tuningMean{:}); % nch_ntimebin_dratio
        tuningSE = cellfun(@(x) squeeze(SE(x, 2)), tuning, "UniformOutput", false);
        tuningSE = cat(3, tuningSE{:}); % nch_ntimebin_dratio
        [Y, G] = deal(cell(length(channels), length(edges)));
        for cIndex = 1:length(channels)
            for tIndex = 1:length(edges)
                temp = cellfun(@(x) squeeze(x(cIndex, :, tIndex))', tuning, "UniformOutput", false);
                Y{cIndex, tIndex} = cat(1, temp{2:end});
                temp = rowFcn(@(x, y) x * ones(length(y{1}), 1), (1:length(temp) - 1)', temp(2:end), "UniformOutput", false);
                G{cIndex, tIndex} = cat(1, temp{:});
            end
        end
        pANOVA = cellfun(@(x, y) anova1(x, y, "off"), Y, G);
        
        figure("WindowState", "maximized");
        plotSize = autoPlotSize(length(edges));
        for tIndex = 1:length(edges)
            mSubplot(plotSize(1), plotSize(2), tIndex, "margin_top", 0.2);
            errorbar(1:length(dRatio), squeeze(tuningMean(:, tIndex, :))', squeeze(tuningSE(:, tIndex, :))', ...
                     "LineWidth", 1, "Color", "k");
            hold on;
            errorbar(1:length(dRatio), squeeze(mean(tuningMean(:, tIndex, :), 1)), squeeze(SE(tuningMean(:, tIndex, :), 1)), ...
                     "LineWidth", 2, "Color", "r");
            xticks(1:length(dRatio));
            xticklabels(num2str(dRatio(:)));
            title([num2str(tRanges{tIndex}(1)), '~', num2str(tRanges{tIndex}(2))]);
        end

        %% example channel
        exampleCh = validateInput("Input example channel: ", @(x) ismember(x, channels));
        figure("WindowState", "maximized");
        mSubplot(1, 2, 1);
        hold(gca, "on");
        for dIndex = 1:length(chData)
            plot(t, chData(dIndex).chMean(exampleCh, :), "LineWidth", 2, "Color", chData(dIndex).color, "DisplayName", chData(dIndex).legend);
        end
        xlim(windowStat);
        xlabel("Time (ms)");
        ylabel("Response (\muV)");
        yRange = scaleAxes("y", "on","symOpt", "max");
        tTemp = tStat(V0(exampleCh, :) > 0);
        b = bar(tTemp, repmat(yRange(1), [length(tTemp), 1]), 1, 'FaceColor', [0 0 0], 'EdgeColor', 'none', 'FaceAlpha', 0.1, 'ShowBaseLine', 'off');
        setLegendOff(b);
        b = bar(tTemp, repmat(yRange(2), [length(tTemp), 1]), 1, 'FaceColor', [0 0 0], 'EdgeColor', 'none', 'FaceAlpha', 0.1, 'ShowBaseLine', 'off');
        setLegendOff(b);

        clearvars mAxes
        for tIndex = 1:length(edges)
            mAxes(tIndex) = mSubplot(plotSize(1), plotSize(2), tIndex, "margin_top", 0.2, "padding_left", 0.5);
            errorbar(1:length(dRatio), squeeze(tuningMean(exampleCh, tIndex, :)), squeeze(tuningSE(exampleCh, tIndex, :)), ...
                     "LineWidth", 1, "Color", "k");
            xticks(1:length(dRatio));
            xticklabels(num2str(dRatio(:)));
            title([num2str(tRanges{tIndex}(1)), '~', num2str(tRanges{tIndex}(2)), ' | p=', num2str(pANOVA(exampleCh, tIndex))]);
        end
        scaleAxes(mAxes, "y");

        temp = arrayfun(@(x) x.chMean(exampleCh, :)', chData, "UniformOutput", false);
        resultWave = [t(:), cat(2, temp{:})];
        resultSig = [tTemp(:), repmat(yRange(2), [length(tTemp), 1])];
        resultTuning1 = [squeeze(tuningMean(exampleCh, 1, :)), squeeze(tuningSE(exampleCh, 1, :))];
        resultTuning2 = [squeeze(tuningMean(exampleCh, 3, :)), squeeze(tuningSE(exampleCh, 3, :))];
    end

end
