ccc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Passive\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs(1:2) = []; % maintain 1.04, 1.06 and 1.08
% DIFFPATHs(1:4) = []; % maintain 1.06 and 1.08

%% Params
alphaVal = 0.05;

MONKEYs = {'CC'; 'XX'};

run("private\plotConfig.m");

%% Load
for index = 1:length(DIFFPATHs)
    data(index, 1) = load(DIFFPATHs{index});
end

varNames = fieldnames(data);
varNames(matches(varNames, regexpPattern("^grangerspctrm.*$")) | ...
         matches(varNames, regexpPattern("^chs2Avg.*$")) | ...
         matches(varNames, regexpPattern("monkeyID"))) = [];
mu.parsestruct(data(1), varNames{:});
dirNames = fieldnames(data);
dirNames = dirNames(matches(dirNames, regexpPattern("^grangerspctrm_.*$")));

%% 
tRanges = tRanges(1:4);
edges = edges(1:4);
fRanges = fRanges(2:end);
fBands = fBands(2:end);
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

for index = 1:length(data)

    for dIndex = 1:length(dirNames)
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(3, data(index).(dirNames{dIndex}){:});
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, x, :), 2), fIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(2, data(index).(dirNames{dIndex}){:});
    end

end
nTime = length(tIdx);
nFreq = length(fIdx);

% nTime = length(t);
% nFreq = length(f);

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);

%% corr - two ratios - time
monkeyIDs = unique([data.monkeyID])';

for mIndex = 1:length(monkeyIDs)
    dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));
    pairs = nchoosek(1:length(dataTemp), 2);
    npair = size(pairs, 1);

    if mIndex == 1
        [rho, p] = deal(zeros(nTime, nTime, nFreq, nDir, npair, length(monkeyIDs)));
    end

    for pIndex = 1:npair
        temp = dataTemp(pairs(pIndex, :));

        for dIndex = 1:nDir
            grangerspctrmTemp = cat(4, temp.(dirNames{dIndex})); % chan_freq_time_dratio
            for fIndex = 1:nFreq
                [rho(:, :, fIndex, dIndex, pIndex, mIndex), ...
                 p(:, :, fIndex, dIndex, pIndex, mIndex)] = corr(squeeze(grangerspctrmTemp(:, fIndex, :, 1)), ... ratio 1
                                                                 squeeze(grangerspctrmTemp(:, fIndex, :, 2)), ... ratio 2
                                                                 "type", "Spearman", "tail", "right");
            end
        end

    end
    
end

%% plot
% p [time, time, freq, dir, dratio, monkey]
clearvars ax

mask = p < alphaVal;
maskBoth = all(mask, [5, 6]);

for mIndex = 1:length(monkeyIDs)
    figure;
    for dIndex = 1:nDir
        for fIndex = 1:nFreq
            ax(fIndex, dIndex, mIndex) = mu.subplot(nDir, nFreq, nFreq * (dIndex - 1) + fIndex, "shape", "square-min", "margin_top", 0.2);
            hold(ax(fIndex, dIndex, mIndex), "on");
            temp = squeeze(mean(rho(:, :, fIndex, dIndex, :, mIndex), 5));
            imagesc("XData", edges, "YData", edges, "CData", temp);
            
            % significant in one monkey
            [Y, X] = find(squeeze(all(mask(:, :, fIndex, dIndex, :, mIndex), 5)) & ~maskBoth(:, :, fIndex, dIndex));
            % arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "o", ...
            %                                           "MarkerFaceColor", "w", ...
            %                                           "MarkerEdgeColor", "k", ...
            %                                           "MarkerSize", 5), X, Y); % matlab
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "o", ...
                                                      "MarkerFaceColor", "w", ...
                                                      "MarkerEdgeColor", "k", ...
                                                      "MarkerSize", 2, ...
                                                      "LineWidth", 0.3), X, Y); % pdf

            % significant in both monkeys
            [Y, X] = find(maskBoth(:, :, fIndex, dIndex));
            % arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "pentagram", ...
            %                                           "MarkerFaceColor", "w", ...
            %                                           "MarkerEdgeColor", "k", ...
            %                                           "MarkerSize", 14), X, Y); % matlab
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "pentagram", ...
                                                      "MarkerFaceColor", "w", ...
                                                      "MarkerEdgeColor", "k", ...
                                                      "MarkerSize", 5, ...
                                                      "LineWidth", 0.3), X, Y); % pdf
            
            set(gca, "XLimitMethod", "tight");
            set(gca, "YLimitMethod", "tight");

            % if dIndex == 1
            %     title(fBands{fIndex});
            % end
            % if fIndex == 1
            %     ylabel(dirs{dIndex});
            % end

            xticklabels('');
            yticklabels('');
            set(gca, "Box", "on");
            set(gca, "LineWidth", 1);
            set(gca, "XColor", [0, 0, 0]);
            set(gca, "YColor", [0, 0, 0]);
        end
    end

    cRange = mu.scaleAxes("c", [0, inf]);
    cRange = ceil(cRange * 10) / 10;
    mu.scaleAxes("c", cRange);
    mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "Format", "%.1f");
    colormap(slanCM('YlOrRd'));

    % mu.addTitle(['Predictive error | ', MONKEYs{mIndex}], "FontSize", 14, "FontWeight", "bold");

    if strcmp(MONKEYs{mIndex}, 'XX')
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 9-XX.pdf', 130, 65);
    else
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 9-CC.pdf', 130, 65);
    end
end
