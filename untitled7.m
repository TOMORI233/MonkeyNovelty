clear; clc;

%% 
GRANGERPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\average\**\*Active\grangerres.mat");

GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
[~, temp] = cellfun(@(x) getLastDirPath(x, 4), GRANGERPATHs, "UniformOutput", false);
nSTDs = cellfun(@(x) str2double(x{1}), temp);

%% 
alphaVal = 0.05;

run("private\plotConfig.m");

MONKEYs = {'CC'; 'XX'};

%% 
for index = 1:length(GRANGERPATHs)
    data(index) = load(GRANGERPATHs{index});
end

% abort stdNum=10
% data([1, 2]) = [];
% nSTDs([1, 2]) = []; 

ISI = data(1).ISI;

binSize = 100; % ms
step = 100; % ms

channels = 1:64;

order_selected = [1, min(nSTDs) - 1];

%%
varNames = fieldnames(data);
dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));

for index = 1:length(data)
    t = data(index).t;
    f = data(index).f;

    edges = ISI * (order_selected(1) - 1):step:ISI * order_selected(2);
    tIdx = arrayfun(@(x) t >= x & t < x + binSize, edges, "UniformOutput", false);
    data(index).t = edges;

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    for dIndex = 1:length(dirNames)
        % data(index).(dirNames{dIndex}) = data(index).(dirNames{dIndex})(:, :, tIdx);
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(3, data(index).(dirNames{dIndex}){:});
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, x, :), 2), fIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(2, data(index).(dirNames{dIndex}){:});
    end

end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);
nTime = length(tIdx);
nFreq = length(fIdx);

topos = cellfun(@(x) x(strfind(x, 'topo') + 4:end), dirNames, "UniformOutput", false);

%% corr - two directions - time
monkeyIDs = unique([data.monkeyID])';

for mIndex = 1:length(monkeyIDs)
    dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));

    % average across nSTDs
    dataTemp2 = dataTemp(1);
    for dIndex = 1:nDir
        dataTemp2.(dirNames{dIndex}) = squeeze(mean(cat(4, dataTemp.(dirNames{dIndex})), 4));
    end

    if mIndex == 1
        [rho, p] = deal(zeros(nTime, nTime, nFreq, nDir / 2, length(monkeyIDs)));
    end

    for fIndex = 1:nFreq
        for dIndex = 1:nDir / 2 % for each area
            [rho(:, :, fIndex, dIndex, mIndex), ...
               p(:, :, fIndex, dIndex, mIndex)] = corr(squeeze(dataTemp2.(dirNames{dIndex})(:, fIndex, :)), ... % AC->PFC
                                                       squeeze(dataTemp2.(dirNames{dIndex + 2})(:, fIndex, :)), ... % PFC->AC
                                                       "type", "Spearman", "tail", "right");
        end
    end

end

%% plot
% p [time, time, freq, area, monkey]
mask = p < alphaVal;
maskBoth = all(mask, 5);

for mIndex = 1:length(monkeyIDs)
    figure;
    for dIndex = 1:nDir / 2
        for fIndex = 2:nFreq
            temp = squeeze(rho(:, :, fIndex - 1, dIndex, mIndex));

            ax(fIndex - 1, dIndex, mIndex) = mSubplot(nDir / 2, nFreq - 1, (nFreq - 1) * (dIndex - 1) + fIndex - 1, "shape", "square-min", "margin_top", 0.2, "padding_right", 0.05);
            hold(ax(fIndex - 1, dIndex, mIndex), "on");
            imagesc("XData", edges, "YData", edges, "CData", temp);
            
            % significant in one monkey
            [Y, X] = find(mask(:, :, fIndex - 1, dIndex, mIndex) & ~maskBoth(:, :, fIndex - 1, dIndex));
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "o", "MarkerFaceColor", "w", "MarkerEdgeColor", "k", "MarkerSize", 2), X, Y);

            % significant in both monkeys
            [Y, X] = find(maskBoth(:, :, fIndex - 1, dIndex));
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "pentagram", "MarkerFaceColor", "w", "MarkerEdgeColor", "k", "MarkerSize", 4), X, Y);
            
            set(ax(fIndex - 1, dIndex, mIndex), "XLimitMethod", "tight");
            set(ax(fIndex - 1, dIndex, mIndex), "YLimitMethod", "tight");
            xticks(ax(fIndex - 1, dIndex, mIndex), edges);
            yticks(ax(fIndex - 1, dIndex, mIndex), edges);
            if dIndex == 1
                title(ax(fIndex - 1, dIndex, mIndex), fBands{fIndex});
            end
            if fIndex == 2
                ylabel(ax(fIndex - 1, dIndex, mIndex), dirs{dIndex + 2});
            end
            xlabel(dirs{dIndex});
        end
    end

    % cRange(mIndex, :) = scaleAxes("c", "off", "cutoffRange", [0, inf]);
    cRange(mIndex, :) = scaleAxes("c", "off", "symOpt", "max");
    colormap(slanCM('YlOrRd'));
    % colormap(slanCM('PuBu'));

    cb = colorbar("Position", [0.95, 0.1, 0.01, 0.8]);
    cb.Label.String = 'Spearman''s \rho';
    cb.Label.FontSize = 12;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';

    addTitle2Fig(['Prediction | ', MONKEYs{mIndex}], "FontSize", 14, "FontWeight", "bold");

    % setAxes(gcf, "Visible", "off");
    % exportgraphics(gcf, ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE GC corr-dirs.jpg'], "Resolution", 600);
end

%% 
setAxes(ax(:), "Visible", "off");
for mIndex = 1:length(MONKEYs)
    for dIndex = 1:length(dirs)
        for fIndex = 1:nTime
            exportgraphics(ax(fIndex, dIndex, mIndex), ...
                ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigdirection ', dirNames{dIndex}, '-', num2str(fIndex), '.jpg'], ...
                "Resolution", 600);
        end
    end
end

% export colorbar
for mIndex = 1:length(MONKEYs)
    exportcolorbar(cRange(mIndex, :), ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigdirection colorbar.jpg']);
end