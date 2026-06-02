clear; clc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Active\grangerres.mat");
% DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Passive\grangerres.mat");

DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs(1:2) = []; % maintain 1.04, 1.06 and 1.08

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
mu.mu.parsestruct(data(1), varNames{:});
dirNames = fieldnames(data);
dirNames = dirNames(matches(dirNames, regexpPattern("^grangerspctrm_.*$")));

%% 
tRanges = tRanges(1:4);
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

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);

%% corr - two fBands
monkeyIDs = unique([data.monkeyID])';

for mIndex = 1:length(monkeyIDs)
    dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));

    % average across ratios
    dataTemp2 = dataTemp(1);
    for dIndex = 1:nDir
        dataTemp2.(dirNames{dIndex}) = squeeze(mean(cat(4, dataTemp.(dirNames{dIndex})), 4));
    end

    if mIndex == 1
        [rho, p] = deal(zeros(nTime, nFreq, nFreq, nDir, length(monkeyIDs)));
    end

    for tIndex = 1:nTime
        for dIndex = 1:nDir
            [rho(tIndex, :, :, dIndex, mIndex), ...
             p(tIndex, :, :, dIndex, mIndex)] = corr(squeeze(dataTemp2.(dirNames{dIndex})(:, :, tIndex)), ...
                                                     "type", "Spearman", "tail", "right");
        end
    end

end

%% plot
% p [time, freq, freq, dir, monkey]
mask = p < alphaVal;
maskBoth = all(mask, 5);

edges = 2:nFreq;

for mIndex = 1:length(monkeyIDs)
    figure;
    for dIndex = 1:nDir / 2
        for tIndex = 1:nTime
            temp1 = squeeze(rho(tIndex, 2:end, 2:end, dIndex, mIndex)); % AC->PFC
            temp2 = squeeze(rho(tIndex, 2:end, 2:end, dIndex + 2, mIndex)); % PFC->AC
            mask1 = squeeze(mask(tIndex, 2:end, 2:end, dIndex, mIndex));
            mask2 = squeeze(mask(tIndex, 2:end, 2:end, dIndex + 2, mIndex));
            maskBoth1 = squeeze(maskBoth(tIndex, 2:end, 2:end, dIndex));
            maskBoth2 = squeeze(maskBoth(tIndex, 2:end, 2:end, dIndex + 2));

            temp = temp1;
            maskTemp = mask1;
            maskBothTemp = maskBoth1;

            idx = matIndex(size(temp, 1), 'right'); % AC->PFC
            temp(idx) = temp1(idx);
            maskTemp(idx) = mask1(idx);
            maskBothTemp(idx) = maskBoth1(idx);

            idx = matIndex(size(temp, 1), 'left'); % PFC->AC
            temp(idx) = temp2(idx);
            maskTemp(idx) = mask2(idx);
            maskBothTemp(idx) = maskBoth2(idx);

            temp(matIndex(size(temp, 1), 'diagonal')) = nan;

            ax(tIndex, dIndex, mIndex) = mu.subplot(nDir / 2, nTime, nTime* (dIndex - 1) + tIndex, "shape", "square-min", "margin_top", 0.2);
            hold(ax(tIndex, dIndex, mIndex), "on");
            imagesc("XData", edges, "YData", edges, "CData", temp);
            
            % significant in one monkey
            [Y, X] = find(maskTemp & ~maskBothTemp);
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "o", "MarkerFaceColor", "w", "MarkerEdgeColor", "k", "MarkerSize", 8), X, Y);

            % significant in both monkeys
            [Y, X] = find(maskBothTemp);
            arrayfun(@(x, y) plot(edges(x), edges(y), "Marker", "pentagram", "MarkerFaceColor", "w", "MarkerEdgeColor", "k", "MarkerSize", 22), X, Y);

            set(ax(tIndex, dIndex, mIndex), "XLimitMethod", "tight");
            set(ax(tIndex, dIndex, mIndex), "YLimitMethod", "tight");
            xticks(ax(tIndex, dIndex, mIndex), edges);
            yticks(ax(tIndex, dIndex, mIndex), edges);
            xticklabels(ax(tIndex, dIndex, mIndex), fBands(edges));
            yticklabels(ax(tIndex, dIndex, mIndex), fBands(edges));
            if dIndex == 1
                title(ax(tIndex, dIndex, mIndex), ['[', num2str(tRanges{tIndex}(:)'), ']']);
            end
            if tIndex == 1
                ylabel(ax(tIndex, dIndex, mIndex), dirs{dIndex + 2});
            end
            xlabel(dirs{dIndex});
        end
    end

    cRange(mIndex, :) = mu.scaleAxes("c", "off", "cutoffRange", [0, inf]);

    cb = colorbar("Position", [0.95, 0.1, 0.01, 0.8]);
    cb.Label.String = 'Spearman''s \rho';
    cb.Label.FontSize = 12;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';

    mu.addTitle(['Predictive error | ', MONKEYs{mIndex}], "FontSize", 14, "FontWeight", "bold");

    % setAxes(gcf, "Visible", "off");
    % exportgraphics(gcf, ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE GC corr-fBands.jpg'], "Resolution", 600);
end

cm = colormap(slanCM('YlOrRd'));
cm(1, :, :) = [1, 1, 1];
arrayfun(@(x) colormap(x, cm), ax);

%% 
setAxes(ax(:), "Visible", "off");

cm = colormap(slanCM('YlOrRd'));
cm(1, :, :) = [1, 1, 1];
arrayfun(@(x) colormap(x, cm), ax);
for mIndex = 1:length(MONKEYs)
    for dIndex = 1:nDir / 2
        for tIndex = 1:nTime
            mExportgraphics(ax(tIndex, dIndex, mIndex), ...
                           ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigfBands ', dirNames{dIndex}, '-', num2str(tIndex), '-1.jpg'], ...
                           "Resolution", 600);
        end
    end
end

cm = colormap(slanCM('PuBu'));
cm(1, :, :) = [1, 1, 1];
arrayfun(@(x) colormap(x, cm), ax);
for mIndex = 1:length(MONKEYs)
    for dIndex = 1:nDir / 2
        for tIndex = 1:nTime
            mExportgraphics(ax(tIndex, dIndex, mIndex), ...
                           ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigfBands ', dirNames{dIndex}, '-', num2str(tIndex), '-2.jpg'], ...
                           "Resolution", 600);
        end
    end
end

% export colorbar
for mIndex = 1:length(MONKEYs)
    exportcolorbar(cRange(mIndex, :), ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigfBands colorbar-1.jpg'], slanCM('YlOrRd'));
    exportcolorbar(cRange(mIndex, :), ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE\granger\PE sigfBands colorbar-2.jpg'], slanCM('PuBu'));
end