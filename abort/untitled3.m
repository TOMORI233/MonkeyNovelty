clear; clc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs([1:2, end - 1:end]) = []; % maintain 1.04, 1.06 and 1.08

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

%% corr - freq band - time
monkeyIDs = unique([data.monkeyID])';

% each monkey
for mIndex = 1:length(monkeyIDs)
    dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));

    % avrage across ratios
    cellfun(@(x) assignin("base", x, squeeze(mean(cat(4, dataTemp.(x)), 4))), dirNames);

    if mIndex == 1
        [rho, p] = deal(zeros(nFreq, nFreq, nTime, nDir, length(monkeyIDs)));
    end

    for dIndex = 1:nDir % corr - two directions
        grangerspctrmTemp = eval(dirNames{dIndex}); % chan_freq_time

        for tIndex = 1:nTime % each time
            [rho(:, :, tIndex, dIndex, mIndex), ...
               p(:, :, tIndex, dIndex, mIndex)] = corr(squeeze(grangerspctrmTemp(:, :, tIndex)), ...
                                                       squeeze(grangerspctrmTemp(:, :, tIndex)), ...
                                                       "type", "Spearman", "tail", "right");
            
            for fIndex = 1:nFreq
                rho(fIndex, fIndex, tIndex, dIndex, mIndex) = nan;
            end
            
        end

    end

end

%% plot
% p [freq, freq, time, dir, monkey]
mask = p < alphaVal;
maskBoth = all(mask, 5);

for mIndex = 1:length(monkeyIDs)
    figure;
    for dIndex = 1:2 % each area
        for tIndex = 1:nTime
            ax(tIndex, dIndex, mIndex) = mu.subplot(2, nTime, nTime * (dIndex - 1) + tIndex, "shape", "square-min", "margin_top", 0.2);
            temp1 = squeeze(rho(:, :, tIndex, dIndex, mIndex)); % as source
            temp2 = squeeze(rho(:, :, tIndex, dIndex + 2, mIndex)); % as target
            fliplr(flipud(temp2))
            imagesc("XData", 1:length(fBands), "YData", 1:length(fBands), "CData", temp);
            
            % significant in one monkey
            [Y, X] = find(squeeze(mask(:, :, tIndex, dIndex, mIndex)) & ~maskBoth(:, :, tIndex, dIndex));
            arrayfun(@(x, y) text(edges(x), edges(y), '●', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', 'w', 'FontSize', 8), X, Y);

            % significant in both monkeys
            [Y, X] = find(maskBoth(:, :, tIndex, dIndex));
            arrayfun(@(x, y) text(edges(x), edges(y), '★', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', 'w', 'FontSize', 10), X, Y);
            
            colormap('jet');
            set(gca, "XLimitMethod", "tight");
            set(gca, "YLimitMethod", "tight");
            if dIndex == 1
                title(fBands{tIndex});
            end
            if tIndex == 1
                ylabel(topos{dIndex});
            end
        end
    end

    cRange(mIndex, :) = scaleAxes("c", "off", "symOpt", "max");

    cb = colorbar("Position", [0.95, 0.1, 0.01, 0.8]);
    cb.Label.String = 'Spearman''s \rho';
    cb.Label.FontSize = 12;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';

    mu.addTitle(['Predictive error | ', MONKEYs{mIndex}], "FontSize", 14, "FontWeight", "bold");

    % temp = ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE GC corr.jpg'];
    % mkdir(fileparts(temp));
    % mu.print(gcf, temp, "-djpeg", "-r600");
end

%% 
% setAxes(ax(:), "Visible", "off");
% for mIndex = 1:length(MONKEYs)
%     for dIndex = 1:length(dirs)
%         for fIndex = 1:length(fBands)
%             exportgraphics(ax(fIndex, dIndex, mIndex), ...
%                 ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE sigtime ', dirNames{dIndex}, '-', num2str(fIndex), '.jpg'], ...
%                 "Resolution", 600);
%         end
%     end
% end
% 
% % export colorbar
% for mIndex = 1:length(MONKEYs)
%     figure;
%     mu.subplot(1, 1, 1, 0.2);
%     clim(cRange(mIndex, :));
%     colorbar;
%     colormap('jet');
%     set(gca, "Visible", "off");
%     exportgraphics(gca, ['PE sigtime colorbar ', MONKEYs{mIndex}, '.jpg'], "Resolution", 600, "BackgroundColor", "none");
% end