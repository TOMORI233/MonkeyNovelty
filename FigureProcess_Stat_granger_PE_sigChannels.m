clear; clc;

%% 
DIFFPATH = "..\MAT Data\granger result diff\PE\dev\population\CC\7-10Freq Active\grangerres.mat";
STATPATH = "..\MAT Data\granger statistics\PE\dev\population\CC\7-10Freq Active\grangerstat.mat";

% DIFFPATH = "..\MAT Data\granger result diff\PE\dev\population\XX\7-10Freq Active\grangerres.mat";
% STATPATH = "..\MAT Data\granger statistics\PE\dev\population\XX\7-10Freq Active\grangerstat.mat";

%% 
run("private\plotConfig.m");

%% 
data = load(DIFFPATH);
stat = load(STATPATH);

parseStruct(data);
tRanges = stat.tRanges;
mask = stat.mask;
dirNames = stat.dirNames;
fIdx = cellfun(@(x) find(f <= x(2), 1):min([find(f < x(1), 1) - 1, length(f)]), fRanges, "UniformOutput", false);
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);

for dIndex = 1:length(dirNames)
    data.(dirNames{dIndex}) = cellfun(@(x) mean(data.(dirNames{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
    data.(dirNames{dIndex}) = cat(3, data.(dirNames{dIndex}){:});
    data.(dirNames{dIndex}) = cellfun(@(x) mean(data.(dirNames{dIndex})(:, x, :), 2), fIdx, "UniformOutput", false);
    data.(dirNames{dIndex}) = cat(2, data.(dirNames{dIndex}){:});
end

parseStruct(data, dirNames{:});

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);
posIndex = 2 * (monkeyID - 1) + 2 - mod(1:length(dirNames), 2)';

%% 
% for tIndex = length(tRanges)
for tIndex = length(tRanges) -1
    figure;
    clearvars mAxes
    for dIndex = 1:length(dirNames)
        for fIndex = 1:length(fIdx)
            mAxes(dIndex, fIndex) = mSubplot(length(dirNames), length(fIdx), length(fIdx) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = eval(dirNames{dIndex});
            temp = squeeze(temp(:, fIndex, tIndex));
            % temp = double(squeeze(mask{index}(:, fIndex, tIndex)));
            plotTopo(temp, [8, 8], "contourOpt", "on", "contourVal", squeeze(mask{dIndex}(:, fIndex, tIndex)));
            % clim([0, 1]);
            if dIndex == 1
                title(fBands{fIndex}, "FontSize", 14, "FontWeight", "bold");
            end
            if fIndex == 1
                ylabel(dirs{dIndex});
            end
        end
    
        temp = get(gca, "Position");
        cb = colorbar("Location", "west");
        cb.Position = [temp(1) + temp(3) + 0.01, temp(2), 0.005, temp(4)];
        cb.Label.String = '\DeltaGC';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.VerticalAlignment = 'bottom';
        cb.Label.Rotation = -90;
    end

    cRanges = arrayfun(@(x) scaleAxes(x, "c", "on", "symOpt", "max"), mAxes(:, 3), "UniformOutput", false);
    rowFcn(@(x, y) scaleAxes(x, "c", y{1}), mAxes, cRanges);
    rowFcn(@(x, y) plotLayout(x, y), mAxes, posIndex);
    addTitle2Fig(['[', num2str(tRanges{tIndex}(1)), ' ', num2str(tRanges{tIndex}(2)), '] from deviant sound onset'], "FontSize", 14, "FontWeight", "bold");
end
