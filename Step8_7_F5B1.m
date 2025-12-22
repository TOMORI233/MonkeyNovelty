ccc;

GRANGERPATH_STD = '..\MAT Data\granger result minus base\PE\1\average\XX\7-10Freq Active\grangerres.mat';
GRANGERPATH_DEV = '..\MAT Data\granger result minus base\PE\1.08\average\XX\7-10Freq Active\grangerres.mat';

%% Params
alphaVal = 0.05;

run("private\plotConfig.m");

%% 
dataSTD = matfile(GRANGERPATH_STD);

varNames = fieldnames(dataSTD);
varNames(matches(varNames, regexpPattern("^grangerspctrm.*$")) | ...
         matches(varNames, regexpPattern("^chs2Avg.*$")) | ...
         matches(varNames, regexpPattern("monkeyID")) | ...
         matches(varNames, "Properties")) = [];
cellfun(@(x) assignin("base", x, dataSTD.(x)), varNames);
dirNames = fieldnames(dataSTD);
dirNames = dirNames(matches(dirNames, regexpPattern("^grangerspctrm_.*$")));
dirNames = sort(dirNames);
dirNames = dirNames([1, 2, 4, 3]);

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

%% 
dataSTD = load(GRANGERPATH_STD, dirNames{:});
dataDEV = load(GRANGERPATH_DEV, dirNames{:});
for dIndex = 1:length(dirNames)
    assignin("base", dirNames{dIndex}, squeeze(mean(dataSTD.(dirNames{dIndex}), 1)));
end

tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

for dIndex = 1:length(dirNames)
    dataSTD.(dirNames{dIndex}) = mean(dataSTD.(dirNames{dIndex})(:, fIdx{3}, tIdx{1}), [2, 3]);
    dataDEV.(dirNames{dIndex}) = mean(dataDEV.(dirNames{dIndex})(:, fIdx{3}, tIdx{1}), [2, 3]);
end

clearvars ax
figure;
for dIndex = 1:length(dirNames)
    ax(1, dIndex) = mu.subplot(3, length(dirNames), dIndex, "shape", "square-min");
    mu_topoplotArray(dataSTD.(dirNames{dIndex}), [8, 8], "contourOpt", "off");
    set(gca, "LineWidth", 1);
end
colormap(flipud(slanCM('RdYlBu')));
mu.scaleAxes(ax(1, :), "c", [5, 15] * 1e-3);
mu.colorbar("ShowLimOnly", true, "ScaleFactor", 1e3, "Interval", 0.1, "Label", "GC");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-1.pdf', 100, 50);

figure;
for dIndex = 1:length(dirNames)
    ax(2, dIndex) = mu.subplot(3, length(dirNames), length(dirNames) + dIndex, "shape", "square-min");
    mu_topoplotArray(dataDEV.(dirNames{dIndex}), [8, 8], "contourOpt", "off");
    set(gca, "LineWidth", 1);
end
colormap(flipud(slanCM('RdYlBu')));
mu.scaleAxes(ax(2, :), "c", [5, 15] * 1e-3);
mu.colorbar("ShowLimOnly", true, "ScaleFactor", 1e3, "Interval", 0.1, "Label", "GC");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-2.pdf', 100, 50);

