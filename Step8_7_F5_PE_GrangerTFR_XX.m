clear; clc;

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

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

%% 
dataSTD = load(GRANGERPATH_STD, dirNames{:});
dataDEV = load(GRANGERPATH_DEV, dirNames{:});

for dIndex = 1:length(dirNames)
    assignin("base", dirNames{dIndex}, squeeze(mean(dataDEV.(dirNames{dIndex}) - dataSTD.(dirNames{dIndex}), 1)));
    % assignin("base", dirNames{dIndex}, squeeze(mean(dataDEV.(dirNames{dIndex}), 1)));
    % assignin("base", dirNames{dIndex}, squeeze(mean(dataSTD.(dirNames{dIndex}), 1)));
end

%% 
clearvars ax
fIdx_show = f >= 0.5 & f <= 70;

figure;
for dIndex = 1:length(dirNames)
    ax(dIndex) = mSubplot(2, 2, dIndex, [0.8, 1], "alignment", "center-left");
    temp = eval(dirNames{dIndex});
    tIdx_show = t >= 0 & t <= 350;
    imagesc("XData", t(tIdx_show), "YData", f(fIdx_show), "CData", temp(fIdx_show, tIdx_show));
    set(gca, "XLim", [0, 350]);
    set(gca, "XLimitMethod", "tight");
    set(gca, "YLimitMethod", "tight");
    set(gca, "YScale", "log");
    set(gca, "YTick", 2.^(-1:nextpow2(max(f(fIdx_show)))));
    title(dirs{dIndex});

    mSubplot(2, 2, dIndex, [0.2, 1], "alignment", "center-right");
    tIdx_show = t >= 0 & t <= 200;
    y1 = mean(temp(fIdx_show, tIdx_show), 2) + std(temp(fIdx_show, tIdx_show), [], 2);
    y2 = mean(temp(fIdx_show, tIdx_show), 2) - std(temp(fIdx_show, tIdx_show), [], 2);
    fill([f(fIdx_show)', fliplr(f(fIdx_show)')], [y1(:)', fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
    plot(f(fIdx_show), mean(temp(fIdx_show, tIdx_show), 2), "LineWidth", 2, "Color", "k");
    set(gca, "View", [90, 90]);
    set(gca, "XDir", "reverse");
    set(gca, "XScale", "log");
    set(gca, "XTick", []);
    set(gca, "XMinorTick", "off");
end
colormap('jet');
cRange = scaleAxes(ax, "c", "on");
% cRange = scaleAxes(ax, "c", [4, 14] * 1e-3);
% mColorbar(ax(end), "Interval", 0.1);

%% 
for dIndex = 1:length(ax)
    exportgraphics(ax(dIndex), ['..\Figures\granger final output\XX\PE granger TFR diff ', dirNames{dIndex}, '.jpg'], 'Resolution', 600);
end
exportcolorbar(cRange, ['..\Figures\granger final output\XX\PE granger TFR diff colorbar.jpg']);

%% 
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

for dIndex = 1:length(dirNames)
    dataSTD.(dirNames{dIndex}) = mean(dataSTD.(dirNames{dIndex})(:, fIdx{3}, tIdx{1}), [2, 3]);
    dataDEV.(dirNames{dIndex}) = mean(dataDEV.(dirNames{dIndex})(:, fIdx{3}, tIdx{1}), [2, 3]);
end

%% 
posIndex = [3, 4, 4, 3];
clearvars ax
figure;
for dIndex = 1:length(dirNames)
    ax(1, dIndex) = mSubplot(2, length(dirNames), dIndex, "shape", "square-min");
    plotTopo(dataSTD.(dirNames{dIndex}), "contourOpt", "off");
    colormap(ax(1, dIndex), flipud(slanCM('RdYlBu')));
    layoutAx(1, dIndex) = plotLayout(gca, posIndex(dIndex));

    ax(2, dIndex) = mSubplot(2, length(dirNames), length(dirNames) + dIndex, "shape", "square-min");
    plotTopo(dataDEV.(dirNames{dIndex}), "contourOpt", "off");
    colormap(ax(2, dIndex), flipud(slanCM('RdYlBu')));
    layoutAx(2, dIndex) = plotLayout(gca, posIndex(dIndex));
end
cRange = scaleAxes("c", "off", "ignoreInvisible", true);

%%
for dIndex = 1:length(dirNames)
    mExportgraphics([ax(1, dIndex), layoutAx(1, dIndex)], ['..\Figures\granger final output\XX\PE granger raw 1 ', dirNames{dIndex}, ' (theta).jpg'], ...
        "Resolution", 600);
    mExportgraphics([ax(2, dIndex), layoutAx(2, dIndex)], ['..\Figures\granger final output\XX\PE granger raw 1.08 ', dirNames{dIndex}, ' (theta).jpg'], ...
        "Resolution", 600);
end
exportcolorbar(cRange, ['..\Figures\granger final output\XX\PE granger raw colorbar (theta).jpg'], flipud(slanCM('RdYlBu')));
