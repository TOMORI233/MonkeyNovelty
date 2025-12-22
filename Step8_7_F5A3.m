ccc;

GRANGERPATH_STD = '..\MAT Data\granger result minus base\PE\1\average\XX\7-10Freq Active\grangerres.mat';
GRANGERPATH_DEV = '..\MAT Data\granger result minus base\PE\1.08\average\XX\7-10Freq Active\grangerres.mat';

%% Params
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
dirNames = dirNames([3, 2]); % AC->PFC, PFC->AC

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

dataSTD = load(GRANGERPATH_STD, dirNames{:});
dataDEV = load(GRANGERPATH_DEV, dirNames{:});

for dIndex = 1:length(dirNames)
    assignin("base", dirNames{dIndex}, squeeze(mean(dataDEV.(dirNames{dIndex}) - dataSTD.(dirNames{dIndex}), 1)));
end

%% TFR - GC
fIdx_show = f >= 0.5 & f <= 70;
tIdx_show = t >= 0 & t <= 400;

figure;
for dIndex = 1:length(dirNames)
    if dIndex == 1
        ax(dIndex) = mu.subplot(1, 2, dIndex, [0.7, 0.6], "alignment", "right-center");
    else
        ax(dIndex) = mu.subplot(1, 2, dIndex, [0.7, 0.6], "alignment", "left-center");
    end
    temp = eval(dirNames{dIndex});
    imagesc("XData", t(tIdx_show), "YData", f(fIdx_show), "CData", temp(fIdx_show, tIdx_show));
    set(gca, "XLimitMethod", "tight");
    set(gca, "YLimitMethod", "tight");
    set(gca, "YScale", "log");
    set(gca, "YTick", 2.^(-1:nextpow2(max(f(fIdx_show)))));
    xticks(0:100:400);
    temp = xticklabels(ax(dIndex));
    temp(2:2:end) = {''};
    xticklabels(ax(dIndex), temp);
    temp = yticklabels(ax(dIndex));
    temp(2:2:end) = {''};
    yticklabels(ax(dIndex), temp);
    ax(dIndex).YMinorTick = "off";
    if dIndex > 1
        yticklabels('');
    end
end
colormap('jet');
mu.scaleAxes(ax, "c", [0, 4.5] * 1e-3); % diff
mu.colorbar("ShowLimOnly", true, "ScaleFactor", 1e3, "Label", "\DeltaGC");
mu.setAxes(gcf, "default", ...
    "XTickLabelRotationMode", "manual", ...
    "YTickLabelRotationMode", "manual");
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5A-3.pdf', 90, 40);
