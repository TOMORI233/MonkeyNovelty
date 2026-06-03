%%% Supplementary Figure 8
% Multi-band deviant-minus-standard GC topographic maps in active condition.
% Structure:
%   1) Compute differential GC maps and significance masks for both monkeys
%   2) Draw SFigure 8 for each monkey
%   3) Save one independent MAT file per panel/monkey
%
% Notes:
%   - No local functions.
%   - Figure 5B theta-only map is handled in Step8_7_F5.m.

ccc;

%% Paths
STATPATHs = dir("..\MAT Data\granger statistics\PE\**\average\**\*Active\grangerstat.mat");
STATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), STATPATHs, "UniformOutput", false);
STATPATHs = STATPATHs(end - 1:end); % keep 1.08

load("..\MAT Data\granger result diff\PE\1.08\average\CC\7-10Freq Active\grangerres.mat", "channelcmb", "tRanges");

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_08");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;
selectIdx = 1; % [0, 100] ms
createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Load and compute all data
[~, tempPathInfo] = cellfun(@(x) mu.getlastpath(x, 4), STATPATHs, "UniformOutput", false);
MONKEYs_path = cellfun(@(x) x{end - 1}, tempPathInfo, "UniformOutput", false);

data = struct([]);
for index = 1:numel(STATPATHs)
    data = mu.structcat(data, load(STATPATHs{index}));
    [~, ~, MONKEY] = mu.getlastpath(STATPATHs{index}, 2);
    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);
    chs2AvgAC = chs2AvgAC(:);
    chs2AvgPFC = chs2AvgPFC(:);
    grangerspctrm = data(index).grangerspctrmDEV - data(index).grangerspctrmSTD;
    clearvars -regexp "^grangerspctrm_.*topo.*$";
    run("private\section_granger_categorization.m");
    dirNames = fieldnames(mu.getVarsFromWorkspace("^grangerspctrm_.*topo.*$"));
    for dIndex = 1:numel(dirNames)
        data(index).(dirNames{dIndex}) = eval(dirNames{dIndex});
    end
end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = numel(dirs);
MONKEYs = unique(MONKEYs_path);
dpool = [1, 2, 4, 3]; % AC->PFC|AC, AC->PFC|PFC, PFC->AC|PFC, PFC->AC|AC
fpool = 2:numel(fRanges); % delta-gamma, excluding 2-Hz band

for mIndex = 1:numel(MONKEYs)
    MONKEY = MONKEYs{mIndex};
    idxMonkey = strcmp(MONKEYs_path, MONKEY);

    for dIndex = 1:nDir
        SFig8(mIndex).map.(dirNames{dIndex}) = squeeze(mean(cat(4, data(idxMonkey).(dirNames{dIndex})), 4));
    end

    pTemp = arrayfun(@(x) cat(4, x.p{:}), data(idxMonkey), "UniformOutput", false);
    SFig8(mIndex).p = cat(5, pTemp{:}); % chan_freq_time_dir_ratio
    SFig8(mIndex).mask = all(SFig8(mIndex).p < alphaVal, 5); % chan_freq_time_dir
    SFig8(mIndex).MONKEY = string(MONKEY);
    if strcmp(MONKEY, 'XX')
        SFig8(mIndex).monkeyLabel = "X";
        SFig8(mIndex).panel = "A";
    elseif strcmp(MONKEY, 'CC')
        SFig8(mIndex).monkeyLabel = "C";
        SFig8(mIndex).panel = "B";
    else
        SFig8(mIndex).monkeyLabel = string(MONKEY);
        SFig8(mIndex).panel = string(MONKEY);
    end
end

%% Plot and save
for mIndex = 1:numel(SFig8)
    Fig = figure;
    clearvars ax

    for dIndex = 1:nDir
        for fIndex = 1:numel(fpool)
            ax(dIndex, fIndex) = mu.subplot(nDir, numel(fpool), numel(fpool) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = SFig8(mIndex).map.(dirNames{dpool(dIndex)});
            maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), ...
                squeeze(SFig8(mIndex).p(:, fpool(fIndex), selectIdx, dpool(dIndex), :))', ...
                "UniformOutput", false);
            maskTemp = all(cat(1, maskTemp{:}), 1);

            SFig8(mIndex).plotMask{dIndex, fIndex} = maskTemp(:);

            mu_topoplotArray(squeeze(temp(:, fpool(fIndex), selectIdx)), [8, 8], ...
                "contourOpt", "on", ...
                "contourVal", maskTemp, ...
                "ContourLineWidth", 0.5, ...
                "marker", "x", ...
                "MarkerSize", 6, ...
                "MarkerLineWidth", 0.3);
        end
    end

    colormap(flipud(slanCM('RdYlBu')));
    cRange = mu.scaleAxes(ax, "c", "off", "symOpt", "max");
    mu.colorbar("Interval", 0.05, "ShowLimOnly", true, "ScaleFactor", 1e3, "Format", '%.1f');
    set(ax, "LineWidth", 1.5);

    mu.exportFigure2PDF(Fig, ['..\Docs\Figures\pdf\single\SFigure 8-', char(SFig8(mIndex).MONKEY), '.pdf'], 160, 80);

    D = struct();
    D.meta.figure = "Supplementary Figure 8";
    D.meta.panel = SFig8(mIndex).panel;
    D.meta.description = "Multi-band deviant-minus-standard GC topographic maps during active deviant processing.";
    D.meta.monkeyCode = SFig8(mIndex).MONKEY;
    D.meta.monkeyLabel = SFig8(mIndex).monkeyLabel;
    D.meta.condition = "Active";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceFiles = string(STATPATHs(strcmp(MONKEYs_path, char(SFig8(mIndex).MONKEY))));

    D.dirNames = string(dirNames(:));
    D.dirs = string(dirs(:));
    D.dpool = dpool;
    D.fpool = fpool;
    D.fBands = string(fBands(:));
    D.fRanges = fRanges;
    D.selectIdx = selectIdx;
    D.timeWindow_ms = tRanges{selectIdx};
    D.alpha = alphaVal;
    D.map = SFig8(mIndex).map;
    D.p = SFig8(mIndex).p;
    D.maskUncorrectedAllRatios = SFig8(mIndex).mask;
    D.plotMaskFDR = SFig8(mIndex).plotMask;
    D.plot.cRange = cRange;
    D.plot.colormap = "flipud(slanCM('RdYlBu'))";
    D.plot.marker = "x";

    save(fullfile(figDir, sprintf("SFig8%s_%s_multiband_GC_topomap.mat", ...
        SFig8(mIndex).panel, SFig8(mIndex).MONKEY)), "D", "-v7.3");
end

fprintf("Saved Supplementary Figure 8 panel data to:\n%s\n", figDir);
