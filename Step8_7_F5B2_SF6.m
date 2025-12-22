ccc;

STATPATHs = dir("..\MAT Data\granger statistics\PE\**\average\**\*Active\grangerstat.mat");

STATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), STATPATHs, "UniformOutput", false);
% STATPATHs(1:2) = []; % maintain 1.04, 1.06, and 1.08
STATPATHs = STATPATHs(end - 1:end); % maintain 1.08

[~, temp] = cellfun(@(x) mu.getlastpath(x, 4), STATPATHs, "UniformOutput", false);
MONKEYs = cellfun(@(x) x{end - 1}, temp, "UniformOutput", false);

%% 
run("private\plotConfig.m");

selectIdx = 1; % [0, 100]
% selectIdx = 3; % [100, 200]
% selectIdx = 16; % [0, 500]
% selectIdx = 17; % [200, 400]

%% Load
for index = 1:length(STATPATHs)
    data(index, 1) = load(STATPATHs{index});
end

for index = 1:length(data)
    mu.parsestruct(data(index));
    chs2AvgAC = eval([MONKEYs{index}, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEYs{index}, '_chs2AvgPFC']);
    
    % Diff
    grangerspctrm = grangerspctrmDEV - grangerspctrmSTD;
    section_granger_categorization;

    dirNames = fieldnames(mu.getVarsFromWorkspace("^grangerspctrm_.*topo.*$"));

    for dIndex = 1:length(dirNames)
        data(index).(dirNames{dIndex}) = eval(dirNames{dIndex});
    end
end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);

%% loop for each monkey
clearvars ax
MONKEY = unique(MONKEYs);
[p, mask] = deal(cell(numel(MONKEY), 1));
for mIndex = 1:length(MONKEY)
    % average across ratios
    for dIndex = 1:nDir
        assignin("base", dirNames{dIndex}, squeeze(mean(cat(4, data(strcmp(MONKEYs, MONKEY{mIndex})).(dirNames{dIndex})), 4)));
    end

    pTemp = arrayfun(@(x) cat(4, x.p{:}), data(strcmp(MONKEYs, MONKEY{mIndex})), "UniformOutput", false);
    p{mIndex} = cat(5, pTemp{:}); % chan_freq_time_dir_ratio
    mask{mIndex} = all(p{mIndex} < alphaVal, 5); % chan_freq_time_dir

    Fig(mIndex) = figure;
    % loop for each direction
    dpool = [1, 2, 4, 3]; % AC->PFC|AC, AC->PFC|PFC, PFC->AC|PFC, PFC->AC|AC
    fpool = 2:numel(fRanges);
    for dIndex = 1:nDir

        for fIndex = 1:numel(fpool)
            ax(dIndex, fIndex, mIndex) = mu.subplot(nDir, numel(fpool), numel(fpool) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = eval(dirNames{dpool(dIndex)});
            maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), squeeze(p{mIndex}(:, fpool(fIndex), selectIdx, dpool(dIndex), :))', "UniformOutput", false);
            maskTemp = all(cat(1, maskTemp{:}), 1);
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
    mu.scaleAxes(ax(:, :, mIndex), "c", "off", "symOpt", "max");
    mu.colorbar("Interval", 0.05, "ShowLimOnly", true, "ScaleFactor", 1e3, "Format", '%.1f');
end
set(ax, "LineWidth", 1.5);

for mIndex = 1:numel(MONKEY)
    mu.exportFigure2PDF(Fig(mIndex), ['..\Docs\Figures\pdf\single\SFigure 6-', MONKEY{mIndex}, '.pdf'], 160, 80);
end

%% Plot theta band only
for mIndex = 1:length(MONKEY)
    % average across ratios
    for dIndex = 1:nDir
        assignin("base", dirNames{dIndex}, squeeze(mean(cat(4, data(strcmp(MONKEYs, MONKEY{mIndex})).(dirNames{dIndex})), 4)));
    end

    figure;
    for dIndex = 1:nDir
        temp = eval(dirNames{dIndex});
        maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), squeeze(p{mIndex}(:, 3, selectIdx, dIndex, :))', "UniformOutput", false);
        maskTemp = all(cat(1, maskTemp{:}), 1);

        mu.subplot(3, length(dirNames), dIndex, "shape", "square-min");
        mu_topoplotArray(squeeze(temp(:, 3, selectIdx)), [8, 8], ...
            "contourOpt", "on", "contourVal", maskTemp, ...
            "ContourLineWidth", 0.5, ...
            "marker", "x", ...
            "MarkerSize", 6, ...
            "MarkerLineWidth", 0.3);
        set(gca, "LineWidth", 1);
    end
    colormap(flipud(slanCM('RdYlBu')));
    mu.scaleAxes("c", "off", "symOpt", "max");
    mu.colorbar("Interval", 0.1, "ShowLimOnly", true, "ScaleFactor", 1e3, "Format", '%.1f', "Label", "\DeltaGC");

    if strcmp(MONKEY{mIndex}, 'XX')
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 5B-3.pdf', 100, 50);
    end
end
