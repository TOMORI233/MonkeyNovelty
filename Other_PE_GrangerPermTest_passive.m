ccc;

STATPATHs = dir("..\MAT Data\granger statistics\PE\**\average\**\*Passive\grangerstat.mat");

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
    mu.mu.parsestruct(data(index));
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
MONKEY = unique(MONKEYs);
for mIndex = 1:length(MONKEY)
    % average across ratios
    for dIndex = 1:nDir
        assignin("base", dirNames{dIndex}, squeeze(mean(cat(4, data(strcmp(MONKEYs, MONKEY{mIndex})).(dirNames{dIndex})), 4)));
    end

    pTemp = arrayfun(@(x) cat(4, x.p{:}), data(strcmp(MONKEYs, MONKEY{mIndex})), "UniformOutput", false);
    p = cat(5, pTemp{:}); % chan_freq_time_dir_ratio
    mask = all(p < alphaVal, 5); % chan_freq_time_dir

    figure;
    % loop for each direction
    for dIndex = 1:length(dirNames)
        posIndex = 2 - mod(dIndex, 2) + 2 * (mIndex - 1); % topo

        for fIndex = 1:length(fRanges)
            ax(dIndex, fIndex, mIndex) = mu.subplot(length(dirNames), length(fRanges), length(fRanges) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = eval(dirNames{dIndex});
            maskTemp = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), squeeze(p(:, fIndex, selectIdx, dIndex, :))', "UniformOutput", false);
            maskTemp = all(cat(1, maskTemp{:}), 1);
            mu_topoplotArray(squeeze(temp(:, fIndex, selectIdx)), [8, 8], "contourOpt", "on", "contourVal", maskTemp, "marker", "x");
            colormap(ax(dIndex, fIndex, mIndex), flipud(slanCM('RdYlBu')));

            if dIndex == 1
                title(fBands{fIndex});
            end

            if fIndex == 1
                ylabel(dirs{dIndex});
            end

            layoutAxes(dIndex, fIndex, mIndex) = plotLayout(gca, posIndex);

            % mu.subplot(16, length(fRanges), 15 * length(fRanges) + fIndex, "shape", "square-min", "padding_bottom", 0.01);
            % mu_topoplotArray(double(squeeze(p{dIndex}(:, fIndex, selectIdx) < alphaVal)), "contourOpt", "off");
            % clim([0, 1]);
        end

        mu.colorbar(ax(dIndex, end, mIndex));
    end

    cRange(mIndex, :) = mu.scaleAxes(ax(:, :, mIndex), "c", "off", "symOpt", "max");
    mu.addTitle([MONKEY{mIndex}, ' | [', char(numstrcat(tRanges{selectIdx}, ' ')), ']'], ...
                "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
end

%% 
% setAxes(ax(:), "Visible", "off");
hideAxesExceptBox(ax, 3);
for mIndex = 1:length(MONKEY)
    for dIndex = 1:length(dirs)
        for fIndex = 1:length(fBands)
            mExportgraphics([ax(dIndex, fIndex, mIndex), layoutAxes(dIndex, fIndex, mIndex)], ...
                ['..\Figures\granger final output\', MONKEY{mIndex}, '\PE\granger\PE ', dirNames{dIndex}, '-', num2str(fIndex), ' passive.jpg'], ...
                "Resolution", 600);
        end
    end
end

% export colorbar
for mIndex = 1:length(MONKEY)
    exportcolorbar(cRange(mIndex, :), ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE sigchannel colorbar passive.jpg'], flipud(slanCM('RdYlBu')));
end
