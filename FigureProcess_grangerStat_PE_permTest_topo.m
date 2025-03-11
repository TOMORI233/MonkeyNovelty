ccc;

STATPATHs = dir("..\MAT Data\granger statistics\PE\**\average\**\grangerstat.mat");
STATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), STATPATHs, "UniformOutput", false);

[~, temp] = cellfun(@(x) getLastDirPath(x, 4), STATPATHs, "UniformOutput", false);
MONKEYs = cellfun(@(x) x{end - 1}, temp, "UniformOutput", false);

%% 
run("private\plotConfig.m");

%% 
selectIdx = 1; % [0, 100]
% selectIdx = 3; % [100, 200]
% selectIdx = 16; % [0, 500]
% selectIdx = 17; % [200, 400]

% loop for each monkey
MONKEY = unique(MONKEYs);
for mIndex = 1:length(MONKEY)
    PATHs = STATPATHs(strcmp(MONKEYs, MONKEY{mIndex}));

    [~, temp] = cellfun(@(x) getLastDirPath(x, 4), PATHs, "UniformOutput", false);
    RATIOs = cellfun(@(x) x{1}, temp, "UniformOutput", false);

    chs2AvgAC = eval([MONKEY{mIndex}, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY{mIndex}, '_chs2AvgPFC']);

    % loop for each ratio
    for rIndex = length(PATHs)
        load(PATHs{rIndex});

        dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

        figure;
        % loop for each direction
        for dIndex = 1:length(dirNames)
            posIndex = 2 - mod(dIndex, 2) + 2 * (mIndex - 1); % topo

            % Diff
            grangerspctrm = grangerspctrmDEV - grangerspctrmSTD;
            section_granger_categorization;
            for fIndex = 1:length(fRanges)
                ax(dIndex, fIndex, mIndex) = mSubplot(length(dirNames), length(fRanges), length(fRanges) * (dIndex - 1) + fIndex, "shape", "square-min");
                temp = eval(dirNames{dIndex});
                plotTopo(squeeze(temp(:, fIndex, selectIdx)), "contourOpt", "on", "contourVal", squeeze(fdr_bh(p{dIndex}(:, fIndex, selectIdx), 0.05, 'pdep')));
                
                if dIndex == 1
                    title(fBands{fIndex});
                end

                if fIndex == 1
                    ylabel(dirs{dIndex});
                end

                layoutAxes(dIndex, fIndex, mIndex) = plotLayout(gca, posIndex);

                % mSubplot(16, length(fRanges), 15 * length(fRanges) + fIndex, "shape", "square-min", "padding_bottom", 0.01);
                % plotTopo(double(squeeze(p{dIndex}(:, fIndex, selectIdx) < alphaVal)), "contourOpt", "off");
                % clim([0, 1]);
            end

            mColorbar(ax(dIndex, end, mIndex));
        end

        cRange(mIndex, :) = scaleAxes(ax(:, :, mIndex), "c", "off", "symOpt", "max");
        addTitle2Fig([MONKEY{mIndex}, ' | ratio=', RATIOs{rIndex}, ' | [', char(numstrcat(tRanges{selectIdx}, ' ')), ']'], ...
                     "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
    end

end

%% 
setAxes(ax(:), "Visible", "off");
for mIndex = 1:length(MONKEY)
    for dIndex = 1:length(dirs)
        for fIndex = 1:length(fBands)
            mExportgraphics([ax(dIndex, fIndex, mIndex), layoutAxes(dIndex, fIndex, mIndex)], ...
                ['..\Figures\granger final output\', MONKEY{mIndex}, '\PE\granger\PE ', dirNames{dIndex}, '-', num2str(fIndex), '.jpg'], ...
                "Resolution", 600);
        end
    end
end

% export colorbar
for mIndex = 1:length(MONKEY)
    exportcolorbar(cRange(mIndex, :), ['..\Figures\granger final output\', MONKEYs{mIndex}, '\PE sigchannel colorbar.jpg'], mColormap);
end
