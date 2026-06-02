ccc;

STATPATHs = dir("..\MAT Data\granger statistics\Push\**\average\**\grangerstat.mat");
STATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), STATPATHs, "UniformOutput", false);

[~, temp] = cellfun(@(x) mu.getlastpath(x, 4), STATPATHs, "UniformOutput", false);
MONKEYs = cellfun(@(x) x{end - 1}, temp, "UniformOutput", false);

%% 
run("private\plotConfig.m");

%% 
% selectIdx = 1; % [-500, -400]
% selectIdx = 5; % [-300, -200]
selectIdx = 7; % [-200, -100]

% loop for each monkey
MONKEY = unique(MONKEYs);
for mIndex = 1:length(MONKEY)
    PATHs = STATPATHs(strcmp(MONKEYs, MONKEY{mIndex}));

    [~, temp] = cellfun(@(x) mu.getlastpath(x, 4), PATHs, "UniformOutput", false);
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

            % STD
            % grangerspctrm = grangerspctrmSTD;
            % section_granger_categorization;
            % for fIndex = 1:length(fRanges)
            %     ax1(fIndex) = mu.subplot(3, length(fRanges), fIndex, "shape", "square-min");
            %     temp = eval(dirNames{dIndex});
            %     plotTopo(squeeze(temp(:, fIndex, end - 1)), "contourOpt", "off");
            %     title(fBands{fIndex});
            %     if fIndex == 1
            %         ylabel("STD");
            %     end
            %     plotLayout(gca, posIndex);
            % end
            % mColorbar(ax1(end));

            % DEV
            % grangerspctrm = grangerspctrmDEV;
            % section_granger_categorization;
            % for fIndex = 1:length(fRanges)
            %     ax2(fIndex) = mu.subplot(3, length(fRanges), length(fRanges) + fIndex, "shape", "square-min");
            %     temp = eval(dirNames{dIndex});
            %     plotTopo(squeeze(temp(:, fIndex, end - 1)), "contourOpt", "off");
            %     if fIndex == 1
            %         ylabel("DEV");
            %     end
            %     plotLayout(gca, posIndex);
            % end
            % mColorbar(ax2(end));
            % scaleAxes([ax1, ax2], "c", "on");

            % Diff
            grangerspctrm = grangerspctrmPush - grangerspctrmStart;
            section_granger_categorization;
            for fIndex = 1:length(fRanges)
                ax(length(fRanges) * (dIndex - 1) + fIndex) = mu.subplot(length(dirNames), length(fRanges), length(fRanges) * (dIndex - 1) + fIndex, "shape", "square-min");
                temp = eval(dirNames{dIndex});
                plotTopo(squeeze(temp(:, fIndex, selectIdx)), "contourOpt", "on", "contourVal", squeeze(p{dIndex}(:, fIndex, selectIdx) < alphaVal));
                
                if dIndex == 1
                    title(fBands{fIndex});
                end
                
                if fIndex == 1
                    ylabel(dirs{dIndex});
                end

                plotLayout(gca, posIndex);

                mu.subplot(16, length(fRanges), 15 * length(fRanges) + fIndex, "shape", "square-min", "padding_bottom", 0.01);
                plotTopo(double(squeeze(p{dIndex}(:, fIndex, selectIdx) < alphaVal)), "contourOpt", "off");
                clim([0, 1]);
            end

            mColorbar(ax(length(fRanges) * dIndex));
        end

        scaleAxes(ax, "c", "off", "symOpt", "max");
        mu.addTitle([MONKEY{mIndex}, ' | ratio=', RATIOs{rIndex}, ' | [', char(numstrcat(tRanges{selectIdx}, ' ')), ']'], ...
                     "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");

    end
end
