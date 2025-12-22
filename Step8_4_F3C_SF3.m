ccc;

%% 
GRANGERPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\average\**\*Active\grangerres.mat");

GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
[~, temp] = cellfun(@(x) mu.getlastpath(x, 4), GRANGERPATHs, "UniformOutput", false);
nSTDs = cellfun(@(x) str2double(x{1}), temp);

%% 
alphaVal = 0.05;

run("private\plotConfig.m");

MONKEYs = {'CC'; 'XX'};

%% 
for index = 1:length(GRANGERPATHs)
    data(index) = load(GRANGERPATHs{index});
end

% abort stdNum=10
% data([1, 2]) = [];
% nSTDs([1, 2]) = []; 

ISI = data(1).ISI;

binSize = 100; % ms
step = 100; % ms

channels = 1:64;

order_selected = [5, min(nSTDs) - 1];

%%
varNames = fieldnames(data);
dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));
dirNames = sort(dirNames);
dirNames = dirNames([1, 2, 4, 3]); % AC->PFC|AC,PFC   PFC->AC|PFC,AC

for index = 1:length(data)
    t = data(index).t;
    f = data(index).f;

    % tIdx = t >= ISI * (order_selected(1) - 1) & t <= ISI * order_selected(2);
    % data(index).t = t(tIdx);

    edges = ISI * (order_selected(1) - 1):step:ISI * order_selected(2);
    tIdx = arrayfun(@(x) t >= x & t < x + binSize, edges, "UniformOutput", false);
    data(index).t = edges;

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    for dIndex = 1:length(dirNames)
        % data(index).(dirNames{dIndex}) = data(index).(dirNames{dIndex})(:, :, tIdx);
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, :, x), 3), tIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(3, data(index).(dirNames{dIndex}){:});
        data(index).(dirNames{dIndex}) = cellfun(@(x) mean(data(index).(dirNames{dIndex})(:, x, :), 2), fIdx, "UniformOutput", false);
        data(index).(dirNames{dIndex}) = cat(2, data(index).(dirNames{dIndex}){:});
    end

end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

%%
monkeyIDs = unique([data.monkeyID])';

[rho, p_pos, p_neg] = deal(cell(length(dirNames), 1));

% for each direction
for dIndex = 1:length(dirNames)
    nch = size(data(1).(dirNames{dIndex}), 1);
    [rhoTemp, pTemp_pos, pTemp_neg] = deal(zeros(nch, length(fIdx), length(nSTDs) / length(monkeyIDs), length(monkeyIDs)));

    % for each monkey
    for mIndex = 1:length(monkeyIDs)
        dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));

        % for each nSTD
        for nIndex = 1:length(dataTemp)
            t = dataTemp(nIndex).t;
            grangerspctrm = dataTemp(nIndex).(dirNames{dIndex});

            % for each frequency band
            for fIndex = 1:size(grangerspctrm, 2)
                temp = squeeze(grangerspctrm(:, fIndex, :));
                [rhoTemp(:, fIndex, nIndex, mIndex), ...
                 pTemp_pos(:, fIndex, nIndex, mIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "right");
                [~, pTemp_neg(:, fIndex, nIndex, mIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "left");
            end

        end

    end

    rho{dIndex} = rhoTemp;
    p_pos{dIndex} = pTemp_pos;
    p_neg{dIndex} = pTemp_neg;
end

ord = 'chan_freq_stdNum_monkey';
save("Prediction corr.mat", "ord", "rho", "p_pos", "p_neg", "dirs");

%% 
clearvars ax

for mIndex = 1:length(monkeyIDs)

    figure;
    for dIndex = 1:length(dirNames)

        for fIndex = 1:length(fIdx)
            ax(dIndex, fIndex, mIndex) = mu.subplot(length(dirNames), length(fIdx), length(fIdx) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = squeeze(mean(rho{dIndex}(:, fIndex, :, mIndex), 3));

            % FDR corrected for channels
            pTemp_pos = squeeze(p_pos{dIndex}(:, fIndex, :, mIndex))';
            mask_pos = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_pos, "UniformOutput", false);
            mask_pos = all(cat(1, mask_pos{:})', 2);

            pTemp_neg = squeeze(p_neg{dIndex}(:, fIndex, :, mIndex))';
            mask_neg = mu.rowfun(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_neg, "UniformOutput", false);
            mask_neg = all(cat(1, mask_neg{:})', 2);

            % mask = mask_pos | mask_neg;
            mask = mask_pos;

            mu_topoplotArray(ax(dIndex, fIndex, mIndex), temp, [8, 8], ...
                "contourVal", mask, "contourTh", 0.4, ...
                "marker", "o", "MarkerSize", 8, ...
                "ContourLineWidth", 0.5, ...
                "MarkerLineWidth", 0.1);
            set(gca, "LineWidth", 1.5);
        end

    end

    colormap(flipud(slanCM('RdYlBu')));

    mu.scaleAxes(ax(:, :, mIndex), "c", [-1, 1], "ignoreInvisible", true);
    mu.colorbar("Interval", 0.1, "ShowLimOnly", true);

    if strcmp(MONKEYs{mIndex}, 'CC')
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 3C.pdf', 160, 80);
    else
        mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 3.pdf', 160, 80);
    end
end

%% Similarity between directions
rhoTemp = cat(5, rho{:}); % nch_nfreq_nstd_nmonkey_ndir
[rho_dir, p_dir] = deal(zeros(size(rhoTemp, 2), 2, size(rhoTemp, 4))); % nfreq_narea_nmonkey

for mIndex = 1:size(rhoTemp, 4)
    for dIndex = 1:2
        for fIndex = 1:size(rhoTemp, 2)
            AC2PFC = squeeze(mean(rhoTemp(:, fIndex, :, mIndex, dIndex), 3));
            PFC2AC = squeeze(mean(rhoTemp(:, fIndex, :, mIndex, dIndex + 2), 3));
            [rho_dir(fIndex, dIndex, mIndex), ...
             p_dir(fIndex, dIndex, mIndex)] = corr(AC2PFC, PFC2AC, "type", "Spearman", "tail", "right");
        end
    end
end
