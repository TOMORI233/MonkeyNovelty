clear; clc;

%% 
% 700
% GRANGERPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\**\single\**\*Active\cc20220908\grangerres.mat");

% 400
GRANGERPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\**\single\**\*Active\cc20221019\grangerres.mat");

% GRANGERPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\**\single\XX\7-10Freq Active\xx20221017\grangerres.mat");
% GRANGERPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\**\single\XX\7-10Freq Active\xx20221018\grangerres.mat");

GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
[~, temp] = cellfun(@(x) getLastDirPath(x, 5), GRANGERPATHs, "UniformOutput", false);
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
data([1, 2]) = [];
nSTDs([1, 2]) = []; 

ISI = data(1).ISI;
fRanges{1} = 1000 / ISI + [-0.2, 0.2];

binSize = 100; % ms
step = 100; % ms

channels = 1:64;

order_selected = [5, min(nSTDs) - 1];

%%
varNames = fieldnames(data);
dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));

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

%% 
for mIndex = 1:length(monkeyIDs)
    posIndex = 2 * (monkeyIDs(mIndex) - 1) + 2 - mod(1:length(dirNames), 2)';

    figure;
    for dIndex = 1:length(dirNames)

        for fIndex = 1:length(fIdx)
            mAxes(dIndex, fIndex, mIndex) = mSubplot(length(dirNames), length(fIdx), length(fIdx) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = squeeze(mean(rho{dIndex}(:, fIndex, :, mIndex), 3));

            % FDR corrected for channels
            pTemp_pos = squeeze(p_pos{dIndex}(:, fIndex, :, mIndex))';
            mask_pos = rowFcn(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_pos, "UniformOutput", false);
            mask_pos = all(cat(1, mask_pos{:})', 2);

            pTemp_neg = squeeze(p_neg{dIndex}(:, fIndex, :, mIndex))';
            mask_neg = rowFcn(@(x) fdr_bh(x, alphaVal, 'pdep'), pTemp_neg, "UniformOutput", false);
            mask_neg = all(cat(1, mask_neg{:})', 2);

            % mask = mask_pos | mask_neg;
            mask = mask_pos;

            % exclude bad channels
            % if endsWith(dirNames{dIndex}, "AC")
            %     chs = eval([MONKEYs{mIndex}, '_chs2AvgAC']);
            % else
            %     chs = eval([MONKEYs{mIndex}, '_chs2AvgPFC']);
            % end
            % mask = mask & ismember(channels, chs)';

            plotTopo(mAxes(dIndex, fIndex, mIndex), temp, [8, 8], "contourVal", mask, "contourTh", 0.4, "marker", "x");
            % plotTopo(mAxes(dIndex, fIndex, mIndex), temp, [8, 8], "contourOpt", "off");
            
            colormap(mAxes(dIndex, fIndex, mIndex), flipud(slanCM('RdYlBu')));

            % if dIndex == 1
            %     title(fBands{fIndex}, "FontSize", 14, "FontWeight", "bold");
            % end
            % 
            % if fIndex == 1
            %     ylabel(dirs{dIndex});
            % end

            layoutAxes(dIndex, fIndex, mIndex) = plotLayout(gca, posIndex(dIndex));
        end

        % cb = mColorbar(mAxes(dIndex, end));
        % cb.Label.String = 'Spearman''s \rho';
        % cb.Label.FontSize = 12;
        % cb.Label.FontWeight = 'bold';
        % cb.Label.VerticalAlignment = 'bottom';
        % cb.Label.Rotation = -90;
    end
    scaleAxes(mAxes(:, :, mIndex), "c", [-1, 1], "ignoreInvisible", true);
    addTitle2Fig(['Prediction | ', MONKEYs{monkeyIDs(mIndex)}], "FontSize", 14, "FontWeight", "bold");
end

%% 
% setAxes(mAxes(:), "Visible", "off");
for mIndex = 1:length(monkeyIDs)
    for dIndex = 1:length(dirs)
        for fIndex = 1:length(fBands)
            mExportgraphics([mAxes(dIndex, fIndex, mIndex), layoutAxes(dIndex, fIndex, mIndex)], ...
                ['..\Figures\granger final output\', MONKEYs{monkeyIDs(mIndex)}, '\Prediction\granger\Prediction ', dirNames{dIndex}, '-', num2str(fIndex), '(', num2str(ISI), ').jpg'], ...
                "Resolution", 600);
        end
    end
end

exportcolorbar([-1, 1], "colorbar demo.jpg", flipud(slanCM('RdYlBu')));

%%
edges = ISI * (order_selected - 1):step:ISI * (min(nSTDs) - 1);
% edges = data(1).t;

figure
for fIndex = 1:length(fBands)
    mSubplot(2, length(fBands), fIndex);
    temp = calchMean({data(1:2:end).grangerspctrm_AC2PFC_topoAC}');
    temp = squeeze(temp(:, fIndex, :))';
    plot(edges, temp, "Color", "b");
    hold on;
    errorbar(edges, mean(temp, 2), SE(temp, 2), "Color", "r", "LineWidth", 2);

    mSubplot(2, length(fBands), length(fBands) + fIndex);
    temp = calchMean({data(2:2:end).grangerspctrm_AC2PFC_topoAC}');
    temp = squeeze(temp(:, fIndex, :))';
    plot(edges, temp, "Color", "b");
    hold on;
    errorbar(edges, mean(temp, 2), SE(temp, 2), "Color", "r", "LineWidth", 2);
end
scaleAxes("y")