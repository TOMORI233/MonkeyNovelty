clear; clc;

%% 
GRANGERPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\population\**\*Active\grangerres.mat");
GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
[~, temp] = cellfun(@(x) getLastDirPath(x, 4), GRANGERPATHs, "UniformOutput", false);
nSTDs = cellfun(@(x) str2double(x{1}), temp);

%% 
alphaVal = 0.01;

run("private\plotConfig.m");

MONKEYs = {'CC'; 'XX'};

%% 
for index = 1:length(GRANGERPATHs)
    data(index) = load(GRANGERPATHs{index});
end

data([1, 2]) = []; % abort stdNum=10
ISI = data(1).ISI;

%%
varNames = fieldnames(data);
dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));

for index = 1:length(data)
    t = data(index).t;
    f = data(index).f;

    tIdx = t >= ISI * (4 - 1) & t <= ISI * min(nSTDs);
    data(index).t = t(tIdx);

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    for dIndex = 1:length(dirNames)
        data(index).(dirNames{dIndex}) = data(index).(dirNames{dIndex})(:, :, tIdx);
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

[rho, p] = deal(cell(length(dirNames), 1));

% for each direction
for dIndex = 1:length(dirNames)
    nch = size(data(1).(dirNames{dIndex}), 1);
    [rhoTemp, pTemp] = deal(zeros(nch, length(fIdx), length(nSTDs) / length(monkeyIDs), length(monkeyIDs)));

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
                   pTemp(:, fIndex, nIndex, mIndex)] = corr(t(:), temp', "type", "Spearman", "tail", "right");
            end

        end

    end

    rho{dIndex} = rhoTemp;
    p{dIndex} = pTemp;
end

mask = cellfun(@(x) squeeze(all(x < alphaVal, 3)), p, "UniformOutput", false);

%% 
for mIndex = 1:length(monkeyIDs)
    posIndex = 2 * (monkeyIDs(mIndex) - 1) + 2 - mod(1:length(dirNames), 2)';

    figure;
    for dIndex = 1:length(dirNames)

        for fIndex = 1:length(fIdx)
            mAxes(dIndex, fIndex) = mSubplot(length(dirNames), length(fIdx), length(fIdx) * (dIndex - 1) + fIndex, "shape", "square-min");
            temp = squeeze(mean(rho{dIndex}(:, fIndex, :, mIndex), 3));
            plotTopo(temp, [8, 8], "contourVal", mask{dIndex}(:, fIndex, mIndex));
            if dIndex == 1
                title(fBands{fIndex}, "FontSize", 14, "FontWeight", "bold");
            end
            if fIndex == 1
                ylabel(dirs{dIndex});
            end
        end
        temp = get(gca, "Position");
        cb = colorbar("Location", "west");
        cb.Position = [temp(1) + temp(3) + 0.01, temp(2), 0.005, temp(4)];
        cb.Label.String = 'Spearman''s \rho';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.VerticalAlignment = 'bottom';
        cb.Label.Rotation = -90;
    end
    rowFcn(@(x) scaleAxes(x, "c", "on", "symOpt", "max"), mAxes);
    rowFcn(@(x, y) plotLayout(x, y), mAxes, posIndex);
    addTitle2Fig(['Prediction | ', MONKEYs{mIndex}], "FontSize", 14, "FontWeight", "bold");
end