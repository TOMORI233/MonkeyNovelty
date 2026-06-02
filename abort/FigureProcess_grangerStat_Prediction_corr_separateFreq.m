clear; clc;

%%
GRANGERPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\average\**\*Active\grangerres.mat");
GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);

%%
alphaVal = 0.01;

run("private\plotConfig.m");

MONKEYs = {'CC'; 'XX'};

%%
for index = 1:length(GRANGERPATHs)
    data(index) = load(GRANGERPATHs{index});
end

%%
varNames = fieldnames(data);
dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));

for index = 1:length(data)
    t = data(index).t;
    f = data(index).f;

    tIdx = t >= 1500 & t <= 3500;
    data(index).t = t(tIdx);

    fIdx = 1:length(f);

    for dIndex = 1:length(dirNames)
        data(index).(dirNames{dIndex}) = data(index).(dirNames{dIndex})(:, :, tIdx);
    end

end

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nSTDs = length(data) / length(unique([data.monkeyID]));

%%
monkeyIDs = unique([data.monkeyID])';

[rho, p] = deal(cell(length(dirNames), 1));

% for each direction
for dIndex = 1:length(dirNames)
    nch = size(data(1).(dirNames{dIndex}), 1);
    [rhoTemp, pTemp] = deal(zeros(nch, length(fIdx), length(nSTDs), length(monkeyIDs)));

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
                
                % FDR
                [~, ~, pTemp(:, fIndex, nIndex, mIndex)] = fdr_bh(pTemp(:, fIndex, nIndex, mIndex), alphaVal, 'pdep');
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

    for dIndex = 1:length(dirNames)

        figure;
        clearvars mAxes
        plotSize = mu.autoplotsize(length(fIdx));
        for fIndex = 1:length(fIdx)
            mAxes(fIndex) = mu.subplot(plotSize(1), plotSize(2), fIndex, "shape", "square-min", "margin_top", 0.2);
            temp = squeeze(mean(rho{dIndex}(:, fIndex, :, mIndex), 3));
            plotTopo(temp, [8, 8], "contourVal", mask{dIndex}(:, fIndex, mIndex));
            title(num2str(f(fIndex)));
        end
        cb = colorbar("Location", "west");
        cb.Position = [0.95, 0.1, 0.01, 0.8];
        cb.Label.String = 'Spearman''s \rho';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.VerticalAlignment = 'bottom';
        cb.Label.Rotation = -90;
        scaleAxes("c", "off", "symOpt", "max")
        plotLayout(mAxes, posIndex(dIndex));
        mu.addTitle(['Prediction | ', MONKEYs{mIndex}, ' | ', dirs{dIndex}], "FontSize", 14, "FontWeight", "bold");
    end
    
end