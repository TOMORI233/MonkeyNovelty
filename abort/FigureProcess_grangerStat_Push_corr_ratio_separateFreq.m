clear; clc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result minus base\Push\**\average\**\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs(contains(DIFFPATHs, '\Push\dev\')) = [];
DIFFPATHs(1:2) = []; % maintain 1.04, 1.06 and 1.08

%% Params
alphaVal = 0.05;

MONKEYs = {'CC'; 'XX'};

run("private\plotConfig.m");

%% Load
for index = 1:length(DIFFPATHs)
    data(index, 1) = load(DIFFPATHs{index});
end

varNames = fieldnames(data);
varNames(matches(varNames, regexpPattern("^grangerspctrm.*$")) | ...
         matches(varNames, regexpPattern("^chs2Avg.*$")) | ...
         matches(varNames, regexpPattern("monkeyID"))) = [];
mu.parsestruct(data(1), varNames{:});
dirNames = fieldnames(data);
dirNames = dirNames(matches(dirNames, regexpPattern("^grangerspctrm_.*$")));

%% 
nTime = length(t);
nFreq = length(f);

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);

%% corr
monkeyIDs = unique([data.monkeyID])';

for mIndex = 1:length(monkeyIDs)
    dataTemp = data([data.monkeyID] == monkeyIDs(mIndex));
    pairs = nchoosek(1:length(dataTemp), 2);
    npair = size(pairs, 1);

    if mIndex == 1
        [rho, p] = deal(zeros(nTime, nTime, nFreq, nDir, npair, length(monkeyIDs)));
    end

    for pIndex = 1:npair
        temp = dataTemp(pairs(pIndex, :));

        for dIndex = 1:nDir
            grangerspctrmTemp = cat(4, temp.(dirNames{dIndex})); % chan_freq_time_dratio
            for fIndex = 1:nFreq
                [rho(:, :, fIndex, dIndex, pIndex, mIndex), ...
                 p(:, :, fIndex, dIndex, pIndex, mIndex)] = corr(squeeze(grangerspctrmTemp(:, fIndex, :, 1)), ... ratio 1
                                                                 squeeze(grangerspctrmTemp(:, fIndex, :, 2)), ... ratio 2
                                                                 "type", "Spearman", "tail", "right");
            end
        end

    end
    
end

%%
mask = p < alphaVal;
plotsize = mu.autoplotsize(length(f));

for mIndex = 1:size(rho, 6)
    for dIndex = 1:size(rho, 4)
        figure;
        for fIndex = 1:size(rho, 3)
            mu.subplot(plotsize(1),plotsize(2),fIndex,"shape","square-min");
            imagesc("XData", t, "YData", t, ...
                    "CData", squeeze(mean(rho(:, :, fIndex, dIndex, :, mIndex) .* mask(:, :, fIndex, dIndex, :, mIndex), 5)));
            title(num2str(f(fIndex)));
        end
        setAxes(gcf, "XLimitMethod", "tight");
        setAxes(gcf, "YLimitMethod", "tight");
        setAxes(gcf, "XTickLabel", '');
        setAxes(gcf, "YTickLabel", '');
        colormap('jet');
        cb = colorbar("Position", [0.95, 0.1, 0.01, 0.8]);
        cb.Label.String = 'Spearman''s \rho';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.Rotation = -90;
        cb.Label.VerticalAlignment = 'bottom';
        scaleAxes("c", "off", [0, inf]);
        mu.addTitle([dirs{dIndex}, ' of ', MONKEYs{mIndex}]);
        mu.print(gcf, ['..\Figures\granger final output\Push ', dirNames{dIndex}, ' of ', MONKEYs{mIndex}, '.jpg'], "-djpeg", "-r600");
    end
end

%% frequency band
% [time, time, freq, dir, dratio, monkey]
rho_temp = squeeze(mean(rho .* (p < alphaVal), 5)); % [t,t,f,dir,monkey]
p_temp = squeeze(p);

fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

rho_avg = cellfun(@(x) mean(rho_temp(:, :, x, :, :), 3), fIdx, "UniformOutput", false);
rho_avg = cat(3, rho_avg{:});

[~, p_Fisher] = cellfun(@(x) Fisherstat(p_temp(:, :, x, :, :), 3, alphaVal), fIdx, "UniformOutput", false);
p_Fisher = cat(3, p_Fisher{:});

%% 
for mIndex = 1:size(rho_avg, 5)
    figure;
    for dIndex = 1:size(rho_avg, 4)
        for fIndex = 1:size(rho_avg, 3)
            mu.subplot(size(rho_avg, 4), size(rho_avg, 3), (dIndex - 1) * size(rho_avg, 3) + fIndex, "shape", "square-min");
            imagesc("XData", t, "YData", t, ...
                    "CData", squeeze(rho_avg(:,:,fIndex,dIndex,mIndex) .* (p_Fisher(:,:,fIndex,dIndex,mIndex) < alphaVal / length(t) ^ 2)));
            if dIndex == 1
                title(fBands{fIndex});
            end
            if fIndex == 1
                ylabel(dirs{dIndex});
            end
        end
        setAxes(gcf, "XLimitMethod", "tight");
        setAxes(gcf, "YLimitMethod", "tight");
    end
    colormap('jet');
    cb = colorbar("Position", [0.96, 0.1, 0.01, 0.84]);
    cb.Label.String = 'Spearman''s \rho';
    cb.Label.FontSize = 12;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';
    scaleAxes("x", [-500, 0]);
    scaleAxes("y", [-500, 0]);
    scaleAxes("c", "off", [0, inf]);
    mu.addTitle(MONKEYs{mIndex});
end
