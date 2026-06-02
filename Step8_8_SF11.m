%% Step8_7_SF11
% Supplementary Figure 11
% Passive prediction-error GC cross-ratio temporal correlation matrices.
%
% Structure:
%   1) Load passive differential PE-GC results
%   2) Compute band/time-window averaged topographies
%   3) Compute cross-ratio Spearman correlation matrices
%   4) Plot SFigure 11A-B
%   5) Save one independent MAT file per panel
%
% Notes:
%   - No local functions.
%   - No old upload mixed MAT files.
%   - Keeps original logic:
%       * passive condition
%       * ratios 1.04, 1.06, 1.08
%       * right-tailed Spearman correlation
%       * one-monkey significance marker: all ratio-pairs significant in that monkey
%       * both-monkeys significance marker: all ratio-pairs significant in both monkeys

ccc;

%% Paths
DIFFPATHs = dir("..\MAT Data\granger result diff\PE\**\average\**\*Passive\grangerres.mat");
DIFFPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DIFFPATHs, "UniformOutput", false);
DIFFPATHs = DIFFPATHs(:);

% Exclude dev-only folders and maintain ratios 1.04, 1.06, 1.08, matching original script.
DIFFPATHs(contains(DIFFPATHs, '\PE\dev\')) = [];
DIFFPATHs(1:2) = [];

zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Supplementary_Figure_11");
if ~exist(figDir, "dir")
    mkdir(figDir);
end

%% Params
alphaVal = 0.05;
MONKEYs = {'CC'; 'XX'};

run("private\plotConfig.m");

createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
sourceScript = string(mfilename);

%% Load common variables
load(DIFFPATHs{1}, "channelcmb", "nChAC", "nChPFC", "f", "t", "tRanges", "edges");

%% Load and categorize all passive differential GC data
monkeyIDs = [];

data = struct([]);
for index = 1:length(DIFFPATHs)

    disp(['Current SFig11 load: ', DIFFPATHs{index}]);

    [~, ~, MONKEY] = mu.getlastpath(DIFFPATHs{index}, 2);
    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);

    load(DIFFPATHs{index}, "grangerspctrm", "monkeyID");

    % Creates variables named grangerspctrm_*_topo* in the workspace.
    run("private\section_granger_categorization.m");

    data = mu.structcat(data, mu.getVarsFromWorkspace("^grangerspctrm_.*_topo.*$")); %#ok<SAGROW>
    data(index).sourceFile = string(DIFFPATHs{index});
    data(index).monkeyID = monkeyID;

    monkeyIDs = [monkeyIDs; monkeyID]; %#ok<AGROW>
end

dirNames = fieldnames(data(1));
dirNames = dirNames(startsWith(dirNames, "grangerspctrm_"));

data = mu.addfield(data, "monkeyID", monkeyIDs);

topos = cellfun(@(x) x(strfind(x, 'topo') + 4:end), dirNames, "UniformOutput", false);

%% Select time windows and frequency bands
% Original SFig11 excludes delta and uses first four time windows.
tRanges = tRanges(1:4);
edges = edges(1:4);

fRanges = fRanges(2:end);
fBands = fBands(2:end);

tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

nTime = length(tIdx);
nFreq = length(fIdx);

dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

nDir = length(dirs);

%% Average GC maps within selected time windows and frequency bands
for index = 1:length(data)

    for dIndex = 1:length(dirNames)

        temp = data(index).(dirNames{dIndex});

        temp = cellfun(@(x) mean(temp(:, :, x), 3), tIdx, "UniformOutput", false);
        temp = cat(3, temp{:});

        temp = cellfun(@(x) mean(temp(:, x, :), 2), fIdx, "UniformOutput", false);
        temp = cat(2, temp{:});

        data(index).(dirNames{dIndex}) = temp;
    end
end

%% Cross-ratio Spearman correlation matrices
monkeyIDsUnique = unique([data.monkeyID])';

for mIndex = 1:length(monkeyIDsUnique)

    dataTemp = data([data.monkeyID] == monkeyIDsUnique(mIndex));
    pairs = nchoosek(1:length(dataTemp), 2);
    npair = size(pairs, 1);

    MONKEY = MONKEYs{monkeyIDsUnique(mIndex)};

    chs2AvgAC = eval([MONKEY, '_chs2AvgAC']);
    chs2AvgPFC = eval([MONKEY, '_chs2AvgPFC']);
    chs2Avg = cellfun(@(x) evalin("caller", ['chs2Avg', x]), topos, "UniformOutput", false);

    if mIndex == 1
        [rho, p] = deal(zeros(nTime, nTime, nFreq, nDir, npair, length(monkeyIDsUnique)));
    end

    for pIndex = 1:npair

        tempPair = dataTemp(pairs(pIndex, :));

        for dIndex = 1:nDir

            grangerspctrmTemp = cat(4, tempPair.(dirNames{dIndex})); % chan x freq x time x ratioPairMember

            for fIndex = 1:nFreq
                [rho(:, :, fIndex, dIndex, pIndex, mIndex), ...
                 p(:, :, fIndex, dIndex, pIndex, mIndex)] = corr( ...
                    squeeze(grangerspctrmTemp(chs2Avg{dIndex}, fIndex, :, 1)), ...
                    squeeze(grangerspctrmTemp(chs2Avg{dIndex}, fIndex, :, 2)), ...
                    "type", "Spearman", ...
                    "tail", "right");
            end
        end
    end
end

%% Significance masks
% p [time, time, freq, dir, ratioPair, monkey]
mask = p < alphaVal;
maskBoth = all(mask, [5, 6]);

%% Plot
clearvars ax

Figs = gobjects(numel(monkeyIDsUnique), 1);
cRange = cell(numel(monkeyIDsUnique), 1);

for mIndex = 1:numel(monkeyIDsUnique)

    Figs(mIndex) = figure;

    for dIndex = 1:nDir
        for fIndex = 1:nFreq

            ax(fIndex, dIndex, mIndex) = mu.subplot(Figs(mIndex), nDir, nFreq, ...
                nFreq * (dIndex - 1) + fIndex, ...
                "shape", "square-min", ...
                "margin_top", 0.2);

            hold(ax(fIndex, dIndex, mIndex), "on");

            temp = squeeze(mean(rho(:, :, fIndex, dIndex, :, mIndex), 5));
            imagesc("XData", edges, "YData", edges, "CData", temp);

            % Significant in one monkey only
            [Y, X] = find(squeeze(all(mask(:, :, fIndex, dIndex, :, mIndex), 5)) & ...
                          ~maskBoth(:, :, fIndex, dIndex));

            arrayfun(@(x, y) plot(edges(x), edges(y), ...
                "Marker", "o", ...
                "MarkerFaceColor", "w", ...
                "MarkerEdgeColor", "k", ...
                "MarkerSize", 2, ...
                "LineWidth", 0.3, ...
                "Tag", "setPlotModeExclusion"), X, Y);

            % Significant in both monkeys
            [Y, X] = find(maskBoth(:, :, fIndex, dIndex));

            arrayfun(@(x, y) plot(edges(x), edges(y), ...
                "Marker", "pentagram", ...
                "MarkerFaceColor", "w", ...
                "MarkerEdgeColor", "k", ...
                "MarkerSize", 5, ...
                "LineWidth", 0.3, ...
                "Tag", "setPlotModeExclusion"), X, Y);

            axis(ax(fIndex, dIndex, mIndex), "tight");
            xticklabels('');
            yticklabels('');
        end
    end

    cRange{mIndex} = mu.scaleAxes("c", [0, inf]);
    cRange{mIndex} = ceil(cRange{mIndex} * 10) / 10;
    mu.scaleAxes("c", cRange{mIndex});

    colormap(slanCM('YlOrRd'));
    mu.setPlotMode(gcf, "pdf", "Axes.Visible", "off");
end

% Original mapping:
%   Figs(2) = Monkey X -> SFigure 11A
%   Figs(1) = Monkey C -> SFigure 11B
mu.exportFigure2PDF(Figs(2), '..\Docs\Figures\pdf\single\SFigure 11A.pdf', 150, 75, "expandMode", "keepratio-height");
mu.exportFigure2PDF(Figs(1), '..\Docs\Figures\pdf\single\SFigure 11B.pdf', 150, 75, "expandMode", "keepratio-height");

%% Save one independent MAT file per panel
for mIndex = 1:numel(monkeyIDsUnique)

    monkeyID = monkeyIDsUnique(mIndex);
    MONKEY = MONKEYs{monkeyID};

    if strcmp(MONKEY, "XX")
        panel = "A";
        monkeyLabel = "X";
    elseif strcmp(MONKEY, "CC")
        panel = "B";
        monkeyLabel = "C";
    else
        panel = string(mIndex);
        monkeyLabel = string(MONKEY);
    end

    dataTemp = data([data.monkeyID] == monkeyID);

    D = struct();

    D.meta.figure = "Supplementary Figure 11";
    D.meta.panel = panel;
    D.meta.description = "Passive prediction-error differential GC cross-ratio temporal correlation matrices.";
    D.meta.monkeyCode = string(MONKEY);
    D.meta.monkeyLabel = monkeyLabel;
    D.meta.condition = "Passive";
    D.meta.createdAt = createdAt;
    D.meta.sourceScript = sourceScript;
    D.meta.sourceFiles = [dataTemp.sourceFile]';

    D.alpha = alphaVal;
    D.significance = "Right-tailed Spearman correlation across differential-GC topographies. Circle: all ratio pairs significant in this monkey. Pentagram: all ratio pairs significant in both monkeys.";

    D.edges_ms = edges;
    D.tRanges_ms = tRanges;
    D.fRanges_Hz = fRanges;
    D.fBands = fBands;
    D.dirNames = string(dirNames);
    D.dirLabels = string(dirs);
    D.topos = string(topos);

    D.ratioPairIndex = nchoosek(1:length(dataTemp), 2);
    D.rho = rho(:, :, :, :, :, mIndex);
    D.p = p(:, :, :, :, :, mIndex);
    D.maskThisMonkey = squeeze(all(mask(:, :, :, :, :, mIndex), 5));
    D.maskBothMonkeys = maskBoth;

    D.dataBandTimeAveraged = dataTemp;

    D.plot.cRange = cRange{mIndex};
    D.plot.colormap = "slanCM('YlOrRd')";
    D.plot.markerThisMonkey = "o";
    D.plot.markerBothMonkeys = "pentagram";

    save(fullfile(figDir, sprintf("SFig11%s_%s_passive_PE_GC_cross_ratio_correlation.mat", ...
        panel, MONKEY)), "D", "-v7.3");
end

fprintf("Saved Supplementary Figure 11 panel data to:\n%s\n", figDir);
