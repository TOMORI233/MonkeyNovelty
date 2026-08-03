%%% Figure 1C: behavior result example
ccc;

%% Load behavior data
temp = dir("..\MAT Data\pre\**\cc20220520\Behavior.mat");
data = load(fullfile(temp.folder, temp.name));

mu.parsestruct(data);

%% Plot settings
colors = {[35 71 153], [244 179 179], [240 133 25], [233 90 111], [230 33 41]};
colors = cellfun(@(x) x / 255, colors, "UniformOutput", false);

%% Plot
Fig = figure;
ax = mu.subplot(1, 1, 1, "shape", "square-min");
hold on;

plot(1:length(ratio), ratio, ...
    "Color", [0, 0, 0], ...
    "LineWidth", 0.75, ...
    "LineStyle", "--");

for index = 1:numel(ratio)
    scatter(index, ratio(index), 60, ...
        "MarkerFaceColor", colors{index}, ...
        "MarkerEdgeColor", "none");
end

xticks(1:length(ratio));
xticklabels(compose('%g', dRatio));
xlim([0.8, length(ratio)]);
ylim([0, 1]);
yticks(0:0.2:1);

xlabel('Frequency ratio (target/standard)');
ylabel('Push ratio');

mu.setPlotMode(Fig, "pdf", "*.LineWidth", 0.75, "*.SizeData", 60);
mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 1C.pdf', 85, 75);

%% Save minimal Zenodo dataset
zenodoRoot = "..\MAT Data\figure data\zenodo";
figDir = fullfile(zenodoRoot, "Figure_01");

if ~exist(figDir, "dir")
    mkdir(figDir);
end

D = struct();

D.meta.figure = "Figure 1";
D.meta.panel = "C";
D.meta.description = "Button-push ratio as a function of target/standard frequency ratio in an example behavioral session from monkey C.";
D.meta.monkeyCode = "CC";
D.meta.monkeyLabel = "C";
D.meta.session = "cc20220520";
D.meta.condition = "Active";
D.meta.sourceBehaviorFile = string(fullfile(temp.folder, temp.name));
D.meta.createdAt = string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));
D.meta.sourceScript = string(mfilename);
D.meta.note = "Minimal panel-level data required to reproduce Figure 1C.";

D.data.targetStandardRatio = dRatio(:);
D.data.pushRatio = ratio(:);
D.data.xPosition = (1:numel(ratio))';
D.data.trialAll = trialAll;

D.table = table( ...
    D.data.xPosition, ...
    D.data.targetStandardRatio, ...
    D.data.pushRatio, ...
    'VariableNames', {'xPosition', 'targetStandardRatio', 'pushRatio'} ...
);

D.plot.colors = cat(1, colors{:});
D.plot.lineColor = [0, 0, 0];
D.plot.lineWidth = 0.75;
D.plot.lineStyle = "--";
D.plot.markerSize = 60;
D.plot.markerEdgeColor = "none";
D.plot.xlim = [0.8, length(ratio)];
D.plot.ylim = [0, 1];
D.plot.xticks = 1:length(ratio);
D.plot.xticklabels = compose('%g', dRatio(:));
D.plot.yticks = 0:0.2:1;
D.plot.xlabel = "Frequency ratio (target/standard)";
D.plot.ylabel = "Push ratio";

save(fullfile(figDir, "Fig1C_behavior_push_ratio.mat"), "D", "-v7.3");

fprintf("Saved Figure 1C panel data to:\n%s\n", ...
    fullfile(figDir, "Fig1C_behavior_push_ratio.mat"));
