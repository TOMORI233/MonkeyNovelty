ccc;

temp = dir("D:\Lab members\XHX\ECOG\MAT Data\pre\**\cc20220520\Behavior.mat");
data = load(fullfile(temp.folder, temp.name));

mu.parsestruct(data);

colors = {[35 71 153], [244 179 179], [240 133 25], [233 90 111], [230 33 41]};
colors = cellfun(@(x) x/255, colors, "UniformOutput", false);

figure;
ax = mu.subplot(1, 1, 1, "shape", "square-min");
hold on;
plot(1:length(ratio), ratio, "Color", [0, 0, 0], "LineWidth", 0.75, "LineStyle", "--");
for index = 1:numel(ratio)
    scatter(index, ratio(index), 60, "MarkerFaceColor", colors{index}, "MarkerEdgeColor", "none");
end
xticks(1:length(ratio));
xticklabels(compose('%g', dRatio));
xlim([0.8, length(ratio)]);
ylim([0, 1]);
yticks([0, 0.5, 1]);
xlabel('Frequency ratio (dev/std)');
ylabel('Push ratio');
mu.setAxes("default", "FontWeight", "normal", "TickLength", [0.02, 0.01]);

mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\Figure 1C.pdf', 100, 90);
save("..\MAT Data\figure data\figure 1C.mat", "data");