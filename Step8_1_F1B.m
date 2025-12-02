ccc;

temp = dir("D:\Lab members\XHX\ECOG\MAT Data\pre\**\cc20220520\Behavior.mat");
load(fullfile(temp.folder, temp.name));

figure;
mu.subplot(1, 1, 1, "shape", "square-min");
plot(1:length(ratio), ratio, "k.-", "LineWidth", 0.75, "MarkerSize", 12);
xticks(1:length(ratio));
xticklabels(compose('%g', dRatio));
xlim([0.5, length(ratio) + 0.5]);
ylim([0, 1]);
yticks([0, 0.5, 1]);
mu.setAxes("default");
mu.setAxes("FontWeight", "normal", "TickLength", [0.02, 0.01]);

mu.exportFigure2PDF(gcf, '..\Figures\final output\behavior.pdf', 90, 40);