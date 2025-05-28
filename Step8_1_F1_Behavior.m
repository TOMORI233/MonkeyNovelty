ccc;

temp = dir("D:\Lab members\XHX\ECOG\MAT Data\pre\**\cc20220520\Behavior.mat");
load(fullfile(temp.folder, temp.name));

figure;
mSubplot(1, 1, 1, "shape", "square-min");
plot(1:length(ratio), ratio, "r.-", "LineWidth", 2, "MarkerSize", 20);
xticks(1:length(ratio));
xticklabels(num2str(dRatio(:)));
xlim([0.5, length(ratio) + 0.5]);
ylim([0, 1]);
xlabel("Frequency ratio DEV/STD");
ylabel("Ratio of novelty detection");