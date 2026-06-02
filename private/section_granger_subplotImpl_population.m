grangerspctrm = eval(['grangerspctrm_', sourceArea, '2', targetArea, '_topo', topoArea]);
GC_tuning = eval(['GC_tuning_', sourceArea, '2', targetArea, '_topo', topoArea]);
chs2Avg = eval(['chs2Avg', topoArea]);

%% GC TFR
nCh = size(grangerspctrm, 2);

figure;
plotSize = mu.autoplotsize(nCh);
for cIndex = 1:nCh
    mu.subplot(plotSize(1), plotSize(2), cIndex, "padding_left", 0.02, "padding_right", 0.05);
    imagesc("XData", t, "YData", f, "CData", squeeze(mean(grangerspctrm(:, cIndex, :, :), 1)));
    hold on;
    plot(t, coi, "w--");
    set(gca, "YScale", "log");
    set(gca, "XLimitMethod", "tight");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(0:nextpow2(max(f)) - 1)]);
    
    if cIndex <= (plotSize(1) - 1) * plotSize(2)
        xticklabels('');
    else
        xlabel('Time(ms)');
    end
    if ~ismember(cIndex, 1:plotSize(2):nCh)
        yticklabels('');
    else
        ylabel('Freq(Hz)');
    end
end
colormap('jet');
scaleAxes("c", "on", [0, inf]);
cb = colorbar("Position", [0.95, 0.12, 0.01, 0.8]);
cb.Label.String = 'GC';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.Rotation = -90;
cb.Label.VerticalAlignment = 'bottom';
mu.addTitle([sourceArea, ' to ', targetArea, ' | channels of ', topoArea], ...
             "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
mu.print(gcf, fullfile(FIGUREPATH, [sourceArea, '2', targetArea, ' GC TFR-', topoArea, '.jpg']), "-djpeg", "-r600");

%% GC Tuning
figure;
tuningMean = squeeze(mean(GC_tuning, 1)); % avg across days
for fIndex = 1:size(tuningMean, 2)
    mu.subplot(2, 3, fIndex, "margins", [0.1, 0.1, 0.15, 0.15]);
    plot(edges, squeeze(tuningMean(chs2Avg, fIndex, :)), "Color", "b");
    hold on;
    errorbar(edges, squeeze(mean(tuningMean(chs2Avg, fIndex, :), 1)), squeeze(SE(tuningMean(:, fIndex, :), 1)), "Color", "r", "LineWidth", 2);
    title([fBands{fIndex}, '(', num2str(roundn(fRanges{fIndex}(1), -2)), '~', num2str(roundn(fRanges{fIndex}(2), -2)), ' Hz)']);
    xlabel("Time (ms)");
    ylabel("GC");
    xlim([min(t), max(t)]);
end
mu.addLines(struct("X", num2cell(500 * ((1:max(t) / 500)' - 1))));
mu.addTitle([sourceArea, ' to ', targetArea, ' | channels of ', topoArea], ...
             "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
mu.print(gcf, fullfile(FIGUREPATH, [sourceArea, '2', targetArea, ' GC tuning-', topoArea, '.jpg']), "-djpeg", "-r600");

figure;
tuningMean = squeeze(mean(GC_tuning(:, chs2Avg, :, :), 2)); % avg across channels
tuningSE = squeeze(SE(GC_tuning(:, chs2Avg, :, :), 2)); % avg across channels
for fIndex = 1:size(tuningMean, 2)
    mu.subplot(2, 3, fIndex, "margins", [0.1, 0.1, 0.15, 0.15]);
    errorbar(edges, squeeze(tuningMean(:, fIndex, :)), squeeze(tuningSE(:, fIndex, :)), "Color", "b");
    hold on;
    errorbar(edges, squeeze(mean(tuningMean(:, fIndex, :), 1)), squeeze(SE(tuningMean(:, fIndex, :), 1)), "Color", "r", "LineWidth", 2);
    title([fBands{fIndex}, '(', num2str(roundn(fRanges{fIndex}(1), -2)), '~', num2str(roundn(fRanges{fIndex}(2), -2)), ' Hz)']);
    xlabel("Time (ms)");
    ylabel("GC");
    xlim([min(t), max(t)]);
end
mu.addLines(struct("X", num2cell(500 * ((1:max(t) / 500)' - 1))));
mu.addTitle([sourceArea, ' to ', targetArea, ' | channels of ', topoArea], ...
             "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
mu.print(gcf, fullfile(FIGUREPATH, [sourceArea, '2', targetArea, ' GC tuning-', topoArea, '(daily comparison).jpg']), "-djpeg", "-r600");
