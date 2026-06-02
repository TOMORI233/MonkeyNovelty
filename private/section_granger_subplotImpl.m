%% params
nChSource = eval(['nCh', sourceArea]);
nChTarget = eval(['nCh', targetArea]);
grangerspctrm = eval(['grangerspctrm_', sourceArea, '2', targetArea, '_topo', topoArea]);
chs2Avg = eval(['chs2Avg', topoArea]);

if strcmp(topoArea, 'AC')
    posIndex = 1;
else
    posIndex = 2;
end

fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);

GC_tuning = cellfun(@(x1) cell2mat(cellfun(@(x2) mean(grangerspctrm(chs2Avg, x1, x2), [2, 3])', tIdx, "UniformOutput", false)), fIdx, "UniformOutput", false);

%% time-frequency
figure;
plotSize = mu.autoplotsize(nChSource);
for cIndex = 1:nChSource
    mu.subplot(plotSize(1), plotSize(2), cIndex, "padding_left", 0.02, "padding_right", 0.05);
    imagesc("XData", t, "YData", f, "CData", squeeze(grangerspctrm(cIndex, :, :)));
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
    if ~ismember(cIndex, 1:plotSize(2):nChSource)
        yticklabels('');
    else
        ylabel('Freq(Hz)');
    end
end
colormap('jet');
scaleAxes("x", [t(min(cat(2, tIdx{:}))), t(max(cat(2, tIdx{:})))]);
scaleAxes("y", [min(cat(2, fRanges{:})), max(cat(2, fRanges{:}))]);
scaleAxes("c", "on", "symOpt", "positive");
cb = colorbar("Position", [0.95, 0.12, 0.01, 0.8]);
cb.Label.String = 'GC';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.Rotation = -90;
cb.Label.VerticalAlignment = 'bottom';
mu.addTitle([sourceArea, ' to ', targetArea, ' | channels of ', topoArea], ...
             "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
mu.print(gcf, fullfile(FIGUREPATH, [sourceArea, '2', targetArea, ' GC TFR-', topoArea, '.jpg']), "-djpeg", "-r600");

%% avg GC tuning
% figure;
% for fIndex = 1:length(GC_tuning)
%     mu.subplot(2, 3, fIndex, "margins", [0.1, 0.1, 0.15, 0.15]);
%     plot(edges, GC_tuning{fIndex}, "Color", "b");
%     hold on;
%     errorbar(edges, mean(GC_tuning{fIndex}, 2), SE(GC_tuning{fIndex}, 2), "Color", "r", "LineWidth", 2);
%     title([fBands{fIndex}, '(', num2str(roundn(fRanges{fIndex}(1), -2)), '~', num2str(roundn(fRanges{fIndex}(2), -2)), ' Hz)']);
%     xlabel("Time (ms)");
%     ylabel("GC");
%     xlim([t(min(cat(2, tIdx{:}))), t(max(cat(2, tIdx{:})))]);
% end
% mu.addLines(struct("X", num2cell(500 * ((1:max(t) / 500)' - 1))));
% mu.addTitle([sourceArea, ' to ', targetArea, ' | channels of ', topoArea], ...
%              "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
% mu.print(gcf, fullfile(FIGUREPATH, [sourceArea, '2', targetArea, ' GC tuning-', topoArea, '.jpg']), "-djpeg", "-r600");
