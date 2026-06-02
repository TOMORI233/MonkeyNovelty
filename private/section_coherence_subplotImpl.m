%% params
nChTopo = eval(['nCh', topoArea]);
coherencespctrm = eval(['coherencespctrm_topo', topoArea]);

if strcmp(topoArea, 'AC')
    posIndex = 1;
else
    posIndex = 2;
end

%% time-frequency
figure;
plotSize = mu.autoplotsize(nChTopo);
for cIndex = 1:nChTopo
    mu.subplot(plotSize(1), plotSize(2), cIndex, "padding_left", 0.02, "padding_right", 0.05);
    imagesc("XData", t, "YData", f, "CData", squeeze(coherencespctrm(cIndex, :, :)));
    hold on;
    plot(t, coi, "w--");
    set(gca, "XLimitMethod", "tight");
    set(gca, "YLimitMethod", "tight");
    if cIndex <= (plotSize(1) - 1) * plotSize(2)
        xticklabels('');
    else
        xlabel('Time(ms)');
    end
    if ~ismember(cIndex, 1:plotSize(2):nChTopo)
        yticklabels('');
    else
        ylabel('Freq(Hz)');
    end
end
colormap('jet');
scaleAxes("c", "on", [0, inf]);
cb = colorbar("Position", [0.95, 0.12, 0.01, 0.8]);
cb.Label.String = 'Coherence';
cb.Label.FontSize = 12;
cb.Label.FontWeight = 'bold';
cb.Label.Rotation = -90;
cb.Label.VerticalAlignment = 'bottom';
mu.print(gcf, fullfile(FIGUREPATH, ['Coherence TFR-', topoArea, '.jpg']), "-djpeg", "-r600");

%% avg Coherence tuning
fIdx = cellfun(@(x) find(f <= x(2), 1):min([find(f < x(1), 1) - 1, length(f)]), fRanges, "UniformOutput", false);
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);

Coh_tuning = cellfun(@(x1) cell2mat(cellfun(@(x2) mean(coherencespctrm(:, x1, x2), [2, 3])', tIdx, "UniformOutput", false)), fIdx, "UniformOutput", false);

figure;
for fIndex = 1:length(Coh_tuning)
    mu.subplot(2, 3, fIndex, "margins", [0.1, 0.1, 0.15, 0.15]);
    plot(edges, Coh_tuning{fIndex}, "Color", "b");
    hold on;
    errorbar(edges, mean(Coh_tuning{fIndex}, 2), SE(Coh_tuning{fIndex}, 2), "Color", "r", "LineWidth", 2);
    title([fBands{fIndex}, '(', num2str(roundn(fRanges{fIndex}(1), -2)), '~', num2str(roundn(fRanges{fIndex}(2), -2)), ' Hz)']);
    xlabel("Time (ms)");
    ylabel("Coherence");
end
mu.addLines(struct("X", num2cell(500 * ((1:max(t) / 500)' - 1))));
mu.addTitle(['channels of ', topoArea], ...
             "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
mu.print(gcf, fullfile(FIGUREPATH, ['Coherence tuning-', topoArea, '.jpg']), "-djpeg", "-r600");

%% avg Coherence topo
clearvars mAxes
if tRanges{end}(1) > 3000 % Prediction
    % from 3rd std sound
    tIdx = tIdx(find(cellfun(@(x) x(1), tRanges) >= 1000, 1):end);
    plotSize = [8, 9];
else
    plotSize = mu.autoplotsize(length(tIdx));
end

for fIndex = 1:length(fIdx)
    figure;
    for tIndex = 1:length(tIdx)
        mAxes(tIndex) = mu.subplot(plotSize(1), plotSize(2), tIndex, "shape", "square-min", "paddings", [0.02, 0.05, 0.01, 0.05]);
        plotTopo(mAxes(tIndex), mean(coherencespctrm(:, fIdx{fIndex}, tIdx{tIndex}), [2, 3]), [8, 8]);
        title([num2str(t(tIdx{tIndex}(1))), '~', num2str(t(tIdx{tIndex}(end))), ' ms'], "FontSize", 9);
    end

    scaleAxes("c", [0, inf]);

    cb = colorbar("Position", [0.95, 0.05, 0.01, 0.89]);
    cb.Label.String = 'Coherence';
    cb.Label.FontSize = 14;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';

    mu.addTitle(['topo of ', topoArea, ' | ', fBands{fIndex}, '(', num2str(roundn(fRanges{fIndex}(1), -2)), '~', num2str(roundn(fRanges{fIndex}(2), -2)), ' Hz)'], ...
                 "FontSize", 14, "FontWeight", "bold", "HorizontalAlignment", "center");
    
    plotLayout(mAxes, monkeyID + posIndex - 1);
    mu.print(gcf, fullfile(FIGUREPATH, ['Coherence topo-', topoArea, '-', fBands{fIndex}, '.jpg']), "-djpeg", "-r600");
end
