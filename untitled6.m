cwtres = cat(1, dataCwtPFC.cwtres);
cwtres = abs(cwtres);

%% 
colors = cellfun(@(x) x / 255, {[0 0 0], [0 0 255], [255 128 0], [255 0 0]}, "UniformOutput", false);

figure;
mSubplot(1, 1, 1);
hold on;
for sIndex = 7:10
    tIdx = t >= 0 & t <= ISI * sIndex;
    plot(t(tIdx), squeeze(mean(cwtres([trialAll.stdNum] == sIndex & [trialAll.correct] & [trialAll.oddballType] == "STD", :, fIdx, tIdx), [1, 3])), "Color", colors{sIndex - 6}, "LineWidth", 2, "DisplayName", num2str(sIndex));
end
legend;

figure;
for sIndex = 7:10
    mAxes1(sIndex - 6) = mSubplot(4, 2, 2 * (sIndex - 6) - 1);
    tIdx = t0 >= 0 & t0 <= ISI * (sIndex + 1);
    trialIdx = [trialAll.stdNum] == sIndex & [trialAll.correct] & [trialAll.oddballType] == "STD";
    temp = calchMean(trialsECOG_PFC(trialIdx));
    plot(t0(tIdx), temp(exampleChPFC, tIdx), "Color", colors{sIndex - 6}, "LineWidth", 2, "DisplayName", num2str(sIndex));
    legend;
    xlim([0, 5000]);

    mAxes2(sIndex - 6) = mSubplot(4, 2, 2 * (sIndex - 6));
    tIdx = t >= 0 & t <= ISI * (sIndex + 1);
    imagesc("XData", t(tIdx), "YData", f, "CData", squeeze(mean(cwtres(trialIdx, :, :, tIdx), 1)));
    colormap('jet');
    set(gca, "YScale", "log");
    set(gca, "YLimitMethod", "tight");
    yticks([0, 2.^(0:nextpow2(max(f)) - 1)]);
    xlim([0, 5000]);
end
scaleAxes(mAxes1, "y", "symOpt", "max");
addLines2Axes(mAxes1, struct("X", num2cell(ISI * (0:9)')));
scaleAxes(mAxes2, "c");
addLines2Axes(mAxes2, struct("X", num2cell(ISI * (0:9)'), "color", "w"));
