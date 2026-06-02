ccc;

RAWDATAPATHs = dir("..\MAT Data\pre (re-referenced)\single\**\7-10Freq Active\**\Prediction Data_*.mat");
MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);
CWTPATHs = arrayfun(@(x) fileparts(strrep(x, '\pre (re-referenced)\', '\cwt result\Prediction\')), RAWDATAPATHs);
FIGUREPATHs = arrayfun(@(x) fileparts(strrep(x, '\MAT Data\', '\Figures\')), RAWDATAPATHs);
arrayfun(@mkdir, FIGUREPATHs);

%% 
for mIndex = 1:length(RAWDATAPATHs)
    close all;
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex), "trialsECOG", "trialAll", "fs", "windowP", "ISI");
    nSTD = unique([trialAll.stdNum]);
    
    [~, chMean] = joinSTD(trialAll, trialsECOG, fs);
    FigRawWave = plotRawWave(chMean, [], windowP);
    scaleAxes(FigRawWave, "x", [0, nSTD(end) * ISI]);
    scaleAxes(FigRawWave, "y", "on", "symOpt", "max");
    mu.addLines(FigRawWave, struct("X", num2cell((0:nSTD(end))' * ISI)));
    mu.print(FigRawWave, fullfile(FIGUREPATHs(mIndex), ['Raw wave Prediction-', AREAs{mIndex}, '.jpg']), "-djpeg", "-r300");

    % plot TFR for prediction
    temp = dir(fullfile(CWTPATHs(mIndex), strcat("cwtres_", AREAs{mIndex}, "-CH*.mat")));
    load(fullfile(temp(1).folder, temp(1).name), "f", "coi", "t");
    cwtres = arrayfun(@(x) load(fullfile(x.folder, x.name)).cwtres, temp, "UniformOutput", false);
    cwtres = cat(2, cwtres{:});
    [nTrial, nCh, nFreq, nTime] = size(cwtres);
    res = zeros(nCh, nFreq, nTime);
    for sIndex = 1:length(nSTD)
        trialIdx = [trialAll.stdNum] >= nSTD(sIndex);
        if sIndex == 1
            timeIdx = 1:find(t >= ISI * nSTD(sIndex), 1) - 1;
        elseif sIndex == length(nSTD)
            timeIdx = find(t >= ISI * (nSTD(sIndex) - 1), 1):length(t);
        else
            timeIdx = find(t >= ISI * (nSTD(sIndex) - 1), 1):find(t >= ISI * nSTD(sIndex), 1) - 1;
        end
        res(:, :, timeIdx) = squeeze(mean(abs(cwtres(trialIdx, :, :, timeIdx)), 1));
    end
    FigTFR = plotTFA(res, f, coi, [t(1), t(end)]);
    mu.addLines(FigTFR, struct("X", num2cell((0:nSTD(end))' * ISI), "color", "w", "style", "--", "width", 0.6));
    mu.print(FigTFR, fullfile(FIGUREPATHs(mIndex), ['TFR Prediction-', AREAs{mIndex}, '.jpg']), "-djpeg", "-r300");
end
