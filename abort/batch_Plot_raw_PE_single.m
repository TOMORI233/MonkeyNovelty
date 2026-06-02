ccc;

RAWDATAPATHs = dir("..\MAT Data\pre (re-referenced)\single\**\7-10Freq Active\**\PE Data_*.mat");
MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);
CWTPATHs = arrayfun(@(x) fileparts(strrep(x, '\pre\', '\cwt result\PE\')), RAWDATAPATHs);
FIGUREPATHs = arrayfun(@(x) fileparts(strrep(x, '\MAT Data\', '\Figures\')), RAWDATAPATHs);
arrayfun(@mkdir, FIGUREPATHs);

%% Params
colors = cellfun(@(x) x / 255, {[200 200 200], [0 0 0], [0 0 255], [255 128 0], [255 0 0]}, "UniformOutput", false);

%% 
for mIndex = 1:length(RAWDATAPATHs)
    close all;
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex), "trialsECOG", "dRatio", "dRatioAll", "fs", "ISI", "windowPE");
    
    clearvars chData
    for dIndex = 1:length(dRatio)
        idx = dRatioAll == dRatio(dIndex);
        chData(dIndex, 1).chMean = calchMean(trialsECOG(idx));
        chData(dIndex).chErr = calchErr(trialsECOG(idx));
        chData(dIndex).color = colors{dIndex};
        chData(dIndex).legend = num2str(dRatio(dIndex));
    end

    FigRawWave = plotRawWaveMulti(chData, windowPE);
    scaleAxes(FigRawWave, "x", [0, 800]);
    scaleAxes(FigRawWave, "y", "on", "symOpt", "max");
    mu.addLines(FigRawWave, struct("X", 0));
    mu.print(FigRawWave, fullfile(FIGUREPATHs(mIndex), ['Raw wave PE-', AREAs{mIndex}, '.jpg']), "-djpeg", "-r300");

    temp = dir(fullfile(CWTPATHs(mIndex), strcat("cwtres_", AREAs{mIndex}, "-CH*.mat")));
    load(fullfile(temp(1).folder, temp(1).name), "f", "coi");
    cwtres = arrayfun(@(x) load(fullfile(x.folder, x.name)).cwtres, temp, "UniformOutput", false);
    cwtres = cat(2, cwtres{:});
    FigTFR_dev = plotTFA(cwtres(dRatioAll ~= dRatio(1), :, :, :), f, coi, windowPE, ['DEV (N=', num2str(sum(dRatioAll ~= dRatio(1))), ')']);
    FigTFR_std = plotTFA(cwtres(dRatioAll == dRatio(1), :, :, :), f, coi, windowPE, ['STD (N=', num2str(sum(dRatioAll == dRatio(1))), ')']);
    scaleAxes([FigTFR_dev, FigTFR_std], "x", [-500, 800]);
    scaleAxes([FigTFR_dev, FigTFR_std], "c", "on");
    mu.print(FigTFR_dev, fullfile(FIGUREPATHs(mIndex), ['TFR PE dev-', AREAs{mIndex}, '.jpg']), "-djpeg", "-r300");
    mu.print(FigTFR_std, fullfile(FIGUREPATHs(mIndex), ['TFR PE std-', AREAs{mIndex}, '.jpg']), "-djpeg", "-r300");
end
