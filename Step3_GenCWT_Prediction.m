ccc;

% RAWDATAPATHs = dir("..\MAT Data\pre (granger)\single\**\*Active\**\Prediction Data_*.mat");
RAWDATAPATHs = dir("..\MAT Data\pre (granger)\single\**\*Passive\**\Prediction Data_*.mat");
MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);

%% Parmas
fRange = [0, 100]; % Hz
T = 10e3; % ms

%% Generate cwt result
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex));
    t0 = linspace(windowP(1), windowP(2), size(trialsECOG{1}, 2));
    nCh = size(trialsECOG{1}, 1);
    ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh)'));

    load(RAWDATAPATHs(mIndex), "trialAll");
    nSTDs = unique([trialAll.stdNum])';

    for sIndex = 1:length(nSTDs)
        disp(['Current: number of STD = ', num2str(nSTDs(sIndex))]);
        SAVEPATH = strrep(fileparts(RAWDATAPATHs(mIndex)), '\pre (granger)\', ['\cwt result\Prediction\', num2str(nSTDs(sIndex)), '\']);
        mkdir(SAVEPATH);

        windowNew = [0, ISI * nSTDs(sIndex)];
        tIdx = find(t0 >= windowNew(1), 1):find(t0 >= windowNew(2), 1);
        t = t0(tIdx);

        % tailor and pad
        trialsECOG_temp = mu.cutdata(trialsECOG([trialAll.stdNum] == nSTDs(sIndex)), windowP, windowNew);
        nTime = size(trialsECOG_temp{1}, 2);
        nPad = fix((T / 1000 * fs + 1 - nTime) / 2);
        trialsECOG_temp = cellfun(@(x) wextend(2, 'zpd', x, [0, nPad]), trialsECOG_temp, "UniformOutput", false);

        % init t, f and coi
        [~, f, coi] = mu.cwt(trialsECOG_temp{1}(1, :), fs, "mode", "CPU");
        fIdx = dsearchn(f, fRange(:));
        fIdx = min(fIdx):max(fIdx);
        f = f(fIdx);
        coi = coi(nPad + 1:nPad + nTime);

        for cIndex = 1:nCh
            disp(['Current: ', AREAs{mIndex}, '-', num2str(cIndex)]);
            if exist(fullfile(SAVEPATH, ['cwtres_', AREAs{mIndex}, '-CH', ord(cIndex, :), '.mat']), 'file')
                continue;
            end
            temp = cellfun(@(x) x(cIndex, :), trialsECOG_temp, "UniformOutput", false);
            temp = mu.cwt(temp, fs, 20, "mode", "GPU");
            cwtres = temp(:, :, fIdx, nPad + 1:nPad + nTime);
            save(fullfile(SAVEPATH, ['cwtres_', AREAs{mIndex}, '-CH', ord(cIndex, :), '.mat']), "cwtres", "f", "coi", "t", "fs", "-v7.3");
        end

    end

end
