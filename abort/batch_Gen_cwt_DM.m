ccc;

RAWDATAPATHs = dir("..\MAT Data\pre (granger)\single\**\DM Data_*.mat");
MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);
SAVEPATHs = arrayfun(@(x) fileparts(strrep(x, '\pre (granger)\', '\cwt result\DM\')), RAWDATAPATHs);
arrayfun(@mkdir, SAVEPATHs);

%% Parmas
fRange = [0, 100]; % Hz
windowNew = [0, 1000]; % ms
T = 10e3; % ms

%% Generate cwt result
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex), "trialsECOG_C", "trialsECOG_W", "fs", "windowDM", "dRatio_selected");
    t = linspace(windowDM(1), windowDM(2), size(trialsECOG_C{1}{1}, 2));
    tIdx = find(t >= windowNew(1), 1):find(t >= windowNew(2), 1);
    t = t(tIdx);

    trialsECOG = cat(1, trialsECOG_C, trialsECOG_W);
    correctIdx = [true(length(trialsECOG{1}), 1); ...
                  true(length(trialsECOG{2}), 1); ...
                  false(length(trialsECOG{3}), 1); ...
                  false(length(trialsECOG{4}), 1)];
    ratioIdx = [ones(length(trialsECOG{1}), 1); ...
                ones(length(trialsECOG{2}), 1) * 2; ...
                ones(length(trialsECOG{3}), 1); ...
                ones(length(trialsECOG{4}), 1) * 2];
    trialsECOG = cat(1, trialsECOG{:});

    % tailor and pad
    trialsECOG = mu.cutdata(trialsECOG, windowDM, windowNew);
    nCh = size(trialsECOG{1}, 1);
    nTime = size(trialsECOG{1}, 2);
    nPad = fix((T / 1000 * fs + 1 - nTime) / 2);
    trialsECOG = cellfun(@(x) wextend(2, 'zpd', x, [0, nPad]), trialsECOG, "UniformOutput", false);

    % init t, f and coi
    [~, f, coi] = mu.cwt(trialsECOG{1}(1, :), fs, "mode", "CPU");
    fIdx = dsearchn(f, fRange(:));
    fIdx = min(fIdx):max(fIdx);
    f = f(fIdx);
    coi = coi(nPad + 1:nPad + nTime);

    ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh)'));
    for cIndex = 1:nCh
        disp(['Current: ', AREAs{mIndex}, '-', num2str(cIndex)]);
        if exist(fullfile(SAVEPATHs(mIndex), ['cwtres_', AREAs{mIndex}, '-CH', ord(cIndex, :), '.mat']), 'file')
            continue;
        end
        temp = cellfun(@(x) x(cIndex, :), trialsECOG, "UniformOutput", false);
        temp = mu.cwt(temp, fs, 20, "mode", "GPU");
        cwtres = temp(:, :, fIdx, nPad + 1:nPad + nTime);
        save(fullfile(SAVEPATHs(mIndex), ['cwtres_', AREAs{mIndex}, '-CH', ord(cIndex, :), '.mat']), "correctIdx", "ratioIdx", "cwtres", "f", "coi", "t", "fs", "-v7.3");
    end

end
