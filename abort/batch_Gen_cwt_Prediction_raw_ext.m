ccc;

%% Paths
RAWPATHsAC = dir("..\MAT Data\pre (re-referenced ext)\single\**\7-10Freq Active\**\Prediction Data_AC.mat");
RAWPATHsAC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsAC, "UniformOutput", false);
RAWPATHsPFC = dir("..\MAT Data\pre (re-referenced ext)\single\**\7-10Freq Active\**\Prediction Data_PFC.mat");
RAWPATHsPFC = arrayfun(@(x) fullfile(x.folder, x.name), RAWPATHsPFC, "UniformOutput", false);

SAVEROOTPATH = getAbsPath("..\MAT Data\cwt result abs (ext)\Prediction\");

%% Params
run("private\plotConfig.m");

alphaVal = 0.05;

fRange = [0, 100]; % Hz
T = 10e3; % ms

ord = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:64)'));

%% 
for sIndex = 1:length(RAWPATHsAC)
    [~, temp] = mu.getlastpath(RAWPATHsAC{sIndex}, 3);
    dayStr = temp{end};
    protocol = temp{end - 1};
    monkey = temp{end - 2};

    load(RAWPATHsAC{sIndex}, "trialAll", "ISI", "windowP", "fs");
    nSTDs = unique([trialAll.stdNum])';
    t0 = windowP(1):1/fs*1000:windowP(2);
    
    dataRawAC = load(RAWPATHsAC{sIndex});
    dataRawPFC = load(RAWPATHsPFC{sIndex});
    
    % AC
    trialAll = cat(1, dataRawAC.trialAll);
    trialsECOG_AC = cat(1, dataRawAC.trialsECOG);
    for index = 1:length(nSTDs)
        SAVEPATH = fullfile(SAVEROOTPATH, num2str(nSTDs(index)), 'single', monkey, protocol, dayStr);
        mkdir(SAVEPATH);
    
        trialsECOG_temp = trialsECOG_AC([trialAll.stdNum] == nSTDs(index));
    
        % tailor and pad
        windowNew = [0, ISI * nSTDs(index)];
        tIdx = find(t0 >= windowNew(1), 1):find(t0 >= windowNew(2), 1);
        t = t0(tIdx);
        trialsECOG_temp = mu.cutdata(trialsECOG_temp, windowP, windowNew);
        nTime = size(trialsECOG_temp{1}, 2);
        nCh = size(trialsECOG_temp{1}, 1);
        nPad = fix((T / 1000 * fs + 1 - nTime) / 2);
        trialsECOG_temp = cellfun(@(x) wextend(2, 'zpd', x, [0, nPad]), trialsECOG_temp, "UniformOutput", false);
        
        % init t, f and coi
        [~, f, coi] = mu.cwt(trialsECOG_temp{1}(1, :), fs, "mode", "CPU");
        fIdx = dsearchn(f, fRange(:));
        fIdx = min(fIdx):max(fIdx);
        f = f(fIdx);
        coi = coi(nPad + 1:nPad + nTime);
    
        % for each channel
        for cIndex = 1:nCh
            disp(['Current: AC-', num2str(cIndex)]);
            if exist(fullfile(SAVEPATH, ['cwtres_AC-CH', ord(cIndex, :), '.mat']), 'file')
                continue;
            end
            temp = cellfun(@(x) x(cIndex, :), trialsECOG_temp, "UniformOutput", false);
            cwtres = mu.cwt(temp, fs, 20, "mode", "GPU", "outType", "amp");
            cwtres = cwtres(:, :, fIdx, nPad + 1:nPad + nTime);
            cwtres = squeeze(cwtres);
            save(fullfile(SAVEPATH, ['cwtres_AC-CH', ord(cIndex, :), '.mat']), "cwtres", "f", "coi", "t", "fs", "-v7.3");
        end
    
    end
    
    % PFC
    trialsECOG_PFC = cat(1, dataRawPFC.trialsECOG);
    for index = 1:length(nSTDs)
        SAVEPATH = fullfile(SAVEROOTPATH, num2str(nSTDs(index)), 'single', monkey, protocol, dayStr);
        mkdir(SAVEPATH);
    
        trialsECOG_temp = trialsECOG_PFC([trialAll.stdNum] == nSTDs(index));
    
        % tailor and pad
        windowNew = [0, ISI * nSTDs(index)];
        tIdx = find(t0 >= windowNew(1), 1):find(t0 >= windowNew(2), 1);
        t = t0(tIdx);
        trialsECOG_temp = mu.cutdata(trialsECOG_temp, windowP, windowNew);
        nTime = size(trialsECOG_temp{1}, 2);
        nCh = size(trialsECOG_temp{1}, 1);
        nPad = fix((T / 1000 * fs + 1 - nTime) / 2);
        trialsECOG_temp = cellfun(@(x) wextend(2, 'zpd', x, [0, nPad]), trialsECOG_temp, "UniformOutput", false);
        
        % init t, f and coi
        [~, f, coi] = mu.cwt(trialsECOG_temp{1}(1, :), fs, "mode", "CPU");
        fIdx = dsearchn(f, fRange(:));
        fIdx = min(fIdx):max(fIdx);
        f = f(fIdx);
        coi = coi(nPad + 1:nPad + nTime);
    
        % for each channel
        for cIndex = 1:nCh
            disp(['Current: PFC-', num2str(cIndex)]);
            if exist(fullfile(SAVEPATH, ['cwtres_PFC-CH', ord(cIndex, :), '.mat']), 'file')
                continue;
            end
            temp = cellfun(@(x) x(cIndex, :), trialsECOG_temp, "UniformOutput", false);
            cwtres = mu.cwt(temp, fs, 20, "mode", "GPU", "outType", "amp");
            cwtres = cwtres(:, :, fIdx, nPad + 1:nPad + nTime);
            cwtres = squeeze(cwtres);
            save(fullfile(SAVEPATH, ['cwtres_PFC-CH', ord(cIndex, :), '.mat']), "cwtres", "f", "coi", "t", "fs", "-v7.3");
        end
    
    end

end