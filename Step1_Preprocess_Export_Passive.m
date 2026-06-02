ccc;

RAWDATAPATHs = dir("..\MAT Data\raw\**\7-10Freq Passive\**\*.mat");

% Date filter
DATESTRs = {'cc20220520', 'cc20220801', 'cc20221014', 'cc20221015', ...
            'xx20220711', 'xx20220820', 'xx20220822', 'xx20220913'};
RAWDATAPATHs = RAWDATAPATHs(contains({RAWDATAPATHs.name}, DATESTRs));

MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);
SAVEPATHs = arrayfun(@(x) fileparts(strrep(x, '\raw\', '\pre\single\')), RAWDATAPATHs);
arrayfun(@mkdir, SAVEPATHs);

%% Params
windowICA  = [-1000,  1000]; % ms
windowP    = [-3000,  7000]; % ms
windowPE   = [-1000,  1000]; % ms

tTh = 0.2;
chTh = 20;

%% Exclude trials
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Exclude_", AREAs{mIndex}, ".mat")), "file")
        load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
        segTime = arrayfun(@(x) x.soundOnsetSeq(1), trialAll);
        trialsECOG = mu_selectWave(ECOGDataset.data, ECOGDataset.fs, segTime, windowP, 1e6);
        badTrialIdx = excludeTrials(trialsECOG, tTh, chTh, "userDefineOpt", "off");
        trialAll(badTrialIdx) = [];
        save(fullfile(SAVEPATHs(mIndex), strcat("Exclude_", AREAs{mIndex}, ".mat")), "badTrialIdx");
    end

end

%% ICA
for mIndex = 1:length(RAWDATAPATHs)
    close all;
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("ICA res_", AREAs{mIndex}, ".mat")), "file")
        load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
        fs = ECOGDataset.fs;
    
        % Exclude bad trials and channels
        badTrialIdxAC = load(fullfile(SAVEPATHs(mIndex), "Exclude_AC.mat")).badTrialIdx;
        badTrialIdxPFC = load(fullfile(SAVEPATHs(mIndex), "Exclude_PFC.mat")).badTrialIdx;
        badTrialIdx = unique([badTrialIdxAC; badTrialIdxPFC]);
        trialAll(badTrialIdx) = [];
    
        % ICA
        segTime = arrayfun(@(x) x.soundOnsetSeq(1), trials);
        trialsECOG = mu_selectWave(ECOGDataset.data, fs, segTime, windowICA, 1e6);
        [nch, ~] = mu.checkdata(trialsECOG);
        channels = 1:nch;
        % preview raw wave and determine bad channels
        chData = struct("chMean", mu.calchMean(trialsECOG), "chErr", mu.calchStd(trialsECOG));
        mu_plotWaveArray(chData, windowICA, "GridSize", topoSize);
        mu.scaleAxes("y", "cutoffRange", [-50, 50], "uiOpt", "show");
        badChs = validateinput("Input bad channel numbers: ", @(x) validateattributes(x, {'numeric'}, {'positive', 'integer'}));
        close all;
        [comp, ICs] = mu_ica(trialsECOG, windowICA, fs, topoSize, setdiff(channels, badChs));
        save(fullfile(SAVEPATHs(mIndex), strcat("ICA res_", AREAs{mIndex}, ".mat")), "comp", "ICs", "badChs");
    end

end

%% Raw Data
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
    fs = ECOGDataset.fs;
    ISI = mode(roundn([trialAll.ISI], 0));

    % Exclude bad trials and channels
    badTrialIdxAC  = load(fullfile(SAVEPATHs(mIndex), "Exclude_AC.mat" )).badTrialIdx;
    badTrialIdxPFC = load(fullfile(SAVEPATHs(mIndex), "Exclude_PFC.mat")).badTrialIdx;
    badTrialIdx    = unique([badTrialIdxAC; badTrialIdxPFC]);
    trialAll(badTrialIdx) = [];
    
    % ICA
    load(fullfile(SAVEPATHs(mIndex), strcat("ICA res_", AREAs{mIndex}, ".mat")), "comp", "ICs", "badChs");

    % PE
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("PE Data_", AREAs{mIndex}, ".mat")), "file")
        trials = trialAll;
        segTime = arrayfun(@(x) x.soundOnsetSeq(end), trials);
        trialsECOG = mu_selectWave(ECOGDataset.data, fs, segTime, windowPE, 1e6);

        channels = 1:size(trialsECOG{1}, 1);
        trialsECOG = cellfun(@(x) x(channels(~ismember(channels, badChs)), :), trialsECOG, "UniformOutput", false);
        trialsECOG = mu_ica_reconstructData(trialsECOG, comp, ICs);
        trialsECOG = cellfun(@(x) mu.insertrows(x, channels(ismember(channels, badChs))), trialsECOG, "UniformOutput", false);
        trialsECOG = mu_interpolateBadChannels(trialsECOG, badChs);

        [dRatioAll, dRatio] = computeDevRatio(trials);
        save(fullfile(SAVEPATHs(mIndex), strcat("PE Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "dRatio", "dRatioAll", "fs", "ISI", "windowPE");
    end

    % Prediction
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "file")
        segTime = arrayfun(@(x) x.soundOnsetSeq(1), trials);
        trialsECOG = mu_selectWave(ECOGDataset.data, fs, segTime, windowP, 1e6);

        channels = 1:size(trialsECOG{1}, 1);
        trialsECOG = cellfun(@(x) x(channels(~ismember(channels, badChs)), :), trialsECOG, "UniformOutput", false);
        trialsECOG = mu_ica_reconstructData(trialsECOG, comp, ICs);
        trialsECOG = cellfun(@(x) insertRows(x, channels(ismember(channels, badChs))), trialsECOG, "UniformOutput", false);
        trialsECOG = mu_interpolateBadChannels(trialsECOG, badChs);

        save(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "trialAll", "fs", "ISI", "windowP");
    end

end
