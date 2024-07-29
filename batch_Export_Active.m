ccc;

RAWDATAPATHs = dir("..\MAT Data\raw\**\7-10Freq Active\**\*.mat");

% Date filter
DATESTRs = {'cc20220520', 'cc20220706', 'cc20220801', 'cc20221014', 'cc20221015', ...
            'xx20220711', 'xx20220812', 'xx20220820', 'xx20220822', 'xx20220913'};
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
windowDM   = [-1000,  1000]; % ms
windowBase = [-3500, -2700]; % ms
windowPush = [-1000,  1000]; % ms

tTh = 0.2;
chTh = 20;

%% Exclude trials
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Exclude_", AREAs{mIndex}, ".mat")), "file")
        load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
        trialAll([trialAll.interrupt]) = [];
        trialsECOG = selectEcog(ECOGDataset, trialAll, "trial onset", windowP);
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
        trialAll([trialAll.interrupt]) = [];
        fs = ECOGDataset.fs;
    
        % Exclude bad trials and channels
        badTrialIdxAC = load(fullfile(SAVEPATHs(mIndex), "Exclude_AC.mat")).badTrialIdx;
        badTrialIdxPFC = load(fullfile(SAVEPATHs(mIndex), "Exclude_PFC.mat")).badTrialIdx;
        badTrialIdx = unique([badTrialIdxAC; badTrialIdxPFC]);
        trialAll(badTrialIdx) = [];
    
        % ICA
        trialsECOG = selectEcog(ECOGDataset, trialAll, "trial onset", windowICA);
        channels = 1:size(trialsECOG{1}, 1);
        % preview raw wave and determine bad channels
        plotRawWave(calchMean(trialsECOG), calchStd(trialsECOG), windowICA);
        scaleAxes("y", "cutoffRange", [-50, 50], "uiOpt", "show");
        badChs = validateInput("Input bad channel numbers: ", @(x) validateattributes(x, {'numeric'}, {'positive', 'integer'}));
        close all;
        [comp, ICs] = ICA_Population(trialsECOG, fs, windowICA, channels(~ismember(channels, badChs)));
        save(fullfile(SAVEPATHs(mIndex), strcat("ICA res_", AREAs{mIndex}, ".mat")), "comp", "ICs", "badChs");
    end

end

%% Raw Data
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
    trialAll([trialAll.interrupt]) = [];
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
        trials = trialAll([trialAll.correct]);
        trialsECOG = selectEcog(ECOGDataset, trials, "dev onset", windowPE);

        channels = 1:size(trialsECOG{1}, 1);
        trialsECOG = cellfun(@(x) x(channels(~ismember(channels, badChs)), :), trialsECOG, "UniformOutput", false);
        trialsECOG = reconstructData(trialsECOG, comp, ICs);
        trialsECOG = cellfun(@(x) insertRows(x, channels(ismember(channels, badChs))), trialsECOG, "UniformOutput", false);
        trialsECOG = interpolateBadChs(trialsECOG, badChs);

        [dRatioAll, dRatio] = computeDevRatio(trials);
        save(fullfile(SAVEPATHs(mIndex), strcat("PE Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "dRatio", "dRatioAll", "fs", "ISI", "windowPE");
    end

    % Prediction
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "file")
        trialsECOG = selectEcog(ECOGDataset, trialAll, "trial onset", windowP);

        channels = 1:size(trialsECOG{1}, 1);
        trialsECOG = cellfun(@(x) x(channels(~ismember(channels, badChs)), :), trialsECOG, "UniformOutput", false);
        trialsECOG = reconstructData(trialsECOG, comp, ICs);
        trialsECOG = cellfun(@(x) insertRows(x, channels(ismember(channels, badChs))), trialsECOG, "UniformOutput", false);
        trialsECOG = interpolateBadChs(trialsECOG, badChs);

        save(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "trialAll", "fs", "ISI", "windowP");
    end

    % DM
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("DM Data_", AREAs{mIndex}, ".mat")), "file")
        [dRatioAll, dRatio] = computeDevRatio(trialAll);
        trials = trialAll(ismember(dRatioAll, dRatio(3:4)));
        trialsECOG = selectEcog(ECOGDataset, trials, "dev onset", windowDM);
        trialsECOG_C = trialsECOG([trials.correct]);
        trialsECOG_W = trialsECOG(~[trials.correct]);

        save(fullfile(SAVEPATHs(mIndex), strcat("DM Data_", AREAs{mIndex}, ".mat")), "trialsECOG_C", "trialsECOG_W", "fs", "windowDM");
    end

    % Push
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Push Data_", AREAs{mIndex}, ".mat")), "file")
        [dRatioAll, dRatio] = computeDevRatio(trialAll);
        trials = trialAll([trialAll.correct] & dRatioAll ~= dRatio(1));
        trialsECOG = selectEcog(ECOGDataset, trials, "push onset", windowPush);

        [dRatioAll, dRatio] = computeDevRatio(trials);
        save(fullfile(SAVEPATHs(mIndex), strcat("Push Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "dRatio", "dRatioAll", "fs", "ISI", "windowPush");
    end

end
