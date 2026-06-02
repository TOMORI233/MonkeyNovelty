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
FIGUREPATH = mu.getabspath("..\Figures\behavior\");

%% Params
windowICA  = [-1000,  1000]; % ms
windowP    = [-3000,  7000]; % ms
windowPE   = [-1000,  1000]; % ms
windowDM   = [-1000,  1000]; % ms
windowPush = [-1000,  1000]; % ms

topoSize = [8, 8];

tTh = 0.2;
chTh = 20;

%% Find orthogonal neighbours
neighbours = mu_prepareNeighboursArray(1:64, [8, 8], "orthogonal");

%% Behavior
for mIndex = 1:length(RAWDATAPATHs)
    close all;
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    if ~exist(fullfile(SAVEPATHs(mIndex), "Behavior.mat"), "file")
        load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
        trialAll([trialAll.interrupt]) = [];

        [dRatioAll, dRatio] = computeDevRatio(trialAll);
        ratio = zeros(length(dRatio), 1);
        RT = cell(length(dRatio) - 1, 1);
        for dIndex = 1:length(dRatio)
            idx = dRatioAll == dRatio(dIndex);
            ratio(dIndex) = sum([trialAll(idx).correct]) / sum(idx);

            if dIndex > 1
                idx = [trialAll.correct] & idx;
                RT{dIndex - 1} = [trialAll(idx).firstPush]' - [trialAll(idx).devOnset]';
            end

        end
        ratio(1) = 1 - ratio(1);

        figure;
        mu.subplot(2, 2, 1);
        plot(1:length(dRatio), ratio, "r.-", "LineWidth", 2, "MarkerSize", 15);
        xticks(1:length(dRatio));
        xticklabels(num2str(dRatio'));
        xlabel("Frequency DEV/STD");
        ylabel("Ratio of deviant frequency detection");
        for dIndex = 2:length(dRatio)
            mu.subplot(length(dRatio) - 1, 2, 2 * (dIndex - 1), "margin_bottom", 0.3);
            rasterData.X = num2cell(RT{dIndex - 1});
            mu.rasterplot(rasterData, 50);
            xlim([0, 600]);
            xlabel("RT (ms)");
            yticklabels('');
            mu.addLines(gca, struct("X", mean(RT{dIndex - 1}), ...
                        "color", "r", "style", "-", "width", 2));
            title([num2str(dRatio(dIndex - 1)), ' | mean RT ', num2str(mean(RT{dIndex - 1})), ' ms']);
        end
        print(gcf, fullfile(FIGUREPATH, [mu.getlastpath(RAWDATAPATHs(mIndex), 1), '.jpg']), "-djpeg", "-r300");
        save(fullfile(SAVEPATHs(mIndex), "Behavior.mat"), "trialAll", "dRatio", "dRatioAll", "RT", "ratio");
    end

end

%% Exclude trials
for mIndex = 1:length(RAWDATAPATHs)
    disp(['Current: ', char(RAWDATAPATHs(mIndex))]);

    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Exclude_", AREAs{mIndex}, ".mat")), "file")
        load(RAWDATAPATHs(mIndex), "ECOGDataset", "trialAll");
        trialAll([trialAll.interrupt]) = [];
        segTime = arrayfun(@(x) x.soundOnsetSeq(1), trialAll);
        trialsECOG = mu_selectWave(ECOGDataset.data, ECOGDataset.fs, segTime, windowP, 1e6);
        badTrialIdx = mu_excludeTrials(trialsECOG, tTh, chTh, "userDefineOpt", "off");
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
        segTime = arrayfun(@(x) x.soundOnsetSeq(1), trialAll);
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

    % DM
    % if ~exist(fullfile(SAVEPATHs(mIndex), strcat("DM Data_", AREAs{mIndex}, ".mat")), "file")
    %     [dRatioAll, dRatio] = computeDevRatio(trialAll);
    % 
    %     load(fullfile(SAVEPATHs(mIndex), "Behavior.mat"), "trialAll", "dRatio", "dRatioAll", "RT", "ratio");
    % 
    %     % find two groups nearest to 0.5 push rate
    %     idx1 = dsearchn(ratio, 0.5);
    %     ratio(idx1) = 0;
    %     idx2 = dsearchn(ratio, 0.5);
    %     idx = [idx1, idx2];
    %     idx(idx == 1 | idx == length(ratio)) = [];
    % 
    %     [~, temp] = sort(ratio(idx), "ascend");
    %     idx = idx(temp);
    % 
    %     if length(idx) == 2
    %         trialsECOG_C{1, 1} = selectEcog(ECOGDataset, trialAll(dRatioAll == dRatio(idx(1)) & [trialAll.correct]), "dev onset", windowDM);
    %         trialsECOG_W{1, 1} = selectEcog(ECOGDataset, trialAll(dRatioAll == dRatio(idx(1)) & ~[trialAll.correct]), "dev onset", windowDM);
    %         trialsECOG_C{2, 1} = selectEcog(ECOGDataset, trialAll(dRatioAll == dRatio(idx(2)) & [trialAll.correct]), "dev onset", windowDM);
    %         trialsECOG_W{2, 1} = selectEcog(ECOGDataset, trialAll(dRatioAll == dRatio(idx(2)) & ~[trialAll.correct]), "dev onset", windowDM);
    % 
    %         dRatio_selected = dRatio(idx);
    %         save(fullfile(SAVEPATHs(mIndex), strcat("DM Data_", AREAs{mIndex}, ".mat")), "trialsECOG_C", "trialsECOG_W", "fs", "windowDM", "dRatio_selected");
    %     else
    %         disp('Excluded from decision analysis for less than 2 groups');
    %     end
    % 
    % end

    % DM zscore
    % if ~exist(fullfile(SAVEPATHs(mIndex), strcat("DM zscore Data_", AREAs{mIndex}, ".mat")), "file")
    %     [dRatioAll, dRatio] = computeDevRatio(trialAll);
    % 
    %     load(fullfile(SAVEPATHs(mIndex), "Behavior.mat"), "trialAll", "dRatio", "dRatioAll", "RT", "ratio");
    % 
    %     % find two groups nearest to 0.5 push rate
    %     idx1 = dsearchn(ratio, 0.5);
    %     ratio(idx1) = 0;
    %     idx2 = dsearchn(ratio, 0.5);
    %     idx = [idx1, idx2];
    %     idx(idx == 1 | idx == length(ratio)) = [];
    % 
    %     trialsECOG_C = [];
    %     trialsECOG_W = [];
    %     for dIndex = idx
    %         trials = trialAll(dRatioAll == dRatio(dIndex));
    %         trialsECOG = selectEcog(ECOGDataset, trials, "dev onset", windowDM);
    % 
    %         % Common average referencing - CAR
    %         trialsECOG = cellfun(@(x) x - mean(x, 1), trialsECOG, "UniformOutput", false);
    % 
    %         % Orthogonal source derivation
    %         trialsECOG = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG, "UniformOutput", false);
    % 
    %         % zscore at trial level for each channel
    %         trialsECOG = changeCellRowNum(cellfun(@zscore, changeCellRowNum(trialsECOG), "UniformOutput", false));
    % 
    %         % Classification
    %         trialsECOG_W = [trialsECOG_W; trialsECOG(~[trials.correct])];
    %         trialsECOG_C = [trialsECOG_C; trialsECOG([trials.correct])];
    %     end
    % 
    %     % chData(1).chMean = calchMean(trialsECOG_C);
    %     % chData(1).chErr = calchErr(trialsECOG_C);
    %     % chData(1).color = "r";
    %     % chData(1).legend = "Correct";
    %     % chData(2).chMean = calchMean(trialsECOG_W);
    %     % chData(2).chErr = calchErr(trialsECOG_W);
    %     % chData(2).color = "k";
    %     % chData(2).legend = "Incorrect";
    %     % plotRawWaveMulti(chData, windowDM);
    %     % scaleAxes("x", [0, 800]);
    %     % scaleAxes("y", "on", "symOpt", "max");
    % 
    %     dRatio_selected = dRatio(idx);
    %     save(fullfile(SAVEPATHs(mIndex), strcat("DM zscore Data_", AREAs{mIndex}, ".mat")), "trialsECOG_C", "trialsECOG_W", "fs", "windowDM", "dRatio_selected");
    % end
    % 
    % % Push
    % if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Push Data_", AREAs{mIndex}, ".mat")), "file")
    %     [dRatioAll, dRatio] = computeDevRatio(trialAll);
    %     trials = trialAll([trialAll.correct] & dRatioAll ~= dRatio(1));
    %     trialsECOG = selectEcog(ECOGDataset, trials, "push onset", windowPush);
    % 
    %     [dRatioAll, dRatio] = computeDevRatio(trials);
    %     save(fullfile(SAVEPATHs(mIndex), strcat("Push Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "dRatio", "dRatioAll", "fs", "ISI", "windowPush");
    % end

end
