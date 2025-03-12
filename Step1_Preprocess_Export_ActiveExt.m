ccc;

RAWDATAPATHs = dir("..\MAT Data\raw\**\7-10Freq Active\**\*.mat");

% Date filter
% other ISI
DATESTRs = {'cc20220908', 'cc20221019', ... % 700, 400
            'xx20221017', 'xx20221018'}; % 400, 400

RAWDATAPATHs = RAWDATAPATHs(contains({RAWDATAPATHs.name}, DATESTRs));

MATNAMEs = {RAWDATAPATHs.name}';
AREAs = cellfun(@(x) x(strfind(x, '_') + 1:end - 4), MATNAMEs, "UniformOutput", false);
RAWDATAPATHs = arrayfun(@(x) string(fullfile(x.folder, x.name)), RAWDATAPATHs);
SAVEPATHs = arrayfun(@(x) fileparts(strrep(x, '\raw\', '\pre (re-referenced ext)\single\')), RAWDATAPATHs);
arrayfun(@mkdir, SAVEPATHs);
SAVEPATHsGRANGER = arrayfun(@(x) fileparts(strrep(x, '\raw\', '\pre (granger ext)\single\')), RAWDATAPATHs);
arrayfun(@mkdir, SAVEPATHsGRANGER);
FIGUREPATH = getAbsPath("..\Figures\behavior\");

%% Params
windowICA  = [-1000,  1000]; % ms
windowP    = [-3000,  7000]; % ms
windowPE   = [-1000,  1000]; % ms
windowDM   = [-1000,  1000]; % ms
windowBase = [-3500, -2700]; % ms
windowPush = [-1000,  1000]; % ms

tTh = 0.2;
chTh = 20;

%% Find orthogonal neighbours
neighbours = mPrepareNeighbours(1:64, [8, 8], "orthogonal");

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
        mSubplot(2, 2, 1);
        plot(1:length(dRatio), ratio, "r.-", "LineWidth", 2, "MarkerSize", 15);
        xticks(1:length(dRatio));
        xticklabels(num2str(dRatio'));
        xlabel("Frequency DEV/STD");
        ylabel("Ratio of deviant frequency detection");
        for dIndex = 2:length(dRatio)
            mSubplot(length(dRatio) - 1, 2, 2 * (dIndex - 1), "margin_bottom", 0.3);
            rasterData.X = num2cell(RT{dIndex - 1});
            mRaster(rasterData, 50);
            xlim([0, 600]);
            xlabel("RT (ms)");
            yticklabels('');
            addLines2Axes(gca, struct("X", mean(RT{dIndex - 1}), ...
                          "color", "r", "style", "-", "width", 2));
            title([num2str(dRatio(dIndex - 1)), ' | mean RT ', num2str(mean(RT{dIndex - 1})), ' ms']);
        end
        mPrint(gcf, fullfile(FIGUREPATH, [getLastDirPath(RAWDATAPATHs(mIndex), 1), '.jpg']), "-djpeg", "-r300");
        save(fullfile(SAVEPATHs(mIndex), "Behavior.mat"), "trialAll", "dRatio", "dRatioAll", "RT", "ratio");
    end

end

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

    % Prediction
    if ~exist(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "file")
        trialsECOG = selectEcog(ECOGDataset, trialAll, "trial onset", windowP);

        channels = 1:size(trialsECOG{1}, 1);
        trialsECOG = cellfun(@(x) x(channels(~ismember(channels, badChs)), :), trialsECOG, "UniformOutput", false);
        trialsECOG = reconstructData(trialsECOG, comp, ICs);
        trialsECOG = cellfun(@(x) insertRows(x, channels(ismember(channels, badChs))), trialsECOG, "UniformOutput", false);
        trialsECOG = interpolateBadChs(trialsECOG, badChs);

        % Common average referencing - CAR
        trialsECOG = cellfun(@(x) x - mean(x, 1), trialsECOG, "UniformOutput", false);

        % Orthogonal source derivation
        trialsECOG = cellfun(@(x) cell2mat(rowFcn(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG, "UniformOutput", false);

        % Normalization - normalized by the temporal standard deviation of the amplitude
        trialsECOG = cellfun(@(x) x ./ std(x, [], 2), trialsECOG, "UniformOutput", false);

        save(fullfile(SAVEPATHs(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "trialAll", "fs", "ISI", "windowP");

        % Subtract by ERP
        nSTD = unique([trialAll.stdNum])';
        chMean = arrayfun(@(x) calchMean(trialsECOG([trialAll.stdNum] == x)), nSTD, "UniformOutput", false);
        for tIndex = 1:length(trialsECOG)
            trialsECOG{tIndex} = trialsECOG{tIndex} - chMean{nSTD == trialAll(tIndex).stdNum};
        end

        save(fullfile(SAVEPATHsGRANGER(mIndex), strcat("Prediction Data_", AREAs{mIndex}, ".mat")), "trialsECOG", "trialAll", "fs", "ISI", "windowP");
    end

end
