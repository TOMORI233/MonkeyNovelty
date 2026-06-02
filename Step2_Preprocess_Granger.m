%% Description
% This script does further preprocessing after trial 
% exclusion, trial classification, and ICA.
% Four steps are included in this procedure: 
%   1. Common average referencing (CAR)
%      CAR re-references data by subtracting the common 
%      average of trial data from channels of the same 
%      array, to reduce signal differences between 
%      arrays due to variations in electrode impedance 
%      and other array-specific differences.
%   2. Orthogonal source derivation
%      Data are re-referenced by subtracting the average 
%      of the signals from all four horizontally and 
%      vertically adjacent electrodes, to mitigate 
%      problems caused by common reference and volume 
%      conduction and improve spatial localization of 
%      signals.
%   3. Normalization
%      Signals are normalized by the temporal standard 
%      deviation of the amplitude to ensure equal 
%      weighting of data from each electrode and trial.
%   4. Subtract by ERP
%      Finally, to remove evoked potentials locked to 
%      trial events, such as stimulus onsets and offsets, 
%      and to isolate internally generated components 
%      that were not phase-locked ("induced oscillations"), 
%      the mean potential across trials (average event-
%      related potential) was subtracted from individual 
%      trials.

ccc;

%% Path
MATPATHs = dir("..\MAT Data\pre\single\**\*Data_*.mat");
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);
SAVEPATHs = strrep(MATPATHs, '\pre\', '\pre (granger)\');

%% Find orthogonal neighbours
neighbours = mu_prepareNeighboursArray(1:64, [8, 8], "orthogonal");

%% Preprocess
for mIndex = 1:length(MATPATHs)
    
    if exist(SAVEPATHs{mIndex}, "file")
        disp([SAVEPATHs{mIndex}, ' already exist. Skip']);
        continue;
    end

    % Load
    res = matfile(MATPATHs{mIndex});
    vars = fieldnames(res);
    vars = vars(2:end);
    load(MATPATHs{mIndex});

    % PE
    if contains(MATPATHs{mIndex}, 'PE Data_') || contains(MATPATHs{mIndex}, 'Push Data_')
        % Common average referencing - CAR
        trialsECOG = cellfun(@(x) x - mean(x, 1), trialsECOG, "UniformOutput", false);

        % Orthogonal source derivation
        trialsECOG = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG, "UniformOutput", false);

        % Normalization - normalized by the temporal standard deviation of the amplitude
        trialsECOG = cellfun(@(x) x ./ std(x, [], 2), trialsECOG, "UniformOutput", false);

        % Subtract by ERP
        chMean = arrayfun(@(x) calchMean(trialsECOG(dRatioAll == x)), dRatio, "UniformOutput", false);
        for tIndex = 1:length(trialsECOG)
            trialsECOG{tIndex} = trialsECOG{tIndex} - chMean{dRatio == dRatioAll(tIndex)};
        end
    end

    % DM
    if contains(MATPATHs{mIndex}, 'DM Data_')

        for dIndex = 1:length(dRatio_selected)
            % Common average referencing - CAR
            trialsECOG_W{dIndex} = cellfun(@(x) x - mean(x, 1), trialsECOG_W{dIndex}, "UniformOutput", false);
            trialsECOG_C{dIndex} = cellfun(@(x) x - mean(x, 1), trialsECOG_C{dIndex}, "UniformOutput", false);
    
            % Orthogonal source derivation
            trialsECOG_W{dIndex} = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG_W{dIndex}, "UniformOutput", false);
            trialsECOG_C{dIndex} = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG_C{dIndex}, "UniformOutput", false);
    
            % Normalization - normalized by the temporal standard deviation of the amplitude
            trialsECOG_W{dIndex} = cellfun(@(x) x ./ std(x, [], 2), trialsECOG_W{dIndex}, "UniformOutput", false);
            trialsECOG_C{dIndex} = cellfun(@(x) x ./ std(x, [], 2), trialsECOG_C{dIndex}, "UniformOutput", false);
    
            % Subtract by ERP
            chMean = calchMean(cat(1, trialsECOG_C{dIndex}, trialsECOG_W{dIndex}));
            trialsECOG_W{dIndex} = cellfun(@(x) x - chMean, trialsECOG_W{dIndex}, "UniformOutput", false);
            trialsECOG_C{dIndex} = cellfun(@(x) x - chMean, trialsECOG_C{dIndex}, "UniformOutput", false);
        end
        
    end

    % Prediction
    if contains(MATPATHs{mIndex}, 'Prediction Data_')
        % Common average referencing - CAR
        trialsECOG = cellfun(@(x) x - mean(x, 1), trialsECOG, "UniformOutput", false);

        % Orthogonal source derivation
        trialsECOG = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG, "UniformOutput", false);

        % Normalization - normalized by the temporal standard deviation of the amplitude
        trialsECOG = cellfun(@(x) x ./ std(x, [], 2), trialsECOG, "UniformOutput", false);

        % Subtract by ERP
        nSTD = unique([trialAll.stdNum])';
        chMean = arrayfun(@(x) calchMean(trialsECOG([trialAll.stdNum] == x)), nSTD, "UniformOutput", false);
        for tIndex = 1:length(trialsECOG)
            trialsECOG{tIndex} = trialsECOG{tIndex} - chMean{nSTD == trialAll(tIndex).stdNum};
        end
    end

    % Save
    mkdir(fileparts(SAVEPATHs{mIndex}));
    save(SAVEPATHs{mIndex}, vars{:});
end