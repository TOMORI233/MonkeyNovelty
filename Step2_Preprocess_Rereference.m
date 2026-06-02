%% Description
% This script does further preprocessing after trial 
% exclusion, trial classification, and ICA.
% Three steps are included in this procedure: 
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

ccc;

%% Path
MATPATHs = dir("..\MAT Data\pre\single\**\*Data_*.mat");
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);
SAVEPATHs = strrep(MATPATHs, '\pre\', '\pre (re-referenced)\');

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
    end

    % Prediction
    if contains(MATPATHs{mIndex}, 'Prediction Data_')
        % Common average referencing - CAR
        trialsECOG = cellfun(@(x) x - mean(x, 1), trialsECOG, "UniformOutput", false);

        % Orthogonal source derivation
        trialsECOG = cellfun(@(x) cell2mat(mu.rowfun(@(y, z) y - mean(x(z.neighbch, :), 1), x, neighbours, "UniformOutput", false)), trialsECOG, "UniformOutput", false);

        % Normalization - normalized by the temporal standard deviation of the amplitude
        trialsECOG = cellfun(@(x) x ./ std(x, [], 2), trialsECOG, "UniformOutput", false);
    end

    % Save
    mkdir(fileparts(SAVEPATHs{mIndex}));
    save(SAVEPATHs{mIndex}, vars{:});
end