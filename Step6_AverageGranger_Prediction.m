% ccc;
clear; clc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\**\single\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
% SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Passive'));

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 5), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{end - 2}, temp, "UniformOutput", false));

% loop for each monkey
for mIndex = 1:length(MONKEYs)
    PATHs = SINGLEPATHs(contains(SINGLEPATHs, ['\', MONKEYs{mIndex}, '\']));

    [~, temp] = cellfun(@(x) mu.getlastpath(x, 5), PATHs, "UniformOutput", false);
    nSTDs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

    % loop for each ratio
    for nIndex = 1:length(nSTDs)
        disp(['Current: ', MONKEYs{mIndex}, '\', nSTDs{nIndex}]);
        PATHsTemp = PATHs(contains(PATHs, ['\', nSTDs{nIndex}, '\']));
        SAVEPATH = strrep(mu.getrootpath(PATHsTemp{1}, 1), '\single\', '\average\');
        
        if exist(fullfile(SAVEPATH, "grangerres.mat"), "file")
            continue;
        end

        data = cellfun(@(x) load(fullfile(x, "grangerres.mat")), PATHsTemp);
        varNames = fieldnames(data);
        idx = matches(varNames, regexpPattern("^grangerspctrm.*$"));
        cellfun(@(x) assignin("base", x, cat(4, data.(x))), varNames(idx));
        cellfun(@(x) evalin("base", [x, '=squeeze(mean(', x, ', 4));']), varNames(idx));
        mu.parsestruct(data(1), varNames{~idx});
        mkdir(SAVEPATH);
        save(fullfile(SAVEPATH, "grangerres.mat"), varNames{:}, "-v7.3");
    end
    
end
