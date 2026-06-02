% ccc;
clear; clc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\StartPush\**\single\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 5), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{end - 2}, temp, "UniformOutput", false));

% loop for each monkey
for mIndex = 1:length(MONKEYs)
    disp(['Current: ', MONKEYs{mIndex}]);
    PATHs = SINGLEPATHs(contains(SINGLEPATHs, ['\', MONKEYs{mIndex}, '\']));

    SAVEPATH = strrep(mu.getrootpath(PATHs{1}, 1), '\single\', '\average\');
    
    if exist(fullfile(SAVEPATH, "grangerres.mat"), "file")
        continue;
    end

    data = cellfun(@(x) load(fullfile(x, "grangerres.mat")), PATHs);
    varNames = fieldnames(data);
    idx = matches(varNames, regexpPattern("^grangerspctrm.*$"));
    cellfun(@(x) assignin("base", x, cat(4, data.(x))), varNames(idx));
    cellfun(@(x) evalin("base", [x, '=squeeze(mean(', x, ', 4));']), varNames(idx));
    mu.parsestruct(data(1), varNames{~idx});
    mkdir(SAVEPATH);
    save(fullfile(SAVEPATH, "grangerres.mat"), varNames{:}, "-v7.3");
end
