ccc;

%% Path
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\Prediction\**\average\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\PE\**\average\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\Push\**\average\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\DM\**\average\**\*.mat");

% SINGLEPATHs = dir("..\MAT Data\granger result diff\**\PE\**\average\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result diff\**\Push\**\average\**\*.mat");
SINGLEPATHs = dir("..\MAT Data\granger result diff\**\DM\**\average\**\*.mat");

% SINGLEPATHs = dir("..\MAT Data\granger result diff\**\Push\**\combine\**\*.mat");

SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

% FIGUREPATHs = strrep(fileparts(SINGLEPATHs), '\MAT Data\granger result minus base\', '\Figures\granger\');
FIGUREPATHs = strrep(fileparts(SINGLEPATHs), '\MAT Data\granger result diff\', '\Figures\granger diff\');

cellfun(@mkdir, FIGUREPATHs);

%% Params
run("private\plotConfig.m");

%% Roop for daily result
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);

    load(SINGLEPATHs{sIndex});
    FIGUREPATH = FIGUREPATHs{sIndex};

    % plot
    section_granger_subplot;
end
