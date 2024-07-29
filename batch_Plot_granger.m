ccc;

%% Path
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\Prediction\**\population\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\PE\**\population\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\Push\**\population\**\*.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\**\StartPush\**\population\**\*.mat");

% SINGLEPATHs = dir("..\MAT Data\granger result diff\**\PE\**\population\**\*.mat");
SINGLEPATHs = dir("..\MAT Data\granger result diff\**\Push\**\population\**\*.mat");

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
