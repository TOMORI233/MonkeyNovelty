ccc;

%% Path
GRANGERPATHsDEV = dir(fullfile('..\MAT Data\granger result minus base\PE\**\grangerres.mat'));
GRANGERPATHsDEV = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHsDEV, "UniformOutput", false);
GRANGERPATHsDEV(contains(GRANGERPATHsDEV, '\PE\1\')) = [];

GRANGERPATHsSTD = cellfun(@(x) replace(x, regexpPattern('\\PE\\[^\\]+\\'), '\PE\1\'), GRANGERPATHsDEV, "UniformOutput", false);

[~, temp] = cellfun(@(x) mu.getlastpath(x, 3), GRANGERPATHsDEV, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));
Protocols = unique(cellfun(@(x) x{2}, temp, "UniformOutput", false));

%% Params
run("private\plotConfig.m");

%% Plot
% Roop for each day
for sIndex = 1:length(GRANGERPATHsDEV)
    disp(['Current: ', GRANGERPATHsDEV{sIndex}]);

    try
        FIGUREPATH = replace(fileparts(GRANGERPATHsDEV{sIndex}), regexpPattern('\\MAT Data\\granger result minus base\\'), '\Figures\granger compare\');
        mkdir(FIGUREPATH);
    
        dataDEV = load(GRANGERPATHsDEV{sIndex});
        dataSTD = load(GRANGERPATHsSTD{sIndex});
    catch
        continue;
    end

    varNames0 = fieldnames(dataDEV);
    idx = cellfun(@isempty, regexp(varNames0, "^grangerspctrm_(?!target|source).*$"));
    varNames = varNames0(~idx);
    for vIndex = 1:length(varNames)
        assignin("caller", varNames{vIndex}, dataDEV.(varNames{vIndex}) - dataSTD.(varNames{vIndex}));
    end
    mu.parsestruct(dataDEV, varNames0{idx});
    clearvars dataDEV dataSTD

    % Plot
    section_granger_subplot;
end
