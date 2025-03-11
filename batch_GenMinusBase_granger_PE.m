ccc;

%% Path
% SINGLEPATHs = dir("..\MAT Data\granger result raw\PE\**\population\**\*Active\**\*.mat");
SINGLEPATHs = dir("..\MAT Data\granger result raw\PE\**\single\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs(contains(SINGLEPATHs, '\dev\')) = [];
SAVEPATHs = cellfun(@(x) strrep(x, '\granger result raw\', '\granger result minus base\'), SINGLEPATHs, "UniformOutput", false);
cellfun(@mkdir, SAVEPATHs);

%% Params
% Time
step = 50;
binSize = 100;
edges = (50:step:750)';
tRanges = mat2cell([edges - binSize / 2, edges + binSize / 2], ones(length(edges), 1));

% Others
run("private\plotConfig.m");

%% Load & save
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);

    if exist(fullfile(SAVEPATHs{sIndex}, "grangerres.mat"), "file")
        continue;
    end
    
    GRANGERPATHs = dir(fullfile(SINGLEPATHs{sIndex}, "*.mat"));
    GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
    GRANGERPATHsBase = replace(GRANGERPATHs, regexpPattern('\\PE\\[^\\]+\\'), '\Baseline\');

    data = cellfun(@(x) load(x).res, GRANGERPATHs);
    f = data(1).freq;
    t = data(1).time;
    coi = data(1).coi;
    grangerspctrm = cat(1, data.grangerspctrm);
    channelcmb = cat(1, data.channelcmb);

    % subtraction by baseline
    data = cellfun(@(x) load(x).res, GRANGERPATHsBase);
    idx = unique(dsearchn(f, data(1).freq));
    f = f(idx);
    grangerspctrm = grangerspctrm(:, idx, :);

    grangerspctrmBase = cat(1, data.grangerspctrm);
    idx = unique(dsearchn(data(1).freq, f));
    grangerspctrmBase = grangerspctrmBase(:, idx, :);

    % grangerspctrm = grangerspctrm - max(grangerspctrmBase, [], 3);
    grangerspctrm = grangerspctrm - mean(grangerspctrmBase, 3);

    if contains(SINGLEPATHs{sIndex}, '\CC\')
        monkeyID = 1;
        chs2AvgAC  = CC_chs2AvgAC;
        chs2AvgPFC = CC_chs2AvgPFC;
    elseif contains(SINGLEPATHs{sIndex}, '\XX\')
        chs2AvgAC  = XX_chs2AvgAC;
        chs2AvgPFC = XX_chs2AvgPFC;
        monkeyID = 2;
    end

    % categorization
    section_granger_categorization;

    % save
    varNames = fieldnames(getVarsFromWorkspace("^grangerspctrm_(?!target|source).*$", "^chs2Avg\W*", "nCh\W*"));
    save(fullfile(SAVEPATHs{sIndex}, "grangerres.mat"), "channelcmb", "grangerspctrm", "monkeyID", "f", "t", "coi", "edges", "tRanges", varNames{:}, "-v7.3");
end
