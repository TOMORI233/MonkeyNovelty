ccc;

%% Path
% GRANGERPATHs0 = dir("..\MAT Data\granger result raw\Prediction\**\*.mat");
GRANGERPATHs0 = dir("..\MAT Data\granger result raw\Prediction\**\single\**\*.mat");
SINGLEPATHs = unique({GRANGERPATHs0.folder})';
SAVEPATHs = cellfun(@(x) strrep(x, '\granger result raw\', '\granger result minus base\'), SINGLEPATHs, "UniformOutput", false);
cellfun(@mkdir, SAVEPATHs);
GRANGERPATHs0 = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs0, "UniformOutput", false);

%% Params
load("..\MAT Data\pre (granger)\single\CC\7-10Freq Active\cc20220520\Prediction Data_AC.mat", "trialAll");

% Time
step = 50;
binSize = 100;
ISI = mode(roundn([trialAll.ISI], 0));

% Others
run("private\plotConfig.m");

%% Load & save
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);
    
    % if exist(fullfile(SAVEPATHs{sIndex}, "grangerres.mat"), "file")
    %     continue;
    % end

    GRANGERPATHs = GRANGERPATHs0(contains(GRANGERPATHs0, SINGLEPATHs{sIndex}));
    
    GRANGERPATHsBase = replace(SINGLEPATHs{sIndex}, '\Prediction\' + digitsPattern + '\', '\Baseline\');
    GRANGERPATHsBase = dir(fullfile(GRANGERPATHsBase, "\**\*.mat"));
    GRANGERPATHsBase = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHsBase, "UniformOutput", false);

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

    if contains(SINGLEPATHs{sIndex}, '\CC\', 'IgnoreCase', true)
        monkeyID = 1;
        chs2AvgAC  = CC_chs2AvgAC;
        chs2AvgPFC = CC_chs2AvgPFC;
    elseif contains(SINGLEPATHs{sIndex}, '\XX\', 'IgnoreCase', true)
        monkeyID = 2;
        chs2AvgAC  = XX_chs2AvgAC;
        chs2AvgPFC = XX_chs2AvgPFC;
    end

    [~, temp] = mu.getlastpath(GRANGERPATHs{1}, 5);
    nSTD = str2double(temp{matches(temp, digitsPattern)});
    edges = cell2mat(arrayfun(@(x) x:step:x + ISI - binSize / 2, ISI * ((1:nSTD) - 1), "UniformOutput", false))';
    tRanges = mat2cell([edges - binSize / 2, edges + binSize / 2], ones(length(edges), 1));

    % categorization
    run("private\section_granger_categorization.m");

    % save
    varNames = fieldnames(mu.getVarsFromWorkspace("^grangerspctrm_(?!target|source).*$", "^chs2Avg\W*", "nCh\W*"));
    save(fullfile(SAVEPATHs{sIndex}, "grangerres.mat"), "monkeyID", "f", "t", "coi", "edges", "tRanges", "ISI", varNames{:}, "-v7.3");
end
