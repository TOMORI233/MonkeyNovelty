ccc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\**\single\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Params
nperm = 1e3;
alphaVal = 0.01;

windowStat = {[0, 500]; [200, 400]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 3), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% loop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHs = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    [~, temp] = cellfun(@(x) mu.getlastpath(x, 5), GRANGERPATHs, "UniformOutput", false);
    RATIOs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));
    DATESTRs = unique(cellfun(@(x) x{end}, temp, "UniformOutput", false));

    % Roop for each ratio
    for rIndex = 1:length(RATIOs)
        temp = GRANGERPATHs(contains(GRANGERPATHs, ['\', RATIOs{rIndex}, '\']));
        matres = cellfun(@(x) matfile(fullfile(x, "grangerres.mat")), temp, "UniformOutput", false);
        varNames = fieldnames(matres{1});
        varNames = varNames(2:end);
        varNames = varNames(~matches(varNames, regexpPattern("^grangerspctrm.*$")));
        cellfun(@(x) assignin("caller", x, matres{1}.(x)), varNames);
        data = cellfun(@(x) x.grangerspctrm, matres, "UniformOutput", false);
        data = cellfun(@(x) x(:), data, "UniformOutput", false);
        data = cat(2, data{:});

        [rho, p] = corr(data, "type", "Spearman", "tail", "right");
        
        for i = 1:size(rho, 1)
            rho(i, i) = nan;
        end
        figure;
        mu.subplot(1, 1, 1, "shape", "square-min");
        h = heatmap(rho);
        h.XDisplayLabels = DATESTRs;
        h.YDisplayLabels = DATESTRs;
        title(['Ratio ', RATIOs{rIndex}]);
    end

end
