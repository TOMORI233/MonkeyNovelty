ccc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\**\population\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Params
nperm = 1e3;
alphaVal = 0.01;

windowStat = {[0, 500]; [200, 400]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) getLastDirPath(x, 2), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% Roop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHs = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    GRANGERPATHsDEV = GRANGERPATHs(~contains(GRANGERPATHs, '\1\'));
    GRANGERPATHsSTD = replace(GRANGERPATHsDEV, regexpPattern('\\PE\\[^\\]+\\'), '\PE\1\');

    % Roop for each day
    for dIndex = 1:length(GRANGERPATHsDEV)
        disp(['Current: ', getLastDirPath(GRANGERPATHsDEV{dIndex}, 5)]);
        STATPATH = replace(GRANGERPATHsDEV{dIndex}, '\granger result minus base\', '\granger statistics\');
        mkdir(STATPATH);

        DIFFPATH = replace(GRANGERPATHsDEV{dIndex}, '\granger result minus base\', '\granger result diff\');
        mkdir(DIFFPATH);

        if exist(fullfile(STATPATH, "grangerstat.mat"), "file") && exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            continue;
        end

        dataDEV = load(fullfile(GRANGERPATHsDEV{dIndex}, "grangerres.mat"));
        dataSTD = load(fullfile(GRANGERPATHsSTD{dIndex}, "grangerres.mat"));
        parseStruct(dataDEV);

        grangerspctrmDEV = dataDEV.grangerspctrm;
        grangerspctrmSTD = dataSTD.grangerspctrm;
        grangerspctrm = grangerspctrmDEV - grangerspctrmSTD;
        section_granger_categorization;

        varNames = fieldnames(dataDEV);

        if ~exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            save(fullfile(DIFFPATH, "grangerres.mat"), varNames{:}, "-v7.3")
        end

        if exist(fullfile(STATPATH, "grangerstat.mat"), "file")
            continue;
        end

        tRanges = [tRanges; windowStat];
        tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);

        fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
        fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

        grangerspctrmSTD = cellfun(@(x) mean(grangerspctrmSTD(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmSTD = cat(2, grangerspctrmSTD{:});
        grangerspctrmSTD = cellfun(@(x) mean(grangerspctrmSTD(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmSTD = cat(3, grangerspctrmSTD{:});
        grangerspctrmDEV = cellfun(@(x) mean(grangerspctrmDEV(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmDEV = cat(2, grangerspctrmDEV{:});
        grangerspctrmDEV = cellfun(@(x) mean(grangerspctrmDEV(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmDEV = cat(3, grangerspctrmDEV{:});

        % shuffle at channel level across dev and std
        nChannelcmb = size(grangerspctrmDEV, 1);
        varNames = fieldnames(dataDEV);
        varNames = varNames(contains(varNames, "grangerspctrm_"));
        cellfun(@(x) assignin("caller", ['perm_', x], zeros(size(dataDEV.(x), 1), size(grangerspctrmDEV, 2), size(grangerspctrmDEV, 3), nperm)), varNames);

        grangerspctrm = zeros(size(grangerspctrmDEV));
        tic;
        for index = 1:nperm
            disp(['Permutation: ', num2str(index), '/', num2str(nperm)]);
            shuffleIdx = rand(nChannelcmb, 1) > 0.5;
            grangerspctrm(shuffleIdx, :, :) = grangerspctrmDEV(shuffleIdx, :, :);
            grangerspctrm(~shuffleIdx, :, :) = grangerspctrmSTD(~shuffleIdx, :, :);
            section_granger_categorization;
            cellfun(@(x) evalin("caller", ['perm_', x, '(:, :, :, index) = ', x, ';']), varNames);
        end
        toc;

        grangerspctrm = grangerspctrmDEV;
        section_granger_categorization;
        cnt = cellfun(@(x) evalin("caller", ['perm_', x, ' > ', x, ';']), varNames, "UniformOutput", false);
        p = cellfun(@(x) sum(x, 4) / nperm, cnt, "UniformOutput", false);
        mask = cellfun(@(x) fdr_bh(x, alphaVal, 'pdep', 'no'), p, "UniformOutput", false);
        dirNames = varNames;
        varNames = fieldnames(getVarsFromWorkspace("^perm_.*$"));
        save(fullfile(STATPATH, "grangerstat.mat"), varNames{:}, "dirNames", "alphaVal", "p", "mask", "fRanges", "fBands", "tRanges", "edges", "-v7.3");
    end
end