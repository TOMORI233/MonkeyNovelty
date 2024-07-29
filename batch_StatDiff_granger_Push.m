ccc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\Push\**\population\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Params
nperm = 1e3;
alphaVal = 0.01;

windowStat = {[-500, 0]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) getLastDirPath(x, 2), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% Roop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHsPush = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    GRANGERPATHsStartPush = replace(GRANGERPATHsPush, regexpPattern('\\Push\\[^\\]+\\'), '\StartPush\');

    % Roop for each day
    for dIndex = 1:length(GRANGERPATHsPush)
        disp(['Current: ', getLastDirPath(GRANGERPATHsPush{dIndex}, 5)]);
        STATPATH = replace(GRANGERPATHsPush{dIndex}, '\granger result minus base\', '\granger statistics\');
        mkdir(STATPATH);

        DIFFPATH = replace(GRANGERPATHsPush{dIndex}, '\granger result minus base\', '\granger result diff\');
        mkdir(DIFFPATH);

        if exist(fullfile(STATPATH, "grangerstat.mat"), "file") && exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            continue;
        end

        dataPush = load(fullfile(GRANGERPATHsPush{dIndex}, "grangerres.mat"));
        dataStartPush = load(fullfile(GRANGERPATHsStartPush{dIndex}, "grangerres.mat"));
        parseStruct(dataPush);

        % sync f
        idx = unique(dsearchn(f, dataStartPush(1).f));
        f = f(idx);
        dataPush.grangerspctrm = dataPush.grangerspctrm(:, idx, :);
        idx = unique(dsearchn(dataStartPush(1).f, f));
        dataStartPush.grangerspctrm = dataStartPush.grangerspctrm(:, idx, :);

        % sync t
        % dataStartPush.t = dataStartPush.t + 2000; % ms

        grangerspctrmPush = dataPush.grangerspctrm;
        grangerspctrmStartPush = dataStartPush.grangerspctrm;
        grangerspctrm = grangerspctrmPush - grangerspctrmStartPush;
        section_granger_categorization;

        varNames = fieldnames(dataPush);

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

        grangerspctrmStartPush = cellfun(@(x) mean(grangerspctrmStartPush(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmStartPush = cat(2, grangerspctrmStartPush{:});
        grangerspctrmStartPush = cellfun(@(x) mean(grangerspctrmStartPush(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmStartPush = cat(3, grangerspctrmStartPush{:});
        grangerspctrmPush = cellfun(@(x) mean(grangerspctrmPush(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmPush = cat(2, grangerspctrmPush{:});
        grangerspctrmPush = cellfun(@(x) mean(grangerspctrmPush(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmPush = cat(3, grangerspctrmPush{:});

        % shuffle at channel level across dev and std
        nChannelcmb = size(grangerspctrmPush, 1);
        varNames = fieldnames(dataPush);
        varNames = varNames(contains(varNames, "grangerspctrm_"));
        cellfun(@(x) assignin("caller", ['perm_', x], zeros(size(dataPush.(x), 1), size(grangerspctrmPush, 2), size(grangerspctrmPush, 3), nperm)), varNames);

        grangerspctrm = zeros(size(grangerspctrmPush));
        tic;
        for index = 1:nperm
            disp(['Permutation: ', num2str(index), '/', num2str(nperm)]);
            shuffleIdx = rand(nChannelcmb, 1) > 0.5;
            grangerspctrm(shuffleIdx, :, :) = grangerspctrmPush(shuffleIdx, :, :);
            grangerspctrm(~shuffleIdx, :, :) = grangerspctrmStartPush(~shuffleIdx, :, :);
            section_granger_categorization;
            cellfun(@(x) evalin("caller", ['perm_', x, '(:, :, :, index) = ', x, ';']), varNames);
        end
        toc;

        grangerspctrm = grangerspctrmPush;
        section_granger_categorization;
        cnt = cellfun(@(x) evalin("caller", ['perm_', x, ' > ', x, ';']), varNames, "UniformOutput", false);
        p = cellfun(@(x) sum(x, 4) / nperm, cnt, "UniformOutput", false);
        mask = cellfun(@(x) fdr_bh(x, alphaVal, 'pdep', 'no'), p, "UniformOutput", false);
        dirNames = varNames;
        varNames = fieldnames(getVarsFromWorkspace("^perm_.*$"));
        save(fullfile(STATPATH, "grangerstat.mat"), varNames{:}, "dirNames", "alphaVal", "p", "mask", "fRanges", "fBands", "tRanges", "edges", "-v7.3");
    end
end