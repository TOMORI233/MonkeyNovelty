% ccc;
clear; clc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\DM\**\average\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Params
nperm = 1e3;
alphaVal = 0.01;

windowStat = {[0, 500]; [200, 400]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 2), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% Roop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHs = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    GRANGERPATHsC = GRANGERPATHs(contains(GRANGERPATHs, '\correct\'));
    GRANGERPATHsW = GRANGERPATHs(contains(GRANGERPATHs, '\wrong\'));

    for rIndex = 1:length(GRANGERPATHsC)
        disp(['Current: ', mu.getlastpath(GRANGERPATHsC{rIndex}, 5)]);
        STATPATH = replace(GRANGERPATHsC{rIndex}, '\granger result minus base\', '\granger statistics\');
        STATPATH = replace(STATPATH, '\correct\', '\');
        mkdir(STATPATH);

        DIFFPATH = replace(STATPATH, '\granger statistics\', '\granger result diff\');
        mkdir(DIFFPATH);

        if exist(fullfile(STATPATH, "grangerstat.mat"), "file") && exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            continue;
        end

        dataC = load(fullfile(GRANGERPATHsC{rIndex}, "grangerres.mat"));
        dataW = load(fullfile(GRANGERPATHsW{rIndex}, "grangerres.mat"));
        mu.parsestruct(dataC);

        grangerspctrmC = dataC.grangerspctrm;
        grangerspctrmW = dataW.grangerspctrm;
        grangerspctrm = grangerspctrmC - grangerspctrmW;
        section_granger_categorization;

        varNames = fieldnames(dataC);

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

        grangerspctrmW = cellfun(@(x) mean(grangerspctrmW(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmW = cat(2, grangerspctrmW{:});
        grangerspctrmW = cellfun(@(x) mean(grangerspctrmW(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmW = cat(3, grangerspctrmW{:});
        grangerspctrmC = cellfun(@(x) mean(grangerspctrmC(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmC = cat(2, grangerspctrmC{:});
        grangerspctrmC = cellfun(@(x) mean(grangerspctrmC(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmC = cat(3, grangerspctrmC{:});

        nFreq = length(fIdx);
        nTime = length(tIdx);

        varNames = fieldnames(dataC);
        dirNames = varNames(matches(varNames, regexpPattern("^grangerspctrm_.*$")));
        dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
        dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);
        topos = cellfun(@(x) x(strfind(x, 'topo') + 4:end), dirNames, "UniformOutput", false);
        toposOther = topos([2, 1, 4, 3]);
        source = [true, false, false, true];

        %%
        p = cell(length(dirs), 1);

        % loop for each direction
        for dirIndex = 1:length(dirs)
            currentTopo = topos{dirIndex};
            currentTopoOther = toposOther{dirIndex};
            chsOther = eval(['chs2Avg', currentTopoOther]);
            nCh = eval(['nCh', currentTopo]);
            p{dirIndex} = nan(nCh, nFreq, nTime);

            % loop for each topo channel
            for cIndex = 1:nCh
                currentChannel = [currentTopo, '-', num2str(cIndex)];

                % topo as source
                if source(dirIndex)
                    idx = find(strcmp(channelcmb(:, 1), currentChannel));
                else % topo as target
                    idx = find(strcmp(channelcmb(:, 2), currentChannel));
                end

                idx = idx(chsOther);

                data1 = squeeze(grangerspctrmC(idx, :, :));
                data2 = squeeze(grangerspctrmW(idx, :, :));
                data1 = cellfun(@squeeze, num2cell(data1, [2, 3]), "UniformOutput", false);
                data2 = cellfun(@squeeze, num2cell(data2, [2, 3]), "UniformOutput", false);

                stat = mu_cbpt([], data1, data2);
                p{dirIndex}(cIndex, :, :) = stat.prob;
            end

        end

        save(fullfile(STATPATH, "grangerstat.mat"), "channelcmb", "grangerspctrmC", "grangerspctrmW", "dirNames", "alphaVal", "p", "fRanges", "fBands", "tRanges", "edges", "-v7.3");
    end
end