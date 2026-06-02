% ccc;
clear; clc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\**\average\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
% SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));
% SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Passive'));

%% Params
nperm = 1e3;
alphaVal = 0.05;

windowStat = {[0, 500]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 2), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% Roop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHs = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    GRANGERPATHsDEV = GRANGERPATHs(~contains(GRANGERPATHs, '\1\'));
    GRANGERPATHsSTD = replace(GRANGERPATHsDEV, regexpPattern('\\PE\\[^\\]+\\'), '\PE\1\');

    % Roop for each ratio
    for dIndex = 1:length(GRANGERPATHsDEV)
        disp(['Current: ', mu.getlastpath(GRANGERPATHsDEV{dIndex}, 5)]);
        STATPATH = replace(GRANGERPATHsDEV{dIndex}, '\granger result minus base\', '\granger statistics\');
        mkdir(STATPATH);

        DIFFPATH = replace(GRANGERPATHsDEV{dIndex}, '\granger result minus base\', '\granger result diff\');
        mkdir(DIFFPATH);

        % if exist(fullfile(STATPATH, "grangerstat.mat"), "file") && exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
        %     continue;
        % end

        dataDEV = load(fullfile(GRANGERPATHsDEV{dIndex}, "grangerres.mat"));
        dataSTD = load(fullfile(GRANGERPATHsSTD{dIndex}, "grangerres.mat"));
        mu.parsestruct(dataDEV);

        grangerspctrmDEV = dataDEV.grangerspctrm;
        grangerspctrmSTD = dataSTD.grangerspctrm;
        grangerspctrm = grangerspctrmDEV - grangerspctrmSTD;
        run("private\section_granger_categorization.m");

        varNames = fieldnames(dataDEV);

        if ~exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            save(fullfile(DIFFPATH, "grangerres.mat"), varNames{:}, "-v7.3")
        end

        % if exist(fullfile(STATPATH, "grangerstat.mat"), "file")
        %     continue;
        % end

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

        nFreq = length(fIdx);
        nTime = length(tIdx);

        varNames = fieldnames(dataDEV);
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

                data1 = squeeze(grangerspctrmDEV(idx, :, :));
                data2 = squeeze(grangerspctrmSTD(idx, :, :));
                data1 = cellfun(@squeeze, num2cell(data1, [2, 3]), "UniformOutput", false);
                data2 = cellfun(@squeeze, num2cell(data2, [2, 3]), "UniformOutput", false);

                cfg = [];
                cfg.tail = 1; % right
                cfg.clustertail = 1;
                cfg.neighbours = mu_prepareNeighboursArray(1:nCh, eval(['topoSize', topos{dirIndex}]), "orthogonal");
                stat = mu_cbpt(cfg, data1, data2);
                p{dirIndex}(cIndex, :, :) = stat.prob;
            end

        end

        save(fullfile(STATPATH, "grangerstat.mat"), "channelcmb", "grangerspctrmDEV", "grangerspctrmSTD", "dirNames", "alphaVal", "p", "fRanges", "fBands", "tRanges", "edges", "-v7.3");
    end
end