% ccc;
clear; clc;

SINGLEPATHs = dir("..\MAT Data\granger result minus base\Push\**\average\**\*.mat");
SINGLEPATHs = unique({SINGLEPATHs.folder})';
SINGLEPATHs = SINGLEPATHs(contains(SINGLEPATHs, 'Active'));

%% Params
nperm = 1e3;
alphaVal = 0.01;

windowStat = {[-500, 0]};

run("private\plotConfig.m");

%% Collect data
[~, temp] = cellfun(@(x) mu.getlastpath(x, 2), SINGLEPATHs, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));

% Roop for each monkey
for mIndex = 1:length(MONKEYs)
    GRANGERPATHs = SINGLEPATHs(contains(SINGLEPATHs, MONKEYs{mIndex}));
    GRANGERPATHsStart = replace(GRANGERPATHs, regexpPattern('\\Push\\[^\\]+\\'), '\StartPush\');

    % Roop for each ratio
    for dIndex = 1:length(GRANGERPATHs)
        disp(['Current: ', mu.getlastpath(GRANGERPATHs{dIndex}, 5)]);
        STATPATH = replace(GRANGERPATHs{dIndex}, '\granger result minus base\', '\granger statistics\');
        mkdir(STATPATH);

        DIFFPATH = replace(GRANGERPATHs{dIndex}, '\granger result minus base\', '\granger result diff\');
        mkdir(DIFFPATH);

        if exist(fullfile(STATPATH, "grangerstat.mat"), "file") && exist(fullfile(DIFFPATH, "grangerres.mat"), "file")
            continue;
        end

        dataPush = load(fullfile(GRANGERPATHs{dIndex}, "grangerres.mat"));
        dataStart = load(fullfile(GRANGERPATHsStart{dIndex}, "grangerres.mat"));
        mu.parsestruct(dataPush);

        grangerspctrmPush = dataPush.grangerspctrm;
        grangerspctrmStart = dataStart.grangerspctrm;
        grangerspctrm = grangerspctrmPush - grangerspctrmStart;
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

        grangerspctrmStart = cellfun(@(x) mean(grangerspctrmStart(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmStart = cat(2, grangerspctrmStart{:});
        grangerspctrmStart = cellfun(@(x) mean(grangerspctrmStart(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmStart = cat(3, grangerspctrmStart{:});
        grangerspctrmPush = cellfun(@(x) mean(grangerspctrmPush(:, x, :), 2), fIdx, "UniformOutput", false);
        grangerspctrmPush = cat(2, grangerspctrmPush{:});
        grangerspctrmPush = cellfun(@(x) mean(grangerspctrmPush(:, :, x), 3), tIdx, "UniformOutput", false);
        grangerspctrmPush = cat(3, grangerspctrmPush{:});

        nFreq = length(fIdx);
        % nFreq = length(f);
        nTime = length(tIdx);

        varNames = fieldnames(dataPush);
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

                data1 = squeeze(grangerspctrmPush(idx, :, :));
                data2 = squeeze(grangerspctrmStart(idx, :, :));
                data1 = cellfun(@squeeze, num2cell(data1, [2, 3]), "UniformOutput", false);
                data2 = cellfun(@squeeze, num2cell(data2, [2, 3]), "UniformOutput", false);

                stat = mu_cbpt([], data1, data2);
                p{dirIndex}(cIndex, :, :) = stat.prob;
            end

        end

        save(fullfile(STATPATH, "grangerstat.mat"), "channelcmb", "grangerspctrmPush", "grangerspctrmStart", "dirNames", "alphaVal", "p", "fRanges", "fBands", "tRanges", "edges", "-v7.3");
    end
end