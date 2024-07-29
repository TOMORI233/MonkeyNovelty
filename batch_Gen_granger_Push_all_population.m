ccc;

AREAs = {'AC', 'PFC'};
temp = dir("..\MAT Data\cwt result\Push\**\cwtres_*.mat");
ROOTPATHs = unique(cellfun(@(x) getRootDirPath(x, 1), unique({temp.folder}'), "UniformOutput", false));
RAWDATAPATHs = cellfun(@(x) strrep(x, '\cwt result\Push\', '\pre\'), ROOTPATHs, "UniformOutput", false);

%% Params
ncmb = 64;

%% granger causality computation
for rIndex = 1:length(ROOTPATHs)
    disp(['Current: ', getLastDirPath(ROOTPATHs{rIndex}, 2)]);
    DAYPATHs = dir(ROOTPATHs{rIndex});
    DAYPATHs = arrayfun(@(x) fullfile(x.folder, x.name), DAYPATHs(3:end), "UniformOutput", false);

    CWTPATHs1 = cellfun(@(x) dir(fullfile(x, ['cwtres_', AREAs{1}, '*.mat'])), DAYPATHs, "UniformOutput", false);
    CWTPATHs1 = cellfun(@(x) arrayfun(@(y) fullfile(y.folder, y.name), x, "UniformOutput", false), CWTPATHs1, "UniformOutput", false);

    CWTPATHs2 = cellfun(@(x) dir(fullfile(x, ['cwtres_', AREAs{2}, '*.mat'])), DAYPATHs, "UniformOutput", false);
    CWTPATHs2 = cellfun(@(x) arrayfun(@(y) fullfile(y.folder, y.name), x, "UniformOutput", false), CWTPATHs2, "UniformOutput", false);

    nCh1 = length(CWTPATHs1{1});
    nCh2 = length(CWTPATHs2{1});
    ord1 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh1)'));
    ord2 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh2)'));

    % load
    load(CWTPATHs1{1}{1}, "f", "coi", "t");
    temp = dir(fullfile(RAWDATAPATHs{rIndex}, ['**\Push Data_', AREAs{1}, '.mat']));
    temp = arrayfun(@(x) fullfile(x.folder, x.name), temp, "UniformOutput", false);
    temp = cellfun(@(x) load(x, "dRatio", "dRatioAll", "fs"), temp);
    dRatio = temp(1).dRatio;
    fs = temp(1).fs;
    dRatioAll = cat(2, temp.dRatioAll);

    % check
    cmbIdx = arrayfun(@(x) [ncmb * (x - 1) + 1, ncmb * x], 1:ceil(nCh2 / ncmb), "UniformOutput", false);
    cmbIdx{end}(cmbIdx{end} > nCh2) = [];
    MATNAMEs = mCell2mat(arrayfun(@(x) cellfun(@(y) ['grangerres_', AREAs{1}, '-CH', ord1(x, :), '_', AREAs{2}, '-CH', ord2(y(1), :), '-CH', ord2(y(2), :), '.mat'], ...
                                               cmbIdx, "UniformOutput", false), ...
                                  (1:nCh1)', "UniformOutput", false));
    GRANGERROOTPATHs = arrayfun(@(x) strrep(ROOTPATHs{rIndex}, '\cwt result\Push\single\', ['\granger result raw\Push\', num2str(x), '\population\']), dRatio', "UniformOutput", false);
    cellfun(@mkdir, GRANGERROOTPATHs);

    GRANGERPATHs = cellfun(@(x) cellfun(@(y) fullfile(x, y), MATNAMEs, "UniformOutput", false), GRANGERROOTPATHs, "UniformOutput", false);
    GRANGERPATHs = cat(3, GRANGERPATHs{:});
    skipIdx = cellfun(@(x) exist(x, "file"), GRANGERPATHs);

    if all(skipIdx, 'all')
        continue;
    end

    for cIndex2 = 1:nCh2 / ncmb

        if all(skipIdx(:, cIndex2, :))
            continue;
        end

        chIdx2 = cmbIdx{cIndex2}(1):cmbIdx{cIndex2}(end);
        cwtres2 = zeros(length(dRatioAll), ncmb, length(f), length(t));
        for index = 1:ncmb
            temp = cellfun(@(x) load(x{chIdx2(index)}).cwtres, CWTPATHs2, "UniformOutput", false);
            cwtres2(:, index, :, :) = cat(1, temp{:});
        end

        for cIndex1 = 1:nCh1

            if all(skipIdx(cIndex1, cIndex2, :))
                continue;
            end

            temp = cellfun(@(x) load(x{cIndex1}).cwtres, CWTPATHs1, "UniformOutput", false);
            cwtres1 = cat(1, temp{:});

            for dIndex = 1:length(dRatio)

                if skipIdx(cIndex1, cIndex2, dIndex)
                    continue;
                end

                disp(['Current: ', AREAs{1}, ' CH', ord1(cIndex1, :), ' ←→ ', ...
                                   AREAs{2}, ' CH', ord2(cmbIdx{cIndex2}(1), :), ...
                                             '-CH', ord2(cmbIdx{cIndex2}(end), :), ...
                                   ' | dRatio = ', num2str(dRatio(dIndex))]);
                trialIdx = dRatioAll == dRatio(dIndex);

                temp = cat(2, cwtres1(trialIdx, :, :, :), cwtres2(trialIdx, :, :, :));
                res = mGrangerWaveletFourier(temp, f, coi, fs);

                res.time = t;

                res.channelcmb = strrep(res.channelcmb, 'seed', [AREAs{1}, '-', num2str(cIndex1)]);
                res.channelcmb(2:2:end, 1) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);
                res.channelcmb(1:2:end, 2) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);

                save(GRANGERPATHs{cIndex1, cIndex2, dIndex}, "res");
            end

        end

    end

end