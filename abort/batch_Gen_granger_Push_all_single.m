ccc;

AREAs = {'AC', 'PFC'};
temp = dir("..\MAT Data\cwt result\Push\**\cwtres_*.mat");
SINGLEPATHs = unique({temp.folder})';
RAWDATAPATHs = cellfun(@(x) strrep(x, '\cwt result\Push\', '\pre (granger)\'), SINGLEPATHs, "UniformOutput", false);

%% Params
ncmb = 64;

%% granger causality computation
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', getLastDirPath(SINGLEPATHs{sIndex}, 3)]);

    CWTPATHs1 = dir(fullfile(SINGLEPATHs{sIndex}, ['cwtres_', AREAs{1}, '*.mat']));
    CWTPATHs2 = dir(fullfile(SINGLEPATHs{sIndex}, ['cwtres_', AREAs{2}, '*.mat']));

    CWTPATHs1 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs1, "UniformOutput", false);
    CWTPATHs2 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs2, "UniformOutput", false);

    ord1 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:length(CWTPATHs1))'));
    ord2 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:length(CWTPATHs2))'));

    % load
    load(CWTPATHs1{1}, "f", "coi", "t");
    load(fullfile(RAWDATAPATHs{sIndex}, ['Push Data_', AREAs{1}, '.mat']), "dRatio", "dRatioAll", "fs");
    trialIdx = dRatioAll ~= dRatio(1); % dev

    % check
    cmbIdx = arrayfun(@(x) [ncmb * (x - 1) + 1, ncmb * x], 1:ceil(length(CWTPATHs2) / ncmb), "UniformOutput", false);
    cmbIdx{end}(cmbIdx{end} > length(CWTPATHs2)) = [];
    MATNAMEs = mCell2mat(arrayfun(@(x) cellfun(@(y) ['grangerres_', AREAs{1}, '-CH', ord1(x, :), '_', AREAs{2}, '-CH', ord2(y(1), :), '-CH', ord2(y(2), :), '.mat'], ...
                                               cmbIdx, "UniformOutput", false), ...
                                  (1:length(CWTPATHs1))', "UniformOutput", false));
    GRANGERROOTPATHs = arrayfun(@(x) strrep(SINGLEPATHs{sIndex}, '\cwt result\Push\single\', ['\granger result raw\Push\', num2str(x), '\single\']), dRatio', "UniformOutput", false);
    cellfun(@mkdir, GRANGERROOTPATHs);

    GRANGERPATHs = cellfun(@(x) cellfun(@(y) fullfile(x, y), MATNAMEs, "UniformOutput", false), GRANGERROOTPATHs, "UniformOutput", false);
    GRANGERPATHs = cat(3, GRANGERPATHs{:});
    skipIdx = cellfun(@(x) exist(x, "file"), GRANGERPATHs);

    if all(skipIdx, 'all')
        continue;
    end

    for cIndex2 = 1:length(CWTPATHs2) / ncmb

        if all(skipIdx(:, cIndex2, :))
            continue;
        end

        chIdx2 = cmbIdx{cIndex2}(1):cmbIdx{cIndex2}(end);
        cwtres2 = zeros(length(dRatioAll), ncmb, length(f), length(t));
        for index = 1:ncmb
            cwtres2(:, index, :, :) = load(CWTPATHs2{chIdx2(index)}).cwtres;
        end

        for cIndex1 = 1:length(CWTPATHs1)

            if all(skipIdx(cIndex1, cIndex2, :))
                continue;
            end

            cwtres1 = load(CWTPATHs1{cIndex1}).cwtres;

            for dIndex = 1:length(dRatio)

                if skipIdx(cIndex1, cIndex2, dIndex)
                    continue;
                end

                disp(['Current: ', AREAs{1}, ' CH', ord1(cIndex1, :), ' ←→ ', ...
                                   AREAs{2}, ' CH', ord2(cmbIdx{cIndex2}(1), :), ...
                                             '-CH', ord2(cmbIdx{cIndex2}(end), :), ...
                                   ' | dRatio = ', num2str(dRatio(dIndex))]);
                trialIdx = dRatioAll == dRatio(dIndex);

                tic;
                temp = cat(2, cwtres1(trialIdx, :, :, :), cwtres2(trialIdx, :, :, :));
                res = mGrangerWaveletFourier(temp, f, coi, fs);

                res.time = t;

                res.channelcmb = strrep(res.channelcmb, 'seed', [AREAs{1}, '-', num2str(cIndex1)]);
                res.channelcmb(2:2:end, 1) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);
                res.channelcmb(1:2:end, 2) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);

                save(GRANGERPATHs{cIndex1, cIndex2, dIndex}, "res");
                toc;
            end

        end

    end

end
