ccc;

AREAs = {'AC', 'PFC'};
temp = dir("..\MAT Data\cwt result (ext)\Baseline\**\cwtres_*.mat");
SINGLEPATHs = unique({temp.folder})';
RAWDATAPATHs = cellfun(@(x) strrep(x, '\cwt result (ext)\Baseline\', '\pre (granger ext)\'), SINGLEPATHs, "UniformOutput", false);
GRANGERROOTPATHs = cellfun(@(x) strrep(x, '\cwt result (ext)\Baseline\', '\granger result raw (ext)\Baseline\'), SINGLEPATHs, "UniformOutput", false);
cellfun(@mkdir, GRANGERROOTPATHs);

%% Params
ncmb = 64;

%% granger causality computation
for mIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', mu.getlastpath(SINGLEPATHs{mIndex}, 3)]);

    CWTPATHs1 = dir(fullfile(SINGLEPATHs{mIndex}, ['cwtres_', AREAs{1}, '*.mat']));
    CWTPATHs2 = dir(fullfile(SINGLEPATHs{mIndex}, ['cwtres_', AREAs{2}, '*.mat']));

    CWTPATHs1 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs1, "UniformOutput", false);
    CWTPATHs2 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs2, "UniformOutput", false);

    ord1 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:length(CWTPATHs1))'));
    ord2 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:length(CWTPATHs2))'));

    % check
    cmbIdx = arrayfun(@(x) [ncmb * (x - 1) + 1, ncmb * x], 1:ceil(length(CWTPATHs2) / ncmb), "UniformOutput", false);
    cmbIdx{end}(cmbIdx{end} > length(CWTPATHs2)) = [];
    MATNAMEs = mu.cell2mat(arrayfun(@(x) cellfun(@(y) ['grangerres_', AREAs{1}, '-CH', ord1(x, :), '_', AREAs{2}, '-CH', ord2(y(1), :), '-CH', ord2(y(2), :), '.mat'], ...
                                                 cmbIdx, "UniformOutput", false), ...
                                    (1:length(CWTPATHs1))', "UniformOutput", false));
    GRANGERPATHs = cellfun(@(x) fullfile(GRANGERROOTPATHs{mIndex}, x), MATNAMEs, "UniformOutput", false);
    skipIdx = cellfun(@(x) exist(x, "file"), GRANGERPATHs);

    if all(skipIdx)
        continue;
    end

    % load
    load(fullfile(RAWDATAPATHs{mIndex}, "Prediction Data_AC.mat"), "fs");
    temp = matfile(CWTPATHs1{1});
    f = temp.f;
    t = temp.t;
    coi = temp.coi;
    nTrial = size(temp, "cwtres", 1);

    for cIndex2 = 1:length(CWTPATHs2) / ncmb

        if all(skipIdx(:, cIndex2))
            continue;
        end

        chIdx2 = cmbIdx{cIndex2}(1):cmbIdx{cIndex2}(end);
        cwtres2 = zeros(nTrial, ncmb, length(f), length(t));
        for index = 1:ncmb
            cwtres2(:, index, :, :) = load(CWTPATHs2{chIdx2(index)}).cwtres;
        end

        for cIndex1 = 1:length(CWTPATHs1)

            if skipIdx(cIndex1, cIndex2)
                continue;
            end

            disp(['Current: ', AREAs{1}, ' CH', ord1(cIndex1, :), ' ←→ ', ...
                               AREAs{2}, ' CH', ord2(cmbIdx{cIndex2}(1), :), ...
                                         '-CH', ord2(cmbIdx{cIndex2}(end), :)]);

            cwtres1 = load(CWTPATHs1{cIndex1}).cwtres;
            temp = cat(2, cwtres1, cwtres2);
            res = mu_granger_wavelet(temp, f, coi, fs);

            res.time = t;

            res.channelcmb = strrep(res.channelcmb, 'seed', [AREAs{1}, '-', num2str(cIndex1)]);
            res.channelcmb(2:2:end, 1) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);
            res.channelcmb(1:2:end, 2) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);

            save(GRANGERPATHs{cIndex1, cIndex2}, "res");
        end

    end

end
