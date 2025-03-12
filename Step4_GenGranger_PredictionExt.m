ccc;

AREAs = {'AC', 'PFC'};
temp = dir("..\MAT Data\cwt result (ext)\Prediction\**\cwtres_*.mat");
ROOTPATHs = unique({temp.folder}');

%% Params
ncmb = 16;

%% granger causality computation
for rIndex = 1:length(ROOTPATHs)
    disp(['Current: ', strrep(getLastDirPath(ROOTPATHs{rIndex}, 6), '\single\', '\')]);

    CWTPATHs1 = dir(fullfile(ROOTPATHs{rIndex}, ['cwtres_', AREAs{1}, '*.mat']));
    CWTPATHs1 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs1, "UniformOutput", false);

    CWTPATHs2 = dir(fullfile(ROOTPATHs{rIndex}, ['cwtres_', AREAs{2}, '*.mat']));
    CWTPATHs2 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs2, "UniformOutput", false);

    nCh1 = length(CWTPATHs1);
    nCh2 = length(CWTPATHs2);
    ord1 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh1)'));
    ord2 = arrayfun(@(x) strrep(x, ' ', '0'), num2str((1:nCh2)'));

    % load
    load(CWTPATHs1{1}, "f", "coi", "t", "fs");

    % check
    cmbIdx = arrayfun(@(x) [ncmb * (x - 1) + 1, ncmb * x], 1:ceil(nCh2 / ncmb), "UniformOutput", false);
    cmbIdx{end}(cmbIdx{end} > nCh2) = [];
    MATNAMEs = mCell2mat(arrayfun(@(x) cellfun(@(y) ['grangerres_', AREAs{1}, '-CH', ord1(x, :), '_', AREAs{2}, '-CH', ord2(y(1), :), '-CH', ord2(y(2), :), '.mat'], ...
                                               cmbIdx, "UniformOutput", false), ...
                                  (1:nCh1)', "UniformOutput", false));
    GRANGERROOTPATH = strrep(ROOTPATHs{rIndex}, '\cwt result (ext)\', '\granger result raw (ext)\');
    mkdir(GRANGERROOTPATH);

    GRANGERPATHs = cellfun(@(x) fullfile(GRANGERROOTPATH, x), MATNAMEs, "UniformOutput", false);
    skipIdx = cellfun(@(x) exist(x, "file"), GRANGERPATHs);

    if all(skipIdx, 'all')
        continue;
    end

    for cIndex2 = 1:nCh2 / ncmb

        if all(skipIdx(:, cIndex2))
            continue;
        end

        chIdx2 = cmbIdx{cIndex2}(1):cmbIdx{cIndex2}(end);
        cwtres2 = cellfun(@(x) load(x).cwtres, CWTPATHs2(chIdx2), "UniformOutput", false);
        cwtres2 = cat(2, cwtres2{:});

        for cIndex1 = 1:nCh1

            if skipIdx(cIndex1, cIndex2)
                continue;
            end

            cwtres1 = load(CWTPATHs1{cIndex1}).cwtres;

            disp(['Current: ', AREAs{1}, ' CH', ord1(cIndex1, :), ' ←→ ', ...
                               AREAs{2}, ' CH', ord2(cmbIdx{cIndex2}(1), :), ...
                                         '-CH', ord2(cmbIdx{cIndex2}(end), :)]);

            temp = cat(2, cwtres1, cwtres2);
            res = mGrangerWaveletFourier(temp, f, coi, fs);

            res.time = t;

            res.channelcmb = strrep(res.channelcmb, 'seed', [AREAs{1}, '-', num2str(cIndex1)]);
            res.channelcmb(2:2:end, 1) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);
            res.channelcmb(1:2:end, 2) = arrayfun(@(x) [AREAs{2}, '-', num2str(x)], chIdx2', "UniformOutput", false);

            save(GRANGERPATHs{cIndex1, cIndex2}, "res");
        end

    end

end