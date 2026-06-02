ccc;

AREAs = {'AC', 'PFC'};

temp = dir("..\MAT Data\cwt result\PE\single\**\*Active\**\cwtres_*.mat");
SINGLEPATHs = unique({temp.folder})';

RAWDATAPATHs = cellfun(@(x) strrep(x, '\cwt result\PE\', '\pre (granger)\'), ...
                       SINGLEPATHs, "UniformOutput", false);

%% Params
ncmb = 64;

stdRatio = 1;
devRatioUse = [1.04, 1.06, 1.08];

run("private\plotConfig.m");

toi = [150, 250];          % ms
% foi = cat(1, fRanges{2:end}); % e.g. delta/theta/alpha/beta/gamma, remove 2-Hz row if needed
foi = fRanges{6}; % e.g. delta/theta/alpha/beta/gamma, remove 2-Hz row if needed

nperm = 500;

OVERWRITE = false;
SAVE_SINGLE_PERM = true;     % strongly recommended for disk/memory
USE_SINGLE_CWT = false;

%% Options for permutation test
optsPT = struct();
optsPT.nperm = nperm;
optsPT.frange = foi;
optsPT.trange = toi;
optsPT.coi = [];
optsPT.seed = 2026;
optsPT.verbose = false;
optsPT.keepPerm = true;
optsPT.cropInput = false;    % important: input will already be cropped
optsPT.useParallel = true;
optsPT.nWorkers = 128;

%% Main loop
for sIndex = 1:numel(SINGLEPATHs)

    disp("========================================================");
    disp(['Current day: ', mu.getlastpath(SINGLEPATHs{sIndex}, 3)]);

    %% Locate CWT files
    CWTPATHs1 = dir(fullfile(SINGLEPATHs{sIndex}, ['cwtres_', AREAs{1}, '*.mat']));
    CWTPATHs2 = dir(fullfile(SINGLEPATHs{sIndex}, ['cwtres_', AREAs{2}, '*.mat']));

    CWTPATHs1 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs1, "UniformOutput", false);
    CWTPATHs2 = arrayfun(@(x) fullfile(x.folder, x.name), CWTPATHs2, "UniformOutput", false);

    CWTPATHs1 = sortCwtPathByChannel_(CWTPATHs1);
    CWTPATHs2 = sortCwtPathByChannel_(CWTPATHs2);

    ord1 = arrayfun(@(x) sprintf('%02d', x), 1:numel(CWTPATHs1), "UniformOutput", false);
    ord2 = arrayfun(@(x) sprintf('%02d', x), 1:numel(CWTPATHs2), "UniformOutput", false);

    %% Load metadata
    info0 = load(CWTPATHs1{1}, "f", "coi", "t");
    f = info0.f(:);
    t = info0.t(:);
    coi = info0.coi;

    load(fullfile(RAWDATAPATHs{sIndex}, ['PE Data_', AREAs{1}, '.mat']), ...
        "dRatio", "dRatioAll", "fs");

    dRatioAll = dRatioAll(:);

    %% Build cropped frequency/time indices
    fIdx = makeUnionIndex_(f, foi);
    tIdx = makeUnionIndex_(t, toi);

    f_use = f(fIdx);
    t_use = t(tIdx);

    coi_use = coi;
    if ~isempty(coi) && isvector(coi) && numel(coi) == numel(t)
        coi_use = coi(tIdx);
    end

    optsPT.coi = coi_use;

    %% Trial indices
    stdIdx = abs(dRatioAll - stdRatio) < 1e-10;

    devIdxCell = cell(numel(devRatioUse), 1);
    validRatioMask = false(numel(devRatioUse), 1);

    for rIndex = 1:numel(devRatioUse)
        devIdxCell{rIndex} = abs(dRatioAll - devRatioUse(rIndex)) < 1e-10;
        validRatioMask(rIndex) = any(devIdxCell{rIndex});
    end

    devRatioThis = devRatioUse(validRatioMask);
    devIdxCell = devIdxCell(validRatioMask);

    if sum(stdIdx) < 2
        warning("Too few STD trials in %s. Skip this day.", SINGLEPATHs{sIndex});
        continue;
    end

    if isempty(devRatioThis)
        warning("No valid deviant ratio in %s. Skip this day.", SINGLEPATHs{sIndex});
        continue;
    end

    %% Output folder
    STATROOTPATH = strrep(SINGLEPATHs{sIndex}, ...
        '\cwt result\PE\single\', ...
        '\granger result stat\PE\single\');

    mkdir(STATROOTPATH);

    %% PFC chunks
    cmbIdx = arrayfun(@(x) [ncmb * (x - 1) + 1, ncmb * x], ...
                      1:ceil(numel(CWTPATHs2) / ncmb), ...
                      "UniformOutput", false);

    cmbIdx{end}(cmbIdx{end} > numel(CWTPATHs2)) = [];

    %% Chunk loop, normally only one chunk: PFC CH01-CH64
    for cIndex2 = 1:numel(cmbIdx)

        chIdx2 = cmbIdx{cIndex2}(1):cmbIdx{cIndex2}(end);
        nTarget = numel(chIdx2);

        disp(['Loading cropped ', AREAs{2}, ' CH', ord2{chIdx2(1)}, ...
              '-CH', ord2{chIdx2(end)}, ' ...']);

        tic;
        cwtres2 = loadCwtMultiChannelCrop_( ...
            CWTPATHs2(chIdx2), true(size(dRatioAll)), fIdx, tIdx, USE_SINGLE_CWT);
        toc;

        nTrialAll = size(cwtres2, 1);

        if nTrialAll ~= numel(dRatioAll)
            error("Trial number mismatch between dRatioAll and loaded PFC CWT.");
        end

        %% AC seed loop
        for cIndex1 = 1:numel(CWTPATHs1)

            matName = ['grangerstat_', AREAs{1}, '-CH', ord1{cIndex1}, ...
                       '_', AREAs{2}, '-CH', ord2{chIdx2(1)}, ...
                       '-CH', ord2{chIdx2(end)}, ...
                       '.mat'];

            savePath = fullfile(STATROOTPATH, matName);

            if ~OVERWRITE && exist(savePath, "file")
                disp(['Skip existing: ', savePath]);
                continue;
            end

            disp("--------------------------------------------------------");
            disp(['Current: ', AREAs{1}, ' CH', ord1{cIndex1}, ' ←→ ', ...
                              AREAs{2}, ' CH', ord2{chIdx2(1)}, ...
                              '-CH', ord2{chIdx2(end)}]);

            %% Load cropped AC seed
            cwtres1 = loadCwtOneChannelCrop_( ...
                CWTPATHs1{cIndex1}, true(size(dRatioAll)), fIdx, tIdx, USE_SINGLE_CWT);

            if size(cwtres1, 1) ~= nTrialAll
                error("Trial number mismatch in %s.", CWTPATHs1{cIndex1});
            end

            %% Prepare STD once for this seed
            cwtSTD = cat(2, ...
                cwtres1(stdIdx, :, :, :), ...
                cwtres2(stdIdx, :, :, :));

            %% Ratio-level PT, then combine ratios immediately
            resRatio = cell(numel(devRatioThis), 1);
            ratioNTrial = struct([]);

            for rIndex = 1:numel(devRatioThis)

                r = devRatioThis(rIndex);
                devIdx = devIdxCell{rIndex};

                nSTD = sum(stdIdx);
                nDEV = sum(devIdx);

                ratioNTrial(rIndex).ratio = r;
                ratioNTrial(rIndex).nSTD = nSTD;
                ratioNTrial(rIndex).nDEV = nDEV;

                if nDEV < 2
                    warning("Too few DEV trials for ratio %.2f. Skip this ratio.", r);
                    continue;
                end

                disp(['DEV ', num2str(r), ' vs STD ', num2str(stdRatio), ...
                      ' | nSTD = ', num2str(nSTD), ...
                      ', nDEV = ', num2str(nDEV)]);

                cwtDEV = cat(2, ...
                    cwtres1(devIdx, :, :, :), ...
                    cwtres2(devIdx, :, :, :));

                optsPTRatio = optsPT;
                optsPTRatio.seed = 2026 + sIndex * 100000 + cIndex1 * 1000 + rIndex;
                nv = mu.struct2nv(optsPTRatio, ...
                                  NameStyle = "none", ...
                                  Recurse = false);

                tic;
                tmpRes = mu_granger_wavelet_pt( ...
                    cwtSTD, cwtDEV, fs, f_use, t_use, nv{:});
                toc;

                % Remove heavy fields and optionally compress permutation values
                tmpRes = prunePTResult_(tmpRes, SAVE_SINGLE_PERM);

                resRatio{rIndex} = tmpRes;

                clear tmpRes cwtDEV;
            end

            validRatio = ~cellfun(@isempty, resRatio);
            resRatio = resRatio(validRatio);
            ratioNTrial = ratioNTrial(validRatio);

            if isempty(resRatio)
                warning("No valid ratio result for AC CH %s. Skip saving.", ord1{cIndex1});
                clear cwtres1 cwtSTD;
                continue;
            end

            %% Combine ratios within this day
            res = mu_combine_granger_pt_ratios(resRatio, ...
                "weights", "equal", ...
                "keepPerm", true);

            if SAVE_SINGLE_PERM && isfield(res, "dGC_perm")
                res.dGC_perm = single(res.dGC_perm);
                res.dGC_obs = single(res.dGC_obs);
                res.p_left = single(res.p_left);
                res.p_right = single(res.p_right);
                res.p_both = single(res.p_both);
            end

            %% Metadata
            res.stdRatio = stdRatio;
            res.devRatioUse = devRatioUse;
            res.ratioUsed = arrayfun(@(x) x.ratio, ratioNTrial);
            res.ratioNTrial = ratioNTrial;

            res.areaSeed = AREAs{1};
            res.areaTarget = AREAs{2};
            res.seedChannel = cIndex1;
            res.targetChannels = chIdx2(:)';

            res.singlePath = SINGLEPATHs{sIndex};
            res.rawDataPath = RAWDATAPATHs{sIndex};

            res.f_use = f_use;
            res.t_use = t_use;
            res.fIdx = fIdx;
            res.tIdx = tIdx;
            res.foi = foi;
            res.toi = toi;
            res.fs = fs;

            res.nperm = nperm;
            res.channelcmb = makeChannelCmb_(AREAs{1}, cIndex1, AREAs{2}, chIdx2);

            %% Save daily, ratio-combined result
            disp(['Saving: ', savePath]);
            save(savePath, "res", "-v7.3");

            clear res resRatio cwtres1 cwtSTD;
        end

        clear cwtres2;
    end
end