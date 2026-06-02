function cwt = loadCwtMultiChannelCrop_(filePaths, trialIdx, fIdx, tIdx, useSingle)
% Return: nTrialSelected x nChannel x nFreqSelected x nTimeSelected

    if islogical(trialIdx)
        trialIdx = find(trialIdx);
    end

    nTrial = numel(trialIdx);
    nCh = numel(filePaths);
    nFreq = numel(fIdx);
    nTime = numel(tIdx);

    if useSingle
        cwt = complex(zeros(nTrial, nCh, nFreq, nTime, "single"));
    else
        cwt = complex(zeros(nTrial, nCh, nFreq, nTime, "double"));
    end

    for iCh = 1:nCh
        m = matfile(filePaths{iCh});
        info = whos(m, "cwtres");

        if max(trialIdx) > info.size(1)
            error("trialIdx exceeds trial number in %s.", filePaths{iCh});
        end

        tmp = m.cwtres(trialIdx, 1, fIdx, tIdx);

        if useSingle
            tmp = single(tmp);
        end

        cwt(:, iCh, :, :) = tmp;
    end
end