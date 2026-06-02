function cwt = loadCwtOneChannelCrop_(filePath, trialIdx, fIdx, tIdx, useSingle)
% Return: nTrialSelected x 1 x nFreqSelected x nTimeSelected

    if islogical(trialIdx)
        trialIdx = find(trialIdx);
    end

    m = matfile(filePath);
    info = whos(m, "cwtres");

    if max(trialIdx) > info.size(1)
        error("trialIdx exceeds trial number in %s.", filePath);
    end

    cwt = m.cwtres(trialIdx, 1, fIdx, tIdx);

    if useSingle
        cwt = single(cwt);
    end
end