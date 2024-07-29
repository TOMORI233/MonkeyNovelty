%% categorization
% AC as source
GC_tuning_AC2PFC_topoAC = zeros(nDay, nChAC, length(fIdx), length(tIdx));
for fIndex = 1:length(fIdx)
    for tIndex = 1:length(tIdx)
        GC_tuning_AC2PFC_topoAC(:, :, fIndex, tIndex) = mean(grangerspctrm_AC2PFC_topoAC(:, :, fIdx{fIndex}, tIdx{tIndex}), [3, 4]);
    end
end

% PFC as source
GC_tuning_PFC2AC_topoPFC = zeros(nDay, nChAC, length(fIdx), length(tIdx));
for fIndex = 1:length(fIdx)
    for tIndex = 1:length(tIdx)
        GC_tuning_PFC2AC_topoPFC(:, :, fIndex, tIndex) = mean(grangerspctrm_PFC2AC_topoPFC(:, :, fIdx{fIndex}, tIdx{tIndex}), [3, 4]);
    end
end

% AC as target
GC_tuning_PFC2AC_topoAC = zeros(nDay, nChAC, length(fIdx), length(tIdx));
for fIndex = 1:length(fIdx)
    for tIndex = 1:length(tIdx)
        GC_tuning_PFC2AC_topoAC(:, :, fIndex, tIndex) = mean(grangerspctrm_PFC2AC_topoAC(:, :, fIdx{fIndex}, tIdx{tIndex}), [3, 4]);
    end
end

% PFC as target
GC_tuning_AC2PFC_topoPFC = zeros(nDay, nChAC, length(fIdx), length(tIdx));
for fIndex = 1:length(fIdx)
    for tIndex = 1:length(tIdx)
        GC_tuning_AC2PFC_topoPFC(:, :, fIndex, tIndex) = mean(grangerspctrm_AC2PFC_topoPFC(:, :, fIdx{fIndex}, tIdx{tIndex}), [3, 4]);
    end
end
