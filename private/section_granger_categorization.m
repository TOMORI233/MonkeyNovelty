%% Categorization and average
% required vars: 
%     channelcmb, 
%     grangerspctrm, 
%     chs2AvgAC, chs2AvgPFC
%     nChAC, nChPFC

nChAC = length(unique(channelcmb(contains(channelcmb(:, 1), "AC"), 1)));
nChPFC = length(unique(channelcmb(contains(channelcmb(:, 1), "PFC"), 1)));

% AC as source
grangerspctrm_sourceAC = grangerspctrm(contains(channelcmb(:, 1), "AC"), :, :);
channelcmb_sourceAC = channelcmb(contains(channelcmb(:, 1), "AC"), :);
grangerspctrm_AC2PFC_topoAC = cell2mat(arrayfun(@(x) mean(grangerspctrm_sourceAC(x + chs2AvgPFC - 1, :, :), 1), (1:nChPFC:size(grangerspctrm_sourceAC, 1))', "UniformOutput", false));

% PFC as source
grangerspctrm_sourcePFC = grangerspctrm(contains(channelcmb(:, 1), "PFC"), :, :);
channelcmb_sourcePFC = channelcmb(contains(channelcmb(:, 1), "PFC"), :);
temp = channelcmb(contains(channelcmb(:, 1), "PFC"), :);
temp = cellfun(@(x) split(x, "-"), temp, "UniformOutput", false);
temp = cellfun(@(x) str2double(x{2}), temp);
[~, sortIdx] = sort(temp(:, 1), "ascend");
grangerspctrm_sourcePFC = grangerspctrm_sourcePFC(sortIdx, :, :);
channelcmb_sourcePFC = channelcmb_sourcePFC(sortIdx, :);
grangerspctrm_PFC2AC_topoPFC = cell2mat(arrayfun(@(x) mean(grangerspctrm_sourcePFC(x + chs2AvgAC - 1, :, :), 1), (1:nChAC:size(grangerspctrm_sourcePFC, 1))', "UniformOutput", false));

% AC as target
grangerspctrm_targetAC = grangerspctrm(contains(channelcmb(:, 2), "AC"), :, :);
channelcmb_targetAC = channelcmb(contains(channelcmb(:, 2), "AC"), :);
grangerspctrm_PFC2AC_topoAC = cell2mat(arrayfun(@(x) mean(grangerspctrm_targetAC(x + chs2AvgPFC - 1, :, :), 1), (1:nChPFC:size(grangerspctrm_targetAC, 1))', "UniformOutput", false));

% PFC as target
grangerspctrm_targetPFC = grangerspctrm(contains(channelcmb(:, 2), "PFC"), :, :);
channelcmb_targetPFC = channelcmb(contains(channelcmb(:, 2), "PFC"), :);
temp = channelcmb(contains(channelcmb(:, 2), "PFC"), :);
temp = cellfun(@(x) split(x, "-"), temp, "UniformOutput", false);
temp = cellfun(@(x) str2double(x{2}), temp);
[~, sortIdx] = sort(temp(:, 2), "ascend");
grangerspctrm_targetPFC = grangerspctrm_targetPFC(sortIdx, :, :);
channelcmb_targetPFC = channelcmb_targetPFC(sortIdx, :);
grangerspctrm_AC2PFC_topoPFC = cell2mat(arrayfun(@(x) mean(grangerspctrm_targetPFC(x + chs2AvgAC - 1, :, :), 1), (1:nChAC:size(grangerspctrm_targetPFC, 1))', "UniformOutput", false));
