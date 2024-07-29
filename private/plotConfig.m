%% Frequency band segment
% fRanges{1, 1} = [1, 3.5]; % delta
% fRanges{2, 1} = [3.7, 7.3]; % theta
% fRanges{3, 1} = [7.9, 12.6]; % alpha
% fRanges{4, 1} = [13.5, 28.9]; % beta
% fRanges{5, 1} = [31, 71.6]; % gamma

fRanges{1, 1} = [0.5, 2]; % low-delta
fRanges{2, 1} = [2, 4]; % high-delta
fRanges{3, 1} = [4, 8]; % theta
fRanges{4, 1} = [8, 14]; % alpha
fRanges{5, 1} = [14, 30]; % beta
fRanges{6, 1} = [30, 70]; % gamma

fBands = {'low \delta', 'high \delta', '\theta', '\alpha', '\beta', '\gamma'};

%% Plot settings
set(0, "DefaultFigureWindowState", "maximized");
set(0, "DefaultAxesFontSize", 12);
set(0, "DefaultAxesFontWeight", "bold");
set(0, "DefaultAxesTitleFontSize", 1.2);
set(0, "DefaultAxesTitleFontWeight", "bold");
set(0, "DefaultAxesXLimitMethod", "tight");

%% Channels to average
% CC_chs2AvgAC  = [3:38, 41:43];
CC_chs2AvgAC  = [1:64];
CC_chs2AvgPFC = [1:64];
% XX_chs2AvgAC  = [15:18, 21:61];
XX_chs2AvgAC  = [1:64];
XX_chs2AvgPFC = [1:64];

load("badChs.mat");
CC_chs2AvgAC (ismember(CC_chs2AvgAC,  badChsCC_AC))  = [];
CC_chs2AvgPFC(ismember(CC_chs2AvgPFC, badChsCC_PFC)) = [];
XX_chs2AvgAC (ismember(XX_chs2AvgAC,  badChsXX_AC))  = [];
XX_chs2AvgPFC(ismember(XX_chs2AvgPFC, badChsXX_PFC)) = [];

%% Topo
topoSizeAC  = [8, 8]; % [nX,nY]
topoSizePFC = [8, 8];
