%% Preprocess
% Perform ICA on raw data
Step1_Preprocess_Export_Active;
Step1_Preprocess_Export_Passive;
Step1_Preprocess_Export_ActiveExt; % ISI=400,700, include Step2

% Re-reference: for raw wave analysis
Step2_Preprocess_Rereference;

% Subtract by ERP: for GC analysis
Step2_Preprocess_Granger;

% Exclude bad channels from analysis
Step2_Preprocess_ExcludeBadChannels;

%% Cwt generation
Step3_GenCWT_Baseline;
Step3_GenCWT_BaselineExt; % ISI=400,700
Step3_GenCWT_PE;
Step3_GenCWT_Prediction;
Step3_GenCWT_PredictionExt; % ISI=400,700

%% GC generation
% Generate daily GC
Step4_GenGranger_Baseline;
Step4_GenGranger_BaselineExt;
Step4_GenGranger_PE; % for 5 ratios [1,1.02,1.04,1.06,1.08] separately
Step4_GenGranger_Prediction; % for [7,8,9,10] std numbers separately
Step4_GenGranger_PredictionExt; % for [7,8,9,10] std numbers separately

% Assign frequency bands
Step5_AssignFreqBands;

% Baseline subtraction
Step5_MinusBaseGranger_PE;
Step5_MinusBaseGranger_Prediction;
Step5_MinusBaseGranger_PredictionExt;

% Average across days
Step6_AverageGranger_PE;
Step6_AverageGranger_Prediction;

%% Preview GC TFR
% This script plots granger time-frequency results for both areas and both
% directions (2*2=4) for any protocol
batch_Plot_Granger;

%% GC Statistics
% Permutation test with control group
% Step7_DiffGrangerStat_PE;
Step7_DiffGrangerPT_PE;
Step7_DiffGrangerPTAvg_PE;

%% Figure plotting
% Figure 1: Experimental setup and behavioral example
Step8_1_F1A;
Step8_1_F1C;

% SFigure 2: Onset response maps of AC
Step8_1_SF2;

% Figure 2: Prediction - raw wave (500 ms)
Step8_2_F2;

% SFigure 3: Prediction - raw wave (400-ms control)
Step8_2_SF3;

% Figure 3 & SFigure 4: Prediction - GC (500 ms)
Step8_3_F3_SF4;

% SFigure 5: Prediction - GC (400 ms)
Step8_3_SF5;

% Figure 4: PE - raw wave
Step8_4_F4;

% SFigure 6: PE - raw wave F-stat
Step8_4_SF6;

% SFigure 7: PE - TFR
Step8_4_SF7;

% Figure 5: PE - GC
Step8_5_F5;

% SFigure 8: PE - GC topo map [0 100] for all freq bands
Step8_5_SF8;

% SFigure 9: PE - GC corr
Step8_5_SF9;

% Figure 6: Behavioral vs passive
Step8_6_F6;

% SFigure 10: Precition - GC (passive)
Step8_7_SF10;

% SFigure 11: PE - GC corr (passive)
Step8_8_SF11;
