%% Preprocess (DONE)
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

%% Cwt generation (DONE)
Step3_GenCWT_Baseline;
Step3_GenCWT_BaselineExt; % ISI=400,700
Step3_GenCWT_PE;
Step3_GenCWT_Prediction;
Step3_GenCWT_PredictionExt; % ISI=400,700

%% GC generation
% Generate daily GC (DONE)
Step4_GenGranger_Baseline;
Step4_GenGranger_BaselineExt;
Step4_GenGranger_PE; % for 5 ratios separately
Step4_GenGranger_Prediction; % for [7,8,9,10] std numbers separately
Step4_GenGranger_PredictionExt; % for [7,8,9,10] std numbers separately

% Assign frequency bands (TODO)
Step5_AssignFreqBands;

% Baseline subtraction (TODO)
Step5_MinusBaseGranger_PE;
Step5_MinusBaseGranger_Prediction;
Step5_MinusBaseGranger_PredictionExt;

% Average across days (TODO)
Step6_AverageGranger_PE;
Step6_AverageGranger_Prediction;

%% Preview GC TFR (TODO)
% This script plots granger time-frequency results for both areas and both
% directions (2*2=4) for any protocol
batch_Plot_Granger;

%% GC Statistics (TODO)
% Permutation test with control group
Step7_DiffGrangerStat_PE;

%% Figure plotting (TODO)
% Figure 1
Step8_F1_Behavior; % c

% Figure 2
Step8_F2_Prediction_Raw; % a-e,g
Step8_F2_Prediction_Raw_stat; % f,h

% Figure 3
Step8_F3_SF4_Prediction_GrangerTFR; % a,b
Step8_F3_Prediction_Granger_Corr_time; % c

% Figure 4
Step8_F4_SF6_PE_Raw;

% Figure 5
Step8_F5_PE_GrangerTFR_XX; % a,b
Step8_F5_PE_GrangerTFR_diff_XX; % a
Step8_F5_SF7_PE_GrangerPermTest; % b
Step8_F5_SF8_PE_Granger_Corr_ratio; % c

% SFigure 1
% edited with photos

% SFigure 2
Step8_SF2_Prediction_Raw_ext; % a-c,f
Step8_SF2_Prediction_Raw_ext_stat; % d,e

% SFigure 3
Step8_SF3_Prediction_Raw_passive; % a,b
Step8_SF3_Prediction_Raw_passive_stat; % c

% SFigure 4
Step8_F3_SF4_Prediction_GrangerTFR;

% SFigure 5
Step8_SF5_Prediction_GrangerTFR_ext; % a,b
Step8_SF5_Prediction_Granger_Corr_time_ext; % c

% SFigure 6
Step8_F4_SF6_PE_Raw;

% SFigure 7
Step8_F5_SF7_PE_GrangerPermTest;

% SFigure 8
Step8_F5_SF8_PE_Granger_Corr_ratio;
