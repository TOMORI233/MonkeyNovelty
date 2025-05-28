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

% Assign frequency bands (TODO - checked)
Step5_AssignFreqBands;

% Baseline subtraction (TODO - checked)
Step5_MinusBaseGranger_PE;
Step5_MinusBaseGranger_Prediction;
Step5_MinusBaseGranger_PredictionExt;

% Average across days (TODO checked)
Step6_AverageGranger_PE;
Step6_AverageGranger_Prediction;

%% Preview GC TFR (TODO checked)
% This script plots granger time-frequency results for both areas and both
% directions (2*2=4) for any protocol
batch_Plot_Granger;

%% GC Statistics (TODO checked)
% Permutation test with control group
Step7_DiffGrangerStat_PE;

%% Figure plotting (TODO)
% Figure 1
Step8_1_F1_Behavior;

% Figure 2
Step8_2_F2_Prediction_Raw; % A-E,G
Step8_2_F2_Prediction_Raw_stat; % F,H

% SFigure 2
Step8_3_SF2_Prediction_Raw_ext; % A-C,F
Step8_3_SF2_Prediction_Raw_ext_stat; % D,E

% Figure 3
Step8_4_F3_Prediction_GrangerTFR; % A,B
Step8_4_F3_SF3_Prediction_Granger_Corr_time; % C

% SFigure 3
Step8_4_F3_SF3_Prediction_Granger_Corr_time;

% SFigure 4
Step8_5_SF4_Prediction_GrangerTFR_ext; % A,B
Step8_5_SF4_Prediction_Granger_Corr_time_ext; % C

% Figure 4
Step8_6_F4_SF5_PE_Raw;

% SFigure 5
Step8_6_F4_SF5_PE_Raw;

% Figure 5
Step8_7_F5_PE_GrangerTFR_XX; % A,B
Step8_7_F5_PE_GrangerTFR_diff_XX; % A,B
Step8_7_F5_SF6_PE_GrangerPermTest; % B
Step8_7_F5_SF7_PE_Granger_Corr_ratio; % C

% SFigure 6
Step8_7_F5_SF6_PE_GrangerPermTest;

% SFigure 7
Step8_7_F5_SF7_PE_Granger_Corr_ratio;

% SFigure 8
Step8_8_SF8_PE_Granger_Corr_fBands;

% Figure 6
Step8_9_F6_Prediction_Raw_passive; % A
Step8_9_F6_Prediction_Raw_passive_stat; % B,C
Step8_9_F6_PE_Raw_passive; % D
Step8_9_F6_PE_Raw_passive_stat; % E,F

% SFigure 9
Step8_10_SF9_Prediction_GrangerTFR; % A
Step8_10_SF9_Prediction_Granger_Corr_time_passive; % B

% SFigure 10
Step8_11_SF10_PE_Granger_Corr_ratio_passive;


