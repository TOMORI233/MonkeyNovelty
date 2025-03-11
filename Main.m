%% Preprocess
batch_Export_Active; % ICA
% batch_Export_Passive; % not yet analyzed
batch_Preprocess_raw; % re-referenced
batch_Preprocess_granger; % subtract ERP for granger

% Export ext experiments (including re-referencing and subtracting ERP)
batch_Export_Active_Ext;

%% Cwt generation
%%% cwt generation for raw data (Prediction) %%%
% batch_Gen_cwt_Prediction_raw_CC;
% batch_Gen_cwt_Prediction_raw_XX;
%%% ---------------------------------------- %%%

%%% cwt generation for granger %%%
batch_Gen_cwt_Baseline;
batch_Gen_cwt_DM;
batch_Gen_cwt_PE;
batch_Gen_cwt_Prediction;
batch_Gen_cwt_Push;
% batch_Gen_cwt_StartPush; % serve as a control group for Push-aligned
                           % granger (but unnecessary)
%%% -------------------------- %%%

%% GC generation
%%% Generate daily GC %%%
% For efficiency, you can run with several MATLAB progresses using scripts
% like `P12_single` and `P34_single`.
batch_Gen_granger_Baseline_single;
batch_Gen_granger_DM_correct_single;
batch_Gen_granger_DM_wrong_single
batch_Gen_granger_PE_all_single; % for 5 ratios separately
batch_Gen_granger_Push_all_single; % for 4 deviant ratios separately
batch_Gen_granger_Prediction_single; % for [7,8,9,10] std numbers separately
% batch_Gen_granger_StartPush_single;
%%% ------------------------------ %%%

%%% Generate population GC (aborted) %%%
% In folder `population`, scripts that end with '_population' compute granger
% causality using combined data from all days (the result is biased).
%%% --------------------------------------------- %%%

%%% Baseline subtraction %%%
batch_GenMinusBase_granger_DM;
batch_GenMinusBase_granger_PE;
batch_GenMinusBase_granger_Push;
batch_GenMinusBase_granger_Prediction;
% batch_GenMinusBase_granger_StartPush;
%%% -------------------- %%%

%%% Average across days %%%
batch_GenAverageDay_granger_DM;
batch_GenAverageDay_granger_PE;
batch_GenAverageDay_granger_Push;
batch_GenAverageDay_granger_Prediction;
% batch_GenAverageDay_granger_StartPush;
%%% ------------------- %%%

%% Preview GC TFR (*)
% This script plots granger time-frequency results for both areas and both
% directions (2*2=4) for any protocol
batch_Plot_granger;

%% GC Statistics (*)
% Permutation test with control group
batch_StatDiff_granger_PE;
batch_StatDiff_granger_DM;
% batch_StatDiffGroup_granger_PE; % averaging diff GCs across ratios does
                                  % not provide a good result (using intersection 
                                  % of statistical results of 4 deviant raitos is
                                  % more reliable)
% batch_StatDiff_granger_Push;

%% Figure plotting (*)
%%% Raw wave analysis %%%
FigureProcess_raw_PE;
FigureProcess_raw_DM;
FigureProcess_raw_Prediction_CC;
FigureProcess_raw_Prediction_XX;
%%% ----------------- %%%

%%% GC analysis %%%
FigureProcess_grangerPre_frequencyBands; % frequency bands

FigureProcess_grangerExample_TFR_PE_CC; % topo of ratio 1 and 1.08 (theta, [0, 100])
FigureProcess_grangerExample_TFR_PE_XX;
FigureProcess_grangerStatExample_TFRdiff_PE_CC; % topo of 1.08 minus 1 (theta, [0, 100]), 
                                                % including permutation test result
FigureProcess_grangerStatExample_TFRdiff_PE_XX;
FigureProcess_grangerExample_TFR_Prediction;

FigureProcess_grangerStat_Prediction_corr_fBands;
% FigureProcess_grangerStat_Prediction_corr_separateFreq; % higher resolution

FigureProcess_grangerStat_PE_corr_ratio_fBands; % find out time window
% FigureProcess_grangerStat_PE_corr_ratio_separateFreq; % higher resolution
FigureProcess_grangerStat_PE_permTest_topo;
% FigureProcess_grangerStat_PE_corr_dirs_fBands;

FigureProcess_grangerStat_Push_corr_ratio_fBands;
%%% ----------- %%%
