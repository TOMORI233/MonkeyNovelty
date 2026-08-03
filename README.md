# MonkeyNovelty

MATLAB analysis and figure-generation code for the study:

**Behavioral engagement and stimulus regularities coordinate auditory-prefrontal network activity**

This repository contains the analysis pipeline used to preprocess macaque ECoG recordings, compute time-frequency responses and Granger-causality-based interactions, perform statistical analyses, and generate the main and supplementary figures for the manuscript.

## Repository purpose

The code is intended to document and reproduce the analysis workflow used in the study. The pipeline covers:

- preprocessing of active, passive, and control-ISI ECoG recordings;
- re-referencing and bad-channel exclusion;
- continuous wavelet transform (CWT) generation;
- prediction-period and prediction-error-period Granger causality analyses;
- baseline correction and frequency-band assignment;
- permutation/statistical testing for differential Granger causality;
- generation of figure-level MATLAB data files for upload to Zenodo;
- generation of manuscript figures and supplementary figures.

The main entry point is:

```matlab
Main.m
```

`Main.m` lists the intended execution order of the analysis and plotting scripts.

## Data availability

The dataset associated with this code is available from Zenodo:

> Xu, H. (2026). *Dataset of Behaviorally gated hierarchical predictive coding in macaque auditory–prefrontal circuits* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20519173

After downloading the Zenodo dataset, unpack it so that the expected data folders can be found by the relative paths used in the scripts.

Most scripts expect a project layout similar to:

```text
ProjectRoot/
├── MonkeyNovelty/                 # this GitHub repository
├── MAT Data/                      # data and intermediate analysis files
└── Docs/
    └── Figures/
        └── pdf/
            └── single/            # exported figure PDFs
```

The scripts use relative paths such as:

```matlab
..\MAT Data\...
..\Docs\Figures\pdf\single\...
```

If your folder layout differs, update the paths in the scripts accordingly.

## Code organization

The repository is organized around numbered processing steps. The overall workflow is controlled by `Main.m`.

### Step 1: Export and initial preprocessing

```matlab
Step1_Preprocess_Export_Active.m
Step1_Preprocess_Export_Passive.m
Step1_Preprocess_Export_ActiveExt.m
```

These scripts export and preprocess data from active behavioral sessions, passive listening sessions, and extended/control ISI sessions.

### Step 2: Re-reference, GC preparation, and bad-channel exclusion

```matlab
Step2_Preprocess_Rereference.m
Step2_Preprocess_Granger.m
Step2_Preprocess_ExcludeBadChannels.m
```

These scripts prepare the data for raw-wave analysis and Granger causality analysis. They include re-referencing, ERP subtraction for GC analysis, and exclusion of bad channels.

### Step 3: CWT generation

```matlab
Step3_GenCWT_Baseline.m
Step3_GenCWT_BaselineExt.m
Step3_GenCWT_PE.m
Step3_GenCWT_Prediction.m
Step3_GenCWT_PredictionExt.m
```

These scripts generate continuous wavelet transform results for baseline, prediction, prediction-error, and control-ISI analyses.

### Step 4: Granger causality generation

```matlab
Step4_GenGranger_Baseline.m
Step4_GenGranger_BaselineExt.m
Step4_GenGranger_PE.m
Step4_GenGranger_Prediction.m
Step4_GenGranger_PredictionExt.m
```

These scripts compute Granger causality estimates for baseline periods, prediction periods, prediction-error periods, and control-ISI sessions.

### Step 5: Frequency-band assignment and baseline subtraction

```matlab
Step5_AssignFreqBands.m
Step5_MinusBaseGranger_PE.m
Step5_MinusBaseGranger_Prediction.m
Step5_MinusBaseGranger_PredictionExt.m
```

These scripts assign canonical frequency bands and subtract baseline GC values.

### Step 6: Average Granger results

```matlab
Step6_AverageGranger_PE.m
Step6_AverageGranger_Prediction.m
```

These scripts average Granger results across sessions/days as required for population-level analyses.

### Step 7: Differential GC and permutation statistics

```matlab
Step7_DiffGrangerPT_PE.m
Step7_DiffGrangerPTAvg_PE.m
```

These scripts compute differential prediction-error GC statistics using permutation-based approaches. The older script `Step7_DiffGrangerStat_PE.m` is kept in the repository but is commented out in `Main.m`.

### Step 8: Figure generation

The Step 8 scripts generate the main and supplementary figures.

```matlab
Step8_1_F1A.m
Step8_1_F1C.m
Step8_1_SF2.m
Step8_2_F2.m
Step8_2_SF3.m
Step8_3_F3_SF4.m
Step8_3_SF5.m
Step8_4_F4.m
Step8_4_SF6.m
Step8_4_SF7.m
Step8_5_F5.m
Step8_5_SF8.m
Step8_5_SF9.m
Step8_6_F6.m
Step8_7_SF10.m
Step8_8_SF11.m
```

These scripts generate:

- Figure 1: task design and behavioral example
- Supplementary Figure 2: auditory responsiveness maps
- Figure 2: repetition-related local responses
- Supplementary Figure 3: 400-ms ISI repetition-control analysis
- Figure 3 and Supplementary Figure 4: prediction-period GC
- Supplementary Figure 5: 400-ms ISI prediction-period GC
- Figure 4: deviance-related local responses
- Supplementary Figure 6: deviance-related F-value maps
- Supplementary Figure 7: deviance-related local TFR
- Figure 5: deviance-related GC
- Supplementary Figures 8–9: GC topographies and cross-ratio correlations
- Figure 6: active versus passive comparisons
- Supplementary Figure 10: passive prediction-period GC
- Supplementary Figure 11: passive prediction-error GC cross-ratio correlations

Many Step 8 scripts also save minimal figure-level `.mat` files for deposition or reuse.

### Step 9: Revision figure

```matlab
Step9_1_RF1.m
```

This script is used for an additional revision-related figure.

## Helper folders

```text
private/
utils/
```

These folders contain helper scripts and custom functions used by the analysis pipeline. Keep them on the MATLAB path when running the pipeline.

## Requirements

The scripts were written for MATLAB-based analysis. The manuscript reports use of MATLAB R2021a together with FieldTrip and custom MATLAB routines.

Recommended software/toolboxes:

- MATLAB R2021a or later
- Signal Processing Toolbox
- Statistics and Machine Learning Toolbox
- Parallel Computing Toolbox, recommended for heavier computations
- FieldTrip toolbox
- Custom helper functions included in `private/` and `utils/`

Some steps, especially CWT generation, bootstrap/permutation testing, and GC analyses, can be computationally intensive.

## Basic usage

Clone the repository:

```bash
git clone https://github.com/TOMORI233/MonkeyNovelty.git
cd MonkeyNovelty
```

In MATLAB, add the repository and helper folders to the path:

```matlab
addpath(genpath(pwd));
```

Then run the full pipeline:

```matlab
Main
```

For figure-only reproduction, first ensure that the required intermediate files from the Zenodo dataset are available under `..\MAT Data\`, then run the relevant Step 8 script directly. For example:

```matlab
Step8_2_F2       % Figure 2
Step8_5_F5       % Figure 5
Step8_6_F6       % Figure 6
```

## Notes on runtime and caching

Several scripts generate intermediate `.mat` files to avoid recomputing expensive analyses, including CWT, Granger causality, bootstrap, and permutation-test results. If a cached result already exists and matches the analysis parameters, later scripts may reuse it.

If you intentionally change key parameters such as frequency bands, time windows, number of permutations, or channel inclusion rules, delete the corresponding cached files before rerunning the relevant scripts.

## Output

Typical outputs include:

```text
MAT Data/
├── pre/
├── pre (re-referenced)/
├── granger result/
├── granger result minus base/
├── granger result diff/
├── granger result stat/
└── figure data/
    └── zenodo/
```

Figure PDFs are exported to:

```text
Docs/Figures/pdf/single/
```

Figure-level `.mat` files for data sharing are saved under:

```text
MAT Data/figure data/zenodo/
```

## Citation

If you use this code or dataset, please cite the associated dataset:

```text
Xu, H. Dataset of Behaviorally gated hierarchical predictive coding in macaque auditory–prefrontal circuits. Zenodo https://doi.org/10.5281/zenodo.20519173 (2026).
```

Code repository:

```text
Xu, H. MonkeyNovelty: analysis code for Behaviorally gated hierarchical predictive coding in macaque auditory–prefrontal circuits. GitHub https://github.com/TOMORI233/MonkeyNovelty.git (2026).
```

## License

Code in this repository is released under the MIT License. See the `LICENSE` file for details.

The associated dataset is distributed separately through Zenodo and should be used according to the license terms specified on the Zenodo record.

## Contact

For questions about the code or dataset, please contact the corresponding author listed in the manuscript.
