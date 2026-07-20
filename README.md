# INS Laboratory – Group 3 Data Analysis

This repository contains MATLAB scripts that we used to generate the outputs and figures in our reports.

## Requirements

- MATLAB
- Signal Processing Toolbox
- Participant `.mat` files stored in the same folder as the scripts

## Main Scripts

1.EmgQualityCheck.m :Checks EMG channel quality and helps identify channels that should be excluded from further analysis.

2.PlotFreqSpectrum.m :Compares EMG signals before and after filtering in both the time and frequency domains.

3.PlotRaster.m :Creates motor-unit raster plots for the Vastus Medialis (VM) and Vastus Lateralis (VL), with force shown on a second axis.

4.PlotIFR.m :Calculates and plots the instantaneous firing rate of each motor unit during pre-fatigue and post-fatigue periods. It also compares participant mean firing rates.

5.RMS.m :Calculates the RMS amplitude of VM and VL EMG signals during the force plateau. Bad channels are excluded, and pre-fatigue and post-fatigue RMS values are compared.

6.ForceVariability.m :The script compares pre-fatigue and post-fatigue force variability for all participants.

7.thresholdAnalysis.m : Calculates motor-unit recruitment thresholds from the filtered force signal. Recruitment thresholds are compared between pre-fatigue and post-fatigue conditions.

8.CentreofActivation.m : Calculates the spatial centre of EMG activation across the electrode grid.

## Filtering Functions
bandpassignals.m
adaptiveNotchFilter.m


## Expected Data

Depending on the analysis, the `.mat` files should contain variables such as:

EMG_VM
EMG_VL
MUPulses_VM
MUPulses_VL
force
fsamp
plateau_start
plateau_stop
split_sample

## Running the Analysis

1. Open MATLAB.
2. Set the repository folder as the current folder.
3. Make sure the required participant `.mat` files are present.
4. Open the desired analysis script.
5. Check the user settings
6. Run the script.

Some scripts automatically process all matching participant files, while others open a file-selection window.



## Authors and contributions.

Group 3  
FAU INS Laboratory Course

Sidharth Hemachnadran : Implemented the main MATLAB analysis workflow on every scripts
A K M Kibria Hasan : Assisted in the scripts thresholdAnalysis.m and .RMS.m
Raja Rashid Ali : Assisted in the scripts PlotIFR.m and ForceVariability.m