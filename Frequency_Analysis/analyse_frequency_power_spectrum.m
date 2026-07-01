%% Plot VM and VL EMG frequency power spectrum for one MAT file
% Select any MAT file that contains EMG_VM, EMG_VL, and fsamp.
% If plateau_start and plateau_stop exist, only the plateau is analysed.
% Otherwise, the full EMG signal is used.

close all;
clc;
clear;

%% USER SETTINGS
frequencyRangeHz = [20 500];
welchWindowSeconds = 1;
badChannelsVM = [];
badChannelsVL = [];

%% Select one MAT file
scriptFolder = fileparts(mfilename('fullpath'));
projectRoot = fullfile(scriptFolder, '..');
addpath(fullfile(projectRoot, 'myfuncs'));

[inputName, inputPath] = uigetfile('*.mat', 'Select one EMG MAT file', projectRoot);

if isequal(inputName, 0)
    disp('No MAT file selected.');
    return;
end

inputFile = fullfile(inputPath, inputName);
data = load(inputFile);
validateInputData(data, inputFile);

%% Calculate VM and VL spectra
fs = data.fsamp;
signalRange = getSignalRange(data);
welchWindowSamples = round(welchWindowSeconds * fs);

if welchWindowSamples < 8
    error('welchWindowSeconds is too short for fsamp = %g Hz.', fs);
end

[vmSpectrum, vmSummary] = calculateMuscleSpectra(data.EMG_VM, fs, ...
    signalRange, frequencyRangeHz, welchWindowSamples, badChannelsVM, ...
    inputName, 'VM');
[vlSpectrum, vlSummary] = calculateMuscleSpectra(data.EMG_VL, fs, ...
    signalRange, frequencyRangeHz, welchWindowSamples, badChannelsVL, ...
    inputName, 'VL');

powerSpectrumResults = struct();
powerSpectrumResults.sourceFile = inputFile;
powerSpectrumResults.fsamp = fs;
powerSpectrumResults.signalSampleRange = signalRange;
powerSpectrumResults.signalTimeRangeSeconds = (signalRange - 1) / fs;
powerSpectrumResults.frequencyRangeHz = frequencyRangeHz;
powerSpectrumResults.welchWindowSeconds = welchWindowSeconds;
powerSpectrumResults.badChannelsVM = badChannelsVM;
powerSpectrumResults.badChannelsVL = badChannelsVL;
powerSpectrumResults.VM = vmSpectrum;
powerSpectrumResults.VL = vlSpectrum;

powerSpectrumSummary = [vmSummary; vlSummary];
disp(powerSpectrumSummary);

%% Plot VM and VL frequency spectra
figure('Color', 'w', 'Position', [100 100 800 550]);
hold on;
plot(vmSpectrum.frequencyHz, 10 * log10(vmSpectrum.meanPowerSpectrum), ...
    'b', 'LineWidth', 2);
plot(vlSpectrum.frequencyHz, 10 * log10(vlSpectrum.meanPowerSpectrum), ...
    'r', 'LineWidth', 2);
hold off;

grid on;
xlabel('Frequency (Hz)');
ylabel('Power/frequency (dB/Hz)');
title(['VM and VL EMG power spectrum: ' inputName], 'Interpreter', 'none');
legend({'VM', 'VL'}, 'Location', 'best');

%% Validate required variables
function validateInputData(data, inputFile)
requiredVars = {'EMG_VM', 'EMG_VL', 'fsamp'};

for varIdx = 1:numel(requiredVars)
    if ~isfield(data, requiredVars{varIdx})
        error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
    end
end

for muscle = {'EMG_VM', 'EMG_VL'}
    if ~iscell(data.(muscle{1})) || ~isequal(size(data.(muscle{1})), [13 5])
        error('%s in %s must be a 13 x 5 cell array.', muscle{1}, inputFile);
    end
end

if ~isscalar(data.fsamp) || ~isfinite(data.fsamp) || data.fsamp <= 0
    error('fsamp in %s must be one positive finite number.', inputFile);
end

end

%% Use plateau if marked, otherwise use full signal
function signalRange = getSignalRange(data)
if isfield(data, 'plateau_start') && isfield(data, 'plateau_stop') && ...
        isscalar(data.plateau_start) && isscalar(data.plateau_stop) && ...
        data.plateau_start >= 1 && data.plateau_stop > data.plateau_start
    signalRange = round([data.plateau_start, data.plateau_stop]);
else
    signalRange = [1, findShortestSignalLength(data.EMG_VM, data.EMG_VL)];
end
end

function shortestLength = findShortestSignalLength(emgVM, emgVL)
shortestLength = inf;
allCells = [emgVM(:); emgVL(:)];

for cellIdx = 1:numel(allCells)
    signal = allCells{cellIdx};
    if ~isempty(signal) && ~all(isnan(signal(:)))
        shortestLength = min(shortestLength, numel(signal));
    end
end

if isinf(shortestLength) || shortestLength < 2
    error('No usable EMG signals were found.');
end
end

%% Calculate spectra for one muscle
function [muscleResults, summary] = calculateMuscleSpectra(emgArray, fs, ...
        signalRange, frequencyRangeHz, welchWindowSamples, badChannels, ...
        inputName, muscleName)
badGridPositions = channelNumbersToGrid(badChannels);
channelSpectra = cell(size(emgArray));
channelRows = [];
channelColumns = [];
channelNumbers = [];
powerMatrix = [];
frequency = [];

for rowIdx = 1:size(emgArray, 1)
    for colIdx = 1:size(emgArray, 2)
        if rowIdx == 1 && colIdx == 1
            continue;
        end
        if ismember([rowIdx, colIdx], badGridPositions, 'rows')
            continue;
        end

        emg = emgArray{rowIdx, colIdx};
        if isempty(emg) || all(isnan(emg(:)))
            continue;
        end

        emg = emg(:)';
        signalStop = min(signalRange(2), numel(emg));
        signalStart = min(signalRange(1), signalStop - 1);
        emg = emg(signalStart:signalStop);
        emg = emg - mean(emg, 'omitnan');
        emg = fillmissing(emg, 'linear', 'EndValues', 'nearest');
      

        overlapSamples = round(0.5 * welchWindowSamples);
        nfft = max(2 ^ nextpow2(welchWindowSamples), welchWindowSamples);
        [powerSpectrum, frequencyAxis] = pwelch(emg, welchWindowSamples, ...
            overlapSamples, nfft, fs);
        keepFrequency = frequencyAxis >= frequencyRangeHz(1) & ...
            frequencyAxis <= frequencyRangeHz(2);
        frequencyAxis = frequencyAxis(keepFrequency);
        powerSpectrum = powerSpectrum(keepFrequency);

        if isempty(frequency)
            frequency = frequencyAxis;
        end

        channelSpectra{rowIdx, colIdx} = powerSpectrum;
        powerMatrix = [powerMatrix, powerSpectrum]; %#ok<AGROW>
        channelRows(end + 1, 1) = rowIdx; %#ok<AGROW>
        channelColumns(end + 1, 1) = colIdx; %#ok<AGROW>
        channelNumbers(end + 1, 1) = gridPositionToChannelNumber(rowIdx, colIdx); %#ok<AGROW>
    end
end

if isempty(powerMatrix)
    error('No usable EMG channels found for %s in %s.', muscleName, inputName);
end

meanPowerSpectrum = mean(powerMatrix, 2, 'omitnan');
totalPower = trapz(frequency, meanPowerSpectrum);
meanFrequency = sum(frequency .* meanPowerSpectrum, 'omitnan') / ...
    sum(meanPowerSpectrum, 'omitnan');
medianFrequency = calculateMedianFrequency(frequency, meanPowerSpectrum);

muscleResults = struct();
muscleResults.frequencyHz = frequency;
muscleResults.channelPowerSpectra = channelSpectra;
muscleResults.channelPowerMatrix = powerMatrix;
muscleResults.meanPowerSpectrum = meanPowerSpectrum;
muscleResults.channelRows = channelRows;
muscleResults.channelColumns = channelColumns;
muscleResults.channelNumbers = channelNumbers;
muscleResults.totalPower = totalPower;
muscleResults.meanFrequencyHz = meanFrequency;
muscleResults.medianFrequencyHz = medianFrequency;

summary = table(string(inputName), string(muscleName), ...
    numel(channelNumbers), totalPower, meanFrequency, medianFrequency, ...
    'VariableNames', {'File', 'Muscle', ...
    'NChannels', 'TotalPower', 'MeanFrequencyHz', 'MedianFrequencyHz'});
end

%% Convert bad channel list to grid positions
function gridPositions = channelNumbersToGrid(channelNumbers)
linearIndices = channelNumbers(:) + 1;
[gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
gridPositions = [gridRows, gridColumns];
end

function channelNumber = gridPositionToChannelNumber(rowIdx, colIdx)
channelNumber = sub2ind([13, 5], rowIdx, colIdx) - 1;
end

function medianFrequency = calculateMedianFrequency(frequency, powerSpectrum)
cumulativePower = cumtrapz(frequency, powerSpectrum);
halfPower = cumulativePower(end) / 2;
[~, medianIdx] = min(abs(cumulativePower - halfPower));
medianFrequency = frequency(medianIdx);
end
