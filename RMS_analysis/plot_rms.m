%% Compare PRE and POST plateau RMS for VM and VL
% Select the PRE and POST files from one participant.
% RMS is calculated only between plateau_start and plateau_stop in each file.

close all
clc 
clear
%% USER SETTINGS
saveResults = false;    % true = save the result MAT file, false = do not save
windowDuration = 1;    % RMS window duration in seconds
badChannelsVM = [64];    % VM channel numbers to exclude, for example [12 54]
badChannelsVL = [19 7 8];    % VL channel numbers to exclude, for example [8 21]



%% Validate user settings
if ~isscalar(saveResults) || ...
        ~(islogical(saveResults) || (isnumeric(saveResults) && ismember(saveResults, [0 1])))
    error('saveResults must be true or false.');
end
saveResults = logical(saveResults);

if ~isnumeric(windowDuration) || ~isscalar(windowDuration) || ...
        ~isfinite(windowDuration) || windowDuration <= 0
    error('windowDuration must be one positive finite number in seconds.');
end

validateBadChannels(badChannelsVM, 'badChannelsVM');
validateBadChannels(badChannelsVL, 'badChannelsVL');

%% Select and validate a matched PRE/POST pair
if ~exist('preFile', 'var') || ~exist('postFile', 'var')
    [preName, prePath] = uigetfile('*prefatigue.mat', 'Select participant PRE file');
    if isequal(preName, 0)
        disp('No PRE file selected.');
        return;
    end

    [postName, postPath] = uigetfile('*postfatigue.mat', 'Select matching participant POST file');
    if isequal(postName, 0)
        disp('No POST file selected.');
        return;
    end

    preFile = fullfile(prePath, preName);
    postFile = fullfile(postPath, postName);
else
    [prePath, preBase, preExtension] = fileparts(preFile);
    [~, postBase, postExtension] = fileparts(postFile);
    preName = [preBase preExtension];
    postName = [postBase postExtension];
end
validateMatchedParticipant(preName, postName);

preData = load(preFile);
postData = load(postFile);
validateInputData(preData, preFile);
validateInputData(postData, postFile);

%% Calculate plateau RMS

preResults = calculateConditionRMS(preData, 'PRE', preName, ...
    badChannelsVM, badChannelsVL, windowDuration);
postResults = calculateConditionRMS(postData, 'POST', postName, ...
    badChannelsVM, badChannelsVL, windowDuration);

%% Phase 3: Plot PRE and POST together for VM and VL
plotPrePostRMS(preResults, postResults);
plotMeanRMSComparison(preResults, postResults);

%% Print and save channel-level RMS results
rmsSummary = [preResults.summary; postResults.summary];
disp(rmsSummary);

participant = participantName(preName);
outputFile = fullfile(prePath, [char(participant) '_pre_post_plateau_RMS.mat']);
if saveResults
    save(outputFile, 'preResults', 'postResults', 'rmsSummary', ...
        'badChannelsVM', 'badChannelsVL', 'windowDuration', '-v7.3');
    fprintf('Saved PRE/POST plateau RMS results to:\n%s\n', outputFile);
else
    disp('Results were not saved (saveResults is false).');
end

%% Validate required variables and plateau markers
function validateInputData(data, inputFile)
requiredVars = {'EMG_VM', 'EMG_VL', 'fsamp', 'plateau_start', 'plateau_stop'};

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

if ~isscalar(data.plateau_start) || ~isscalar(data.plateau_stop) || ...
        data.plateau_start < 1 || data.plateau_stop <= data.plateau_start
    error('Invalid plateau_start or plateau_stop in %s.', inputFile);
end
end

%% Ensure selected files belong to the same participant
function validateMatchedParticipant(preName, postName)
if participantName(preName) ~= participantName(postName)
    error('PRE and POST files must belong to the same participant.');
end
end

function name = participantName(fileName)
name = string(regexprep(fileName, '_(pre|post)fatigue\.mat$', '', 'ignorecase'));
end

function validateBadChannels(badChannels, variableName)
if ~isnumeric(badChannels) || (~isempty(badChannels) && ~isvector(badChannels)) || ...
        any(~isfinite(badChannels(:))) || any(badChannels(:) ~= round(badChannels(:))) || ...
        any(badChannels(:) < 1 | badChannels(:) > 64)
    error('%s must contain integer channel numbers from 1 to 64.', ...
        variableName);
end
end

function gridPositions = channelNumbersToGrid(channelNumbers)
% Channel 1 follows the unused (1,1) cell in MATLAB column-major order.
linearIndices = channelNumbers(:) + 1;
[gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
gridPositions = [gridRows, gridColumns];
end

%% Calculate one condition
function results = calculateConditionRMS(data, conditionName, fileName, ...
        badChannelsVM, badChannelsVL, windowDuration)
fs = data.fsamp;
plateauRange = round([data.plateau_start, data.plateau_stop]);
windowSamples = round(windowDuration * fs);
if windowSamples < 1
    error('windowDuration is shorter than one sample at fsamp = %g Hz.', fs);
end

results = struct();
results.condition = conditionName;
results.sourceFile = fileName;
results.fsamp = fs;
results.windowDurationSeconds = windowDuration;
results.windowSamples = windowSamples;
results.plateauSampleRange = plateauRange;
results.plateauTimeRangeSeconds = (plateauRange - 1) / fs;
results.badChannelsVM = badChannelsVM;
results.badChannelsVL = badChannelsVL;
results.badChannelGridPositionsVM = channelNumbersToGrid(badChannelsVM);
results.badChannelGridPositionsVL = channelNumbersToGrid(badChannelsVL);

[results.VM.preprocessed, results.VM.rms, results.VM.meanTrace, vmSummary] = ...
    calculateMuscleRMS(data.EMG_VM, fs, windowSamples, plateauRange, ...
    conditionName, 'VM', results.badChannelGridPositionsVM);
[results.VL.preprocessed, results.VL.rms, results.VL.meanTrace, vlSummary] = ...
    calculateMuscleRMS(data.EMG_VL, fs, windowSamples, plateauRange, ...
    conditionName, 'VL', results.badChannelGridPositionsVL);

results.summary = [vmSummary; vlSummary];
end

%% Calculate channel and mean RMS within one plateau
function [preprocessedCells, rmsCells, averageTrace, summary] = ...
        calculateMuscleRMS(emgArray, fs, windowSamples, plateauRange, ...
        conditionName, muscleName, badChannels)
preprocessedCells = cell(size(emgArray));
rmsCells = cell(size(emgArray));
summary = table();

for rowIdx = 1:size(emgArray, 1)
    for colIdx = 1:size(emgArray, 2)
        if rowIdx == 1 && colIdx == 1
            continue;
        end
        if ismember([rowIdx, colIdx], badChannels, 'rows')
            continue;
        end

        emg = emgArray{rowIdx, colIdx};
        if isempty(emg) || all(isnan(emg(:)))
            continue;
        end

        emg = emg(:)';
        stopSample = min(plateauRange(2), numel(emg));
        if plateauRange(1) >= stopSample
            continue;
        end
        emg = emg(plateauRange(1):stopSample);
        emg = emg - mean(emg, 'omitnan');
        emg = adaptiveNotchFilter(emg, fs);
        emg = bandpassignals(emg, fs, 1);
        preprocessedCells{rowIdx, colIdx} = emg;

        nWindows = floor(numel(emg) / windowSamples);
        rmsValues = NaN(nWindows, 1);
        for windowIdx = 1:nWindows
            sampleRange = (windowIdx - 1) * windowSamples + 1:windowIdx * windowSamples;
            rmsValues(windowIdx) = sqrt(mean(emg(sampleRange).^2, 'omitnan'));
        end
        rmsCells{rowIdx, colIdx} = rmsValues;

        newRow = table(string(conditionName), string(muscleName), ...
            rowIdx, colIdx, mean(rmsValues, 'omitnan'), ...
            'VariableNames', {'Condition', 'Muscle', 'GridRow', ...
            'GridColumn', 'MeanPlateauRMS'});
        summary = [summary; newRow]; %#ok<AGROW>
    end
end

validRMS = rmsCells(~cellfun(@isempty, rmsCells));
if isempty(validRMS)
    error('No usable %s channels were found in the %s plateau.', ...
        muscleName, conditionName);
end

maxWindows = max(cellfun(@numel, validRMS));
rmsMatrix = NaN(maxWindows, numel(validRMS));
for channelIdx = 1:numel(validRMS)
    rmsMatrix(1:numel(validRMS{channelIdx}), channelIdx) = validRMS{channelIdx};
end
averageTrace = mean(rmsMatrix, 2, 'omitnan');
end

%% Plot PRE and POST together for VM and VL
function plotPrePostRMS(preResults, postResults)
figure('Color', 'w', 'Position', [50 50 1500 900]);
layout = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

preVMAxes = nexttile(layout);
plotMuscleRMS(preVMAxes, preResults.VM.rms, preResults.VM.meanTrace, ...
    'PRE VM', preResults.windowDurationSeconds);

preVLAxes = nexttile(layout);
plotMuscleRMS(preVLAxes, preResults.VL.rms, preResults.VL.meanTrace, ...
    'PRE VL', preResults.windowDurationSeconds);

postVMAxes = nexttile(layout);
plotMuscleRMS(postVMAxes, postResults.VM.rms, postResults.VM.meanTrace, ...
    'POST VM', postResults.windowDurationSeconds);

postVLAxes = nexttile(layout);
plotMuscleRMS(postVLAxes, postResults.VL.rms, postResults.VL.meanTrace, ...
    'POST VL', postResults.windowDurationSeconds);

linkaxes([preVMAxes, preVLAxes, postVMAxes, postVLAxes], 'xy');
sgtitle(layout, sprintf('PRE and POST plateau RMS: %s', ...
    regexprep(preResults.sourceFile, '_prefatigue\.mat$', '', 'ignorecase')));
end

%% Plot all four mean RMS traces together
function plotMeanRMSComparison(preResults, postResults)
figure('Color', 'w', 'Position', [100 100 1000 600]);
axesHandle = axes();
hold(axesHandle, 'on');

traceData = {preResults.VM.meanTrace, preResults.VL.meanTrace, ...
    postResults.VM.meanTrace, postResults.VL.meanTrace};
windowDurations = [preResults.windowDurationSeconds, ...
    preResults.windowDurationSeconds, postResults.windowDurationSeconds, ...
    postResults.windowDurationSeconds];
traceLabels = {'PRE VM', 'PRE VL', 'POST VM', 'POST VL'};
traceColors = [0.00 0.45 0.74; 0.85 0.33 0.10; ...
    0.00 0.45 0.74; 0.85 0.33 0.10];
lineStyles = {':', ':', '-', '-'};
lineWidths = [2, 2, 3.5, 3.5];

for traceIdx = 1:numel(traceData)
    meanTrace = traceData{traceIdx};
    time = (1:numel(meanTrace))' * windowDurations(traceIdx);
    plot(axesHandle, time, meanTrace, 'Color', traceColors(traceIdx, :), ...
        'LineStyle', lineStyles{traceIdx}, 'LineWidth', lineWidths(traceIdx), ...
        'DisplayName', traceLabels{traceIdx});
end

hold(axesHandle, 'off');
grid(axesHandle, 'on');
xlabel(axesHandle, 'Plateau time (s)');
ylabel(axesHandle, 'Mean RMS amplitude');
ylim(axesHandle, [0 .25]);
title(axesHandle, 'Mean RMS comparison');
legend(axesHandle, 'Location', 'best');
end

function plotMuscleRMS(axesHandle, rmsCells, averageRMS, muscleName, windowDuration)
channelSignals = rmsCells(:);
channelSignals = channelSignals(2:end);
traceColors = turbo(numel(channelSignals));
hold(axesHandle, 'on');

for channelIdx = 1:numel(channelSignals)
    rmsValues = channelSignals{channelIdx};
    if isempty(rmsValues)
        continue;
    end
    plot(axesHandle, (1:numel(rmsValues))' * windowDuration, rmsValues, ...
        'Color', traceColors(channelIdx, :), 'LineWidth', 1);
end

plot(axesHandle, (1:numel(averageRMS))' * windowDuration, averageRMS, ...
    'k', 'LineWidth', 3, 'DisplayName', 'Mean RMS');
hold(axesHandle, 'off');
grid(axesHandle, 'on');
xlabel(axesHandle, 'Plateau time (s)');
ylabel(axesHandle, 'RMS amplitude');
ylim(axesHandle, [0 .25]);
title(axesHandle, [muscleName ' channel RMS and mean']);
end
