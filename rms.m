%% Compare PRE and POST plateau RMS for VM and VL
% Select the PRE and POST files from one participant. RMS is calculated
% only between plateau_start and plateau_stop in each file.

%% Phase 1: Select and validate a matched PRE/POST pair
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

%% Phase 2: Calculate plateau RMS
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'myfuncs'));

preResults = calculateConditionRMS(preData, 'PRE', preName);
postResults = calculateConditionRMS(postData, 'POST', postName);

%% Phase 3: Plot PRE and POST separately, each containing VM and VL
plotConditionRMS(preResults);
plotConditionRMS(postResults);

%% Phase 4: Print and save channel-level RMS results
rmsSummary = [preResults.summary; postResults.summary];
disp(rmsSummary);

participant = participantName(preName);
outputFile = fullfile(prePath, [char(participant) '_pre_post_plateau_RMS.mat']);
save(outputFile, 'preResults', 'postResults', 'rmsSummary', '-v7.3');
fprintf('Saved PRE/POST plateau RMS results to:\n%s\n', outputFile);

%% Helper 1: Validate required variables and plateau markers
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

%% Helper 2: Ensure selected files belong to the same participant
function validateMatchedParticipant(preName, postName)
if participantName(preName) ~= participantName(postName)
    error('PRE and POST files must belong to the same participant.');
end
end

function name = participantName(fileName)
name = string(regexprep(fileName, '_(pre|post)fatigue\.mat$', '', 'ignorecase'));
end

%% Helper 3: Calculate one condition
function results = calculateConditionRMS(data, conditionName, fileName)
fs = data.fsamp;
plateauRange = round([data.plateau_start, data.plateau_stop]);
windowSamples = round(fs);

results = struct();
results.condition = conditionName;
results.sourceFile = fileName;
results.fsamp = fs;
results.plateauSampleRange = plateauRange;
results.plateauTimeRangeSeconds = (plateauRange - 1) / fs;

[results.VM.preprocessed, results.VM.rms, results.VM.meanTrace, vmSummary] = ...
    calculateMuscleRMS(data.EMG_VM, fs, windowSamples, plateauRange, ...
    conditionName, 'VM');
[results.VL.preprocessed, results.VL.rms, results.VL.meanTrace, vlSummary] = ...
    calculateMuscleRMS(data.EMG_VL, fs, windowSamples, plateauRange, ...
    conditionName, 'VL');

results.summary = [vmSummary; vlSummary];
end

%% Helper 4: Calculate channel and mean RMS within one plateau
function [preprocessedCells, rmsCells, averageTrace, summary] = ...
        calculateMuscleRMS(emgArray, fs, windowSamples, plateauRange, ...
        conditionName, muscleName)
preprocessedCells = cell(size(emgArray));
rmsCells = cell(size(emgArray));
summary = table();

for rowIdx = 1:size(emgArray, 1)
    for colIdx = 1:size(emgArray, 2)
        if rowIdx == 1 && colIdx == 1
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

%% Helper 5: Plot VM and VL together for one condition
function plotConditionRMS(results)
figure('Color', 'w', 'Position', [50 50 1500 750]);
layout = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

vmAxes = nexttile(layout);
plotMuscleRMS(vmAxes, results.VM.rms, results.VM.meanTrace, 'VM');

vlAxes = nexttile(layout);
plotMuscleRMS(vlAxes, results.VL.rms, results.VL.meanTrace, 'VL');

linkaxes([vmAxes, vlAxes], 'xy');
sgtitle(layout, sprintf('%s plateau RMS: %s', ...
    results.condition, strrep(results.sourceFile, '_', '\_')));
end

function plotMuscleRMS(axesHandle, rmsCells, averageRMS, muscleName)
channelSignals = rmsCells(:);
channelSignals = channelSignals(2:end);
traceColors = turbo(numel(channelSignals));
hold(axesHandle, 'on');

for channelIdx = 1:numel(channelSignals)
    rmsValues = channelSignals{channelIdx};
    if isempty(rmsValues)
        continue;
    end
    plot(axesHandle, (1:numel(rmsValues))', rmsValues, ...
        'Color', traceColors(channelIdx, :), 'LineWidth', 1);
end

plot(axesHandle, (1:numel(averageRMS))', averageRMS, ...
    'k', 'LineWidth', 3, 'DisplayName', 'Mean RMS');
hold(axesHandle, 'off');
grid(axesHandle, 'on');
xlabel(axesHandle, 'Plateau time window (s)');
ylabel(axesHandle, 'RMS amplitude');
title(axesHandle, [muscleName ' channel RMS and mean']);
end
