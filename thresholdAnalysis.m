%% Analyze group recruitment thresholds
% comparison of Recruitment threshold in pre and post fatigue.
% Script selects participant *_combined.mat files.

%% Prepare the MATLAB session
close all;
clc;
clear;

%% Find all combined files in the root folder
scriptFolder = fileparts(mfilename('fullpath'));
selectedPath = scriptFolder;

selectedFiles = dir(fullfile(selectedPath, '*combined.mat')); % all combined files

%initialise empty threshold variables
nParticipants = numel(selectedFiles);
participant = strings(nParticipants, 1);
meanPreThreshold = NaN(nParticipants, 1);
meanPostThreshold = NaN(nParticipants, 1);
preThresholdCells = cell(nParticipants, 1);
postThresholdCells = cell(nParticipants, 1);

%% Calculate the combined VM/VL mean for each participant
for fileIdx = 1:nParticipants % loops through participants
    inputFile = fullfile(selectedPath, selectedFiles(fileIdx).name); % Combine folder and filename
    data = load(inputFile); % Load all values into a data structure

    force = data.force(:);
    fs = data.fsamp;
    splitSample =data.split_sample;
    forceFiltered = lowpassForce(force, fs); % Remove high-frequency force noise

    vmThresholds = calcThreshold(data.MUPulses_VM, forceFiltered, splitSample);
    vlThresholds = calcThreshold(data.MUPulses_VL, forceFiltered, splitSample);
    combinedThresholds = [vmThresholds; vlThresholds];

    [~, participantName] = fileparts(selectedFiles(fileIdx).name);
    participant(fileIdx) = erase(participantName, '_combined');
    preThresholds = combinedThresholds(:, 1);
    postThresholds = combinedThresholds(:, 2);
    preThresholds = preThresholds(~isnan(preThresholds));
    postThresholds = postThresholds(~isnan(postThresholds));

    preThresholdCells{fileIdx} = preThresholds;
    postThresholdCells{fileIdx} = postThresholds;
    meanPreThreshold(fileIdx) = mean(preThresholds, 'omitnan');
    meanPostThreshold(fileIdx) = mean(postThresholds, 'omitnan');
end

%% Display participant means
participantMeans = table( ...
    participant, meanPreThreshold, meanPostThreshold, ...
    meanPostThreshold - meanPreThreshold, ...
    'VariableNames', {'Participant', 'MeanPreThreshold', ...
    'MeanPostThreshold', 'MeanChange'});

disp(participantMeans);

%% Plot participant recruitment threshold distributions
figure('Color', 'w', 'Position', [100 100 900 550]);
axesHandle = axes;
hold(axesHandle, 'on');

preColor = [0.0000 0.4470 0.7410];
postColor = [0.8500 0.3250 0.0980];
prePlotValues = cell(nParticipants, 1);
prePlotGroups = cell(nParticipants, 1);
postPlotValues = cell(nParticipants, 1);
postPlotGroups = cell(nParticipants, 1);

for participantIdx = 1:nParticipants
    prePosition = (participantIdx - 1) * 3 + 1;
    postPosition = prePosition + 1;

    preThresholds = preThresholdCells{participantIdx};
    postThresholds = postThresholdCells{participantIdx};
    prePlotValues{participantIdx} = preThresholds;
    postPlotValues{participantIdx} = postThresholds;
    prePlotGroups{participantIdx} = ...
        repmat(prePosition, numel(preThresholds), 1);
    postPlotGroups{participantIdx} = ...
        repmat(postPosition, numel(postThresholds), 1);
end

prePlotValues = vertcat(prePlotValues{:});
postPlotValues = vertcat(postPlotValues{:});
prePlotGroups = vertcat(prePlotGroups{:});
postPlotGroups = vertcat(postPlotGroups{:});

preBox = boxchart(axesHandle, prePlotGroups, prePlotValues, ...
    'BoxFaceColor', preColor, 'MarkerStyle', '.', ...
    'MarkerColor', preColor);
postBox = boxchart(axesHandle, postPlotGroups, postPlotValues, ...
    'BoxFaceColor', postColor, 'MarkerStyle', '.', ...
    'MarkerColor', postColor);

for participantIdx = 1:nParticipants
    prePosition = (participantIdx - 1) * 3 + 1;
    postPosition = prePosition + 1;

    plot(axesHandle, [prePosition postPosition], ...
        [meanPreThreshold(participantIdx) meanPostThreshold(participantIdx)], ...
        'k-', 'LineWidth', 1.5);
    plot(axesHandle, prePosition, meanPreThreshold(participantIdx), ...
        'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    plot(axesHandle, postPosition, meanPostThreshold(participantIdx), ...
        'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
end

grid(axesHandle, 'on');
xlim(axesHandle, [0, nParticipants * 3]);
xticks(axesHandle, (1:nParticipants) * 3 - 1.5);
xticklabels(axesHandle, cellstr(participant));
ylabel(axesHandle, 'Recruitment threshold (%MVC)');
title(axesHandle, 'Recruitment threshold box chart');
meanLegend = plot(axesHandle, NaN, NaN, 'ko-', 'MarkerFaceColor', 'k', ...
    'LineWidth', 1.5);
legend([preBox postBox meanLegend], {'PRE', 'POST', 'Mean'}, ...
    'Location', 'best');
hold(axesHandle, 'off');

%% Plot participant mean PRE/POST changes
figure('Color', 'w', 'Position', [150 150 700 550]);
hold on;

participantColors = lines(nParticipants);
participantLines = gobjects(nParticipants, 1);

for participantIdx = 1:nParticipants
    participantLines(participantIdx) = plot([1 2], ...
        [meanPreThreshold(participantIdx), meanPostThreshold(participantIdx)], ...
        'o-', 'Color', participantColors(participantIdx, :), ...
        'LineWidth', 2, 'MarkerSize', 8, ...
        'MarkerFaceColor', participantColors(participantIdx, :));
end

hold off;
grid on;
xlim([0.75 2.25]);
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Mean recruitment threshold (%MVC)');
title('Participant mean recruitment thresholds');
legend(participantLines, cellstr(participant), 'Location', 'best', ...
    'Interpreter', 'none');

%% Low-pass filter the force signal
function forceFiltered = lowpassForce(force, fs)
    cutoffHz = 10;
    [b, a] = butter(2, cutoffHz / (fs / 2), 'low'); % Second-order Butterworth filter
    forceFiltered = filtfilt(b, a, force); % Remove phase delay
end

%% Calculate PRE and POST thresholds for one muscle
function thresholds = calcThreshold(MUPulses, forceFiltered, splitSample)
    nMUs = numel(MUPulses); % Number of motor units
    % Initialize empty PRE and POST thresholds
    thresholds = NaN(nMUs, 2);

    for muIdx = 1:nMUs
        pulses = round(MUPulses{muIdx}(:));
        pulses = pulses(pulses >= 1 & pulses <= numel(forceFiltered));
        prePulses = pulses(pulses < splitSample);
        postPulses = pulses(pulses >= splitSample);

        prePulse = firstOrNaN(prePulses); % First PRE discharge
        postPulse = firstOrNaN(postPulses); % First POST discharge

        if ~isnan(prePulse)
            thresholds(muIdx, 1) = forceFiltered(prePulse);
        end

        if ~isnan(postPulse)
            thresholds(muIdx, 2) = forceFiltered(postPulse);
        end
    end
end

function value = firstOrNaN(values) %find first spike. NaN if not available in post fatige.
    if isempty(values)
        value = NaN;
    else
        value = values(1);
    end
end
