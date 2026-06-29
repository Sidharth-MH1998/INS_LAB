%% Analyze group recruitment OR derecruitment thresholds
% Set analyzeRecruitment below:
%   true  = recruitment threshold (force at the first MU discharge)
%   false = derecruitment threshold (force at the last MU discharge)
%
% Select multiple participant *_combined.mat files. The script calculates
% one combined VM/VL PRE and POST mean for each participant and plots all
% participant means.

%% USER SETTING: choose the threshold analysis

analyzeRecruitment = false; % true = recruitment, false = derecruitment

%% USER SETTING: choose whether to save the result MAT file

saveResults = false; % true = save results, false = do not save results

%% Prepare the MATLAB session
close all;
clc;

if ~islogical(analyzeRecruitment) || ~isscalar(analyzeRecruitment)
    error('analyzeRecruitment must be one logical value: true or false.'); % Must be one logical value
end

if ~islogical(saveResults) || ~isscalar(saveResults)
    error('saveResults must be one logical value: true or false.'); % Must be one logical value
end

if analyzeRecruitment
    analysisName = 'recruitment';
else
    analysisName = 'derecruitment';
end

%% Select multiple participant combined files
[selectedFiles, selectedPath] = uigetfile( ...
    {'*_combined.mat', 'Combined MAT files (*_combined.mat)'}, ...
    ['Select combined files for group ' analysisName ' analysis'], ...
    'MultiSelect', 'on');  %multiple files selected

if isequal(selectedFiles, 0)
    disp('No files selected.');
    return;
end

if ischar(selectedFiles)
    selectedFiles = {selectedFiles};
end


%initialise empty threshold variables
nParticipants = numel(selectedFiles);
participant = strings(nParticipants, 1);
meanPreThreshold = NaN(nParticipants, 1);
meanPostThreshold = NaN(nParticipants, 1);

%% Calculate the combined VM/VL mean for each participant
for fileIdx = 1:nParticipants % loops through participants
    inputFile = fullfile(selectedPath, selectedFiles{fileIdx}); % Combine folder and filename
    data = load(inputFile); % Load all values into a data structure
    validateInputData(data, inputFile);

    force = data.force(:);
    fs = data.fsamp;
    splitSample = round(data.split_sample);
    forceFiltered = lowpassForce(force, fs); % Remove high-frequency force noise

    if splitSample > numel(forceFiltered)
        error('split_sample (%d) exceeds the force length (%d) in %s.', ...
            splitSample, numel(forceFiltered), inputFile);
    end

    vmThresholds = calculateThresholds( ...
        data.MUPulses_VM, forceFiltered, splitSample, analyzeRecruitment);
    vlThresholds = calculateThresholds( ...
        data.MUPulses_VL, forceFiltered, splitSample, analyzeRecruitment);
    combinedThresholds = [vmThresholds; vlThresholds];

    [~, participantName] = fileparts(selectedFiles{fileIdx});
    participant(fileIdx) = erase(participantName, '_combined');
    meanPreThreshold(fileIdx) = mean(combinedThresholds(:, 1), 'omitnan');
    meanPostThreshold(fileIdx) = mean(combinedThresholds(:, 2), 'omitnan');
end

%% Save and display participant means
participantMeans = table( ...
    participant, meanPreThreshold, meanPostThreshold, ...
    meanPostThreshold - meanPreThreshold, ...
    'VariableNames', {'Participant', 'MeanPreThreshold', ...
    'MeanPostThreshold', 'MeanChange'});

disp(participantMeans);

if saveResults
    scriptFolder = fileparts(mfilename('fullpath'));
    outputFile = fullfile(scriptFolder, ...
        ['group_mean_' analysisName '_thresholds.mat']);
    save(outputFile, 'participantMeans', 'analysisName', ...
        'analyzeRecruitment', 'selectedFiles', 'selectedPath');
    fprintf('%s group threshold results saved to:\n%s\n', ...
        upperFirst(analysisName), outputFile);
else
    fprintf('%s group threshold results were not saved.\n', ...
        upperFirst(analysisName));
end

%% Plot all participant means together
figure('Color', 'w', 'Position', [100 100 700 550]);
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
ylabel(['Mean ' upperFirst(analysisName) ' threshold (%MVC)']);
title(['Participant mean ' analysisName ' thresholds']);
legend(participantLines, cellstr(participant), 'Location', 'best', ...
    'Interpreter', 'none');

%% Validate required input variables
function validateInputData(data, inputFile)
    requiredVars = {'MUPulses_VM', 'MUPulses_VL', 'force', 'fsamp', 'split_sample'};

    for varIdx = 1:numel(requiredVars)
        if ~isfield(data, requiredVars{varIdx})
            error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
        end
    end

    if ~isnumeric(data.fsamp) || ~isscalar(data.fsamp) || ...
            ~isfinite(data.fsamp) || data.fsamp <= 20
        error('"fsamp" in %s must be one finite numeric value greater than 20 Hz.', ...
            inputFile);
    end

    if ~isnumeric(data.split_sample) || ~isscalar(data.split_sample) || ...
            ~isfinite(data.split_sample) || data.split_sample < 2
        error('"split_sample" in %s must be one finite numeric sample index greater than 1.', ...
            inputFile);
    end
end

%% Low-pass filter the force signal
function forceFiltered = lowpassForce(force, fs)
    cutoffHz = 10;
    [b, a] = butter(2, cutoffHz / (fs / 2), 'low'); % Second-order Butterworth filter
    forceFiltered = filtfilt(b, a, force); % Remove phase delay
end

%% Calculate PRE and POST thresholds for one muscle
function thresholds = calculateThresholds( ...
        MUPulses, forceFiltered, splitSample, analyzeRecruitment)
    nMUs = numel(MUPulses); % Number of motor units
    % Initialize empty PRE and POST thresholds
    thresholds = NaN(nMUs, 2);

    for muIdx = 1:nMUs
        pulses = round(MUPulses{muIdx}(:));
        pulses = pulses(pulses >= 1 & pulses <= numel(forceFiltered));
        prePulses = pulses(pulses < splitSample);
        postPulses = pulses(pulses >= splitSample);

        % Select the first discharge for recruitment or last for derecruitment
        if analyzeRecruitment
            prePulse = firstOrNaN(prePulses);
            postPulse = firstOrNaN(postPulses);
        else
            prePulse = lastOrNaN(prePulses);
            postPulse = lastOrNaN(postPulses);
        end

        if ~isnan(prePulse)
            thresholds(muIdx, 1) = forceFiltered(prePulse);
        end

        if ~isnan(postPulse)
            thresholds(muIdx, 2) = forceFiltered(postPulse);
        end
    end
end

function value = firstOrNaN(values)
    if isempty(values)
        value = NaN;
    else
        value = values(1);
    end
end

function value = lastOrNaN(values)
    if isempty(values)
        value = NaN;
    else
        value = values(end);
    end
end

function text = upperFirst(text) % Convert the first letter to uppercase
    text(1) = upper(text(1));
end
