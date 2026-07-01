%% Compare PRE-fatigue and POST-fatigue force CV for all participants
% Select the folder containing files named like:
%   P01_prefatigue.mat and P01_postfatigue.mat
%   P02_prefatigue.mat and P02_postfatigue.mat
%   P03_prefatigue.mat and P03_postfatigue.mat
%
% Each file must contain force, fsamp, plateau_start, and plateau_stop.

%% Prepare the MATLAB session
close all;
clc;

%% USER SETTING: choose whether to save the result MAT file
saveResults = false; % true = save results beside this script, false = do not save results

%% Use the project root folder containing participant files
scriptFolder = fileparts(mfilename('fullpath'));
selectedPath = fullfile(scriptFolder, '..');

if ~isfile(fullfile(selectedPath, 'P01_prefatigue.mat'))
    selectedPath = uigetdir(pwd, 'Select folder containing PRE/POST fatigue MAT files');

    if isequal(selectedPath, 0)
        disp('No folder selected.');
        return;
    end
end

preFiles = dir(fullfile(selectedPath, 'P*_prefatigue.mat')); %find pre-fatigue files

if isempty(preFiles)
    error('No files matching "P*_prefatigue.mat" were found in %s.', selectedPath);
end

%% Calculate PRE and POST CV for each participant

nParticipants = numel(preFiles);
participant = strings(nParticipants, 1);
preFile = strings(nParticipants, 1);
postFile = strings(nParticipants, 1);

%initilaise empty variables
preCV = NaN(nParticipants, 1);
postCV = NaN(nParticipants, 1);
preMeanForce = NaN(nParticipants, 1);
postMeanForce = NaN(nParticipants, 1);
preSDForce = NaN(nParticipants, 1);
postSDForce = NaN(nParticipants, 1);

for participantIdx = 1:nParticipants
    preFileName = preFiles(participantIdx).name;
    participantName = erase(preFileName, '_prefatigue.mat');
    postFileName = [participantName '_postfatigue.mat']; %finding post-fatigue file

    preInputFile = fullfile(selectedPath, preFileName);
    postInputFile = fullfile(selectedPath, postFileName);

    if ~isfile(postInputFile)
        error('Missing Post-fatigue file for %s: %s.', participantName, postInputFile);
    end

    preData = load(preInputFile);
    postData = load(postInputFile);
    %validate the variables
    validateInputData(preData, preInputFile);
    validateInputData(postData, postInputFile);

    %extract the platues
    preForceFiltered = extractFilteredPlateau(preData, preInputFile);
    postForceFiltered = extractFilteredPlateau(postData, postInputFile);

    participant(participantIdx) = participantName;
    preFile(participantIdx) = preFileName;
    postFile(participantIdx) = postFileName;

    preMeanForce(participantIdx) = mean(preForceFiltered, 'omitnan');
    postMeanForce(participantIdx) = mean(postForceFiltered, 'omitnan');
    preSDForce(participantIdx) = std(preForceFiltered, 'omitnan');
    postSDForce(participantIdx) = std(postForceFiltered, 'omitnan');
    preCV(participantIdx) = 100 * preSDForce(participantIdx) / preMeanForce(participantIdx);
    postCV(participantIdx) = 100 * postSDForce(participantIdx) / postMeanForce(participantIdx);
end

%% Save the participant CV changes
cvChange = postCV - preCV;

forceCVResults = table( ...
    participant,preMeanForce, postMeanForce,preCV, postCV, cvChange, ...
    'VariableNames', {'Participant','PreMeanForce', 'PostMeanForce','PreCV', 'PostCV', 'CVChange'});

if saveResults
    scriptFolder = fileparts(mfilename('fullpath'));
    outputFile = fullfile(scriptFolder, 'participant_force_cv_changes.mat');
    save(outputFile, 'forceCVResults');
    fprintf('Results saved to: %s\n', outputFile);
else
    disp('Results were not saved because saveResults is false.');
end

disp(forceCVResults);

%% Plot PRE-to-POST CV change for every participant
figure('Color', 'w', 'Position', [100 100 700 550]);
hold on;

participantColors = lines(nParticipants);
participantLines = gobjects(nParticipants, 1);

for participantIdx = 1:nParticipants
    participantLines(participantIdx) = plot([1 2], ...
        [preCV(participantIdx), postCV(participantIdx)], ...
        'o-', 'Color', participantColors(participantIdx, :), ...
        'LineWidth', 2, 'MarkerSize', 8, ...
        'MarkerFaceColor', participantColors(participantIdx, :));
end

hold off;
grid on;
xlim([0.75 2.25]);
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Force coefficient of variation (%)');
title('Participant PRE-to-POST force CV change');
legend(participantLines, cellstr(participant), 'Location', 'best', ...
    'Interpreter', 'none');

%% Validate required variables
function validateInputData(data, inputFile)
    requiredVars = {'force', 'fsamp', 'plateau_start', 'plateau_stop'};

    for varIdx = 1:numel(requiredVars)
        if ~isfield(data, requiredVars{varIdx})
            error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
        end
    end

    if ~isnumeric(data.plateau_start) || ~isscalar(data.plateau_start) || ...
            ~isnumeric(data.plateau_stop) || ~isscalar(data.plateau_stop)
        error('plateau_start and plateau_stop in %s must be finite numeric sample indices.', ...
            inputFile);
    end
end

%% Extract and filter one marked plateau
function forceFiltered = extractFilteredPlateau(data, inputFile)
    force = data.force(:);
    plateauStart = round(data.plateau_start);
    plateauStop = round(data.plateau_stop);

    if plateauStart < 1 || plateauStop > numel(force) || plateauStart >= plateauStop
        error('Invalid plateau_start or plateau_stop in %s.', inputFile);
    end

    forcePlateau = force(plateauStart:plateauStop);
    cutoffHz = 10;
    [b, a] = butter(5, cutoffHz / (data.fsamp / 2), 'low');
    forceFiltered = filtfilt(b, a, forcePlateau);
end
