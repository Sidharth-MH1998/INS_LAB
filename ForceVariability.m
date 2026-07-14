%% Compare PRE-fatigue and POST-fatigue force CV for all participants
% Automatically loads all PRE and POST files in the root folder.
% Each file must contain force, fsamp, plateau_start, and plateau_stop.

%% Prepare the MATLAB session
close all;
clc;
clear;

%% Find all PRE and POST files in the root folder
scriptFolder = fileparts(mfilename('fullpath'));
selectedPath = scriptFolder;

preFiles = dir(fullfile(selectedPath, '*prefatigue.mat')); % all pre-fatigue files
postFiles = dir(fullfile(selectedPath, '*postfatigue.mat')); % all post-fatigue files


%% Prepare result variables
nParticipants = numel(preFiles);

participant = strings(nParticipants, 1);
preFile = strings(nParticipants, 1);
postFile = strings(nParticipants, 1);
preMeanForce = NaN(nParticipants, 1);
postMeanForce = NaN(nParticipants, 1);
preSDForce = NaN(nParticipants, 1);
postSDForce = NaN(nParticipants, 1);
preCV = NaN(nParticipants, 1);
postCV = NaN(nParticipants, 1);

%% Load each PRE/POST pair and calculate force variability
for participantIdx = 1:nParticipants
    preFileName = preFiles(participantIdx).name;
    participantName = erase(preFileName, '_prefatigue.mat'); %ex P01
    postFileName = [participantName '_postfatigue.mat'];

    %load pre and post file
    preInputFile = fullfile(selectedPath, preFileName);
    postInputFile = fullfile(selectedPath, postFileName);
    preData = load(preInputFile);
    postData = load(postInputFile);
    
    %extract filtered force
    preForce = extractFilteredPlateau(preData);
    postForce = extractFilteredPlateau(postData);

    participant(participantIdx) = participantName;
    preFile(participantIdx) = preFileName;
    postFile(participantIdx) = postFileName;
     
    %calculate mean , sd and cv of filtered force.
    preMeanForce(participantIdx) = mean(preForce, 'omitnan');
    postMeanForce(participantIdx) = mean(postForce, 'omitnan');
    preSDForce(participantIdx) = std(preForce, 'omitnan');
    postSDForce(participantIdx) = std(postForce, 'omitnan');
    preCV(participantIdx) = 100 * preSDForce(participantIdx) / preMeanForce(participantIdx);
    postCV(participantIdx) = 100 * postSDForce(participantIdx) / postMeanForce(participantIdx);
end

%% display the results table
cvChange = postCV - preCV;

forceVariabilityResults = table(participant,preMeanForce, postMeanForce, preSDForce, postSDForce, ...
    preCV, postCV, cvChange, ...
    'VariableNames', {'Participant','PreMeanForce', 'PostMeanForce', 'PreSDForce', 'PostSDForce', ...
    'PreCV', 'PostCV', 'CVChange'});

disp(forceVariabilityResults);

%% Plot PRE and POST force variability
figure('Color', 'w');
hold on;

colors = lines(nParticipants);

for participantIdx = 1:nParticipants
    plot([1 2], [preCV(participantIdx) postCV(participantIdx)], ...
        'o-', 'Color', colors(participantIdx, :), ...
        'LineWidth', 2, 'MarkerFaceColor', colors(participantIdx, :));
end

hold off;
grid on;
xlim([0.75 2.25]);
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Force coefficient of variation (%)');
title('Force variability');
legend(cellstr(participant), 'Location', 'best');

%% Extract and filter platue 
function forceFiltered = extractFilteredPlateau(data)
force = data.force(:);
plateauStart = data.plateau_start;
plateauStop = data.plateau_stop;

forcePlateau = force(plateauStart:plateauStop);
cutoffHz = 10;
[b, a] = butter(5, cutoffHz / (data.fsamp / 2), 'low');  %butterworth filter
forceFiltered = filtfilt(b, a, forcePlateau);  %remove phase delay
end
