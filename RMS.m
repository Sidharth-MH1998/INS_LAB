%% PRE/POST plateau RMS analysis for VM and VL
% Finds all prefatigue.mat and postfatigue.mat files in this folder.
% For each participant, RMS is calculated over the plateau.


%% Prepare the MATLAB session
clearvars;
close all;
clc;

%% User settings
fs = 2048;
badchan = struct( ...
    'Participant', {'P01', 'P02', 'P03'}, ...
    'VM', {[4 5 7 26 28 32 34 39 52 54 57 58 59 60 64], [17 18 32 33 44 45 46 51 64], 64}, ...
    'VL', {24, [19 34 ], [7 19]});

%% Find all PRE and POST files in the root folder
scriptFolder = fileparts(mfilename('fullpath'));
selectedPath = scriptFolder;

preFiles = dir(fullfile(selectedPath, '*prefatigue.mat')); % all pre-fatigue files
nParticipants = numel(preFiles);

dataSummary = table();

for participantIdx = 1:nParticipants
    preFileName = preFiles(participantIdx).name;
    participantName = erase(preFileName, '_prefatigue.mat'); %ex P01
    postFileName = [participantName '_postfatigue.mat'];
    participant = string(participantName);
 
    %load pre and post file
    preFile = fullfile(selectedPath, preFileName);
    postFile = fullfile(selectedPath, postFileName);
    preData = load(preFile);
    postData = load(postFile);
    
    %find bad channels from struct
    [badchanVM, badchanVL] = participantBadchan(participant, badchan);
    
    %trim only platue
    prePlateauRange = [preData.plateau_start, preData.plateau_stop];
    postPlateauRange =[postData.plateau_start, postData.plateau_stop];

    preVM = calcPlateauRMS(preData.EMG_VM, fs, prePlateauRange, badchanVM);
    postVM = calcPlateauRMS(postData.EMG_VM, fs, postPlateauRange, badchanVM);
    preVL = calcPlateauRMS(preData.EMG_VL, fs, prePlateauRange, badchanVL);
    postVL = calcPlateauRMS(postData.EMG_VL, fs, postPlateauRange, badchanVL);

    dataSummary = [dataSummary; ...
        createOverallRow(participant, "VM", preVM, postVM); ...
        createOverallRow(participant, "VL", preVL, postVL)]; %#ok<AGROW>
end

disp(dataSummary);

plotOverallComparison(dataSummary);


%% Get bad channels for one participant
function [badchanVM, badchanVL] = participantBadchan( participant, badchan)
    configParticipants = string({badchan.Participant});
    configIdx = find(configParticipants == participant, 1);

    badchanVM = badchan(configIdx).VM;
    badchanVL = badchan(configIdx).VL;
end


%% Convert channel numbers to 13 x 5 grid positions
function gridPositions = channelNumbersToGrid(channelNumbers)
    linearIndices = channelNumbers(:) + 1;
    [gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
    gridPositions = [gridRows, gridColumns];
end

%% Calculate one RMS value per channel over the plateau
function rmsMap = calcPlateauRMS(emgArray, fs, plateauRange, badChannels)
    %find band badchan grid position
    badGridPositions = channelNumbersToGrid(badChannels);
    %initialise
    rmsMap = NaN(size(emgArray));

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

            emg = emg(plateauRange(1):plateauRange(2));  %trim platue
            emg = emg - mean(emg, 'omitnan'); %remove dc offset
            emg = adaptiveNotchFilter(emg, fs); %notch filter
            emg = bandpassignals(emg, fs); %BPF

            rmsMap(rowIdx, colIdx) = sqrt(mean(emg.^2, 'omitnan')); %RMS 
        end
    end
end

%% Create participant/muscle-level RMS change row
function row = createOverallRow(participant, muscleName, preRmsMap, postRmsMap)
    preOverall = mean(preRmsMap(:), 'omitnan');
    postOverall = mean(postRmsMap(:), 'omitnan');
    change = postOverall - preOverall;
    percentChange = 100 * change / preOverall;

    row = table(participant, muscleName, preOverall, postOverall, change, ...
        percentChange, 'VariableNames', {'Participant', 'Muscle', ...
        'PreOverallRMS', 'PostOverallRMS', 'AbsoluteChange', ...
        'PercentChange'});
end

%% Plot overall VM and VL PRE/POST RMS comparison for all participants
function plotOverallComparison(dataSummary)
    participants = unique(dataSummary.Participant, 'stable');
    muscles = ["VM", "VL"];
    muscleTitles = ["Vastus Medialis", "Vastus Lateralis"];

    for muscleIdx = 1:numel(muscles)
        muscleName = muscles(muscleIdx);
        muscleTitle = muscleTitles(muscleIdx);
        preValues = NaN(numel(participants), 1);
        postValues = NaN(numel(participants), 1);

        for participantIdx = 1:numel(participants)
            rowMask = dataSummary.Participant == participants(participantIdx) & ...
                dataSummary.Muscle == muscleName;
            rowIdx = find(rowMask, 1);

            preValues(participantIdx) = dataSummary.PreOverallRMS(rowIdx);
            postValues(participantIdx) = dataSummary.PostOverallRMS(rowIdx);
        end

        figure('Name', muscleTitle, 'Color', 'w', 'Position', [150 150 700 500]);
        axesHandle = axes;
        bar(axesHandle, categorical(participants), [preValues, postValues]);
        grid(axesHandle, 'on');
        ylabel(axesHandle, 'Overall plateau RMS');
        ylim(axesHandle, [0 .18]);
        title(axesHandle, muscleTitle);
        legend(axesHandle, {'Pre-fatigue', 'Post-fatigue'}, 'Location', 'best');
    end
end
