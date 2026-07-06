%% Batch PRE/POST plateau RMS analysis for VM and VL
% Finds all *_prefatigue.mat and *_postfatigue.mat files in this folder.
% For each matched participant, RMS is calculated only over the plateau.

clearvars;
close all;
clc;

%% User settings
projectRoot = fileparts(mfilename('fullpath'));
fs = 2048;
windowDuration = 1;

badChannelConfig = struct( ...
    'Participant', {'P01', 'P02', 'P03'}, ...
    'VM', {[4 5 7 26 28 32 34 39 52 54 57 58 59 60 64], [17 18 32 33 44 45 46 51 64], 64}, ...
    'VL', {[24], [19 34 ], [7 19]});

addpath(fullfile(projectRoot, 'myfuncs'));

%% Find matched PRE and POST files
preFiles = dir(fullfile(projectRoot, '*_prefatigue.mat'));
postFiles = dir(fullfile(projectRoot, '*_postfatigue.mat'));

if isempty(preFiles) || isempty(postFiles)
    error('No PRE/POST fatigue MAT files were found in %s.', projectRoot);
end

overallSummary = table();
individualSummary = table();

for preIdx = 1:numel(preFiles)
    preName = preFiles(preIdx).name;
    participant = participantName(preName);
    postName = participant + "_postfatigue.mat";
    postMatch = find(strcmp({postFiles.name}, postName), 1);

    if isempty(postMatch)
        warning('Skipping %s because no matching POST file was found.', preName);
        continue;
    end

    preFile = fullfile(projectRoot, preName);
    postFile = fullfile(projectRoot, postFiles(postMatch).name);

    preData = load(preFile);
    postData = load(postFile);
    validateInputData(preData, preFile);
    validateInputData(postData, postFile);

    [badChannelsVM, badChannelsVL] = badChannelsForParticipant( ...
        participant, badChannelConfig);

    prePlateauRange = round([preData.plateau_start, preData.plateau_stop]);
    postPlateauRange = round([postData.plateau_start, postData.plateau_stop]);

    preVM = calculatePlateauRMSData(preData.EMG_VM, fs, prePlateauRange, ...
        badChannelsVM, windowDuration);
    postVM = calculatePlateauRMSData(postData.EMG_VM, fs, postPlateauRange, ...
        badChannelsVM, windowDuration);
    preVL = calculatePlateauRMSData(preData.EMG_VL, fs, prePlateauRange, ...
        badChannelsVL, windowDuration);
    postVL = calculatePlateauRMSData(postData.EMG_VL, fs, postPlateauRange, ...
        badChannelsVL, windowDuration);

    overallSummary = [overallSummary; ...
        createOverallRow(participant, "VM", preVM.map, postVM.map); ...
        createOverallRow(participant, "VL", preVL.map, postVL.map)]; %#ok<AGROW>

    individualSummary = [individualSummary; ...
        createIndividualRows(participant, "VM", preVM.map, postVM.map); ...
        createIndividualRows(participant, "VL", preVL.map, postVL.map)]; %#ok<AGROW>

    plotMeanRMSComparison(participant, preVM, postVM, preVL, postVL, ...
        windowDuration);
end

if isempty(overallSummary)
    error('No matched PRE/POST participant files were analyzed.');
end

disp('Overall plateau RMS change');
disp(overallSummary);

disp('Individual channel plateau RMS change');
disp(individualSummary);

plotOverallVMVLComparison(overallSummary);

%% Validate required variables
function validateInputData(data, inputFile)
    requiredVars = {'EMG_VM', 'EMG_VL', 'plateau_start', 'plateau_stop'};

    for varIdx = 1:numel(requiredVars)
        if ~isfield(data, requiredVars{varIdx})
            error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
        end
    end

    for muscle = {'EMG_VM', 'EMG_VL'}
        muscleName = muscle{1};
        if ~iscell(data.(muscleName)) || ~isequal(size(data.(muscleName)), [13 5])
            error('%s in %s must be a 13 x 5 cell array.', muscleName, inputFile);
        end
    end
end

%% Extract participant name from file name
function participant = participantName(fileName)
    participant = string(regexprep(fileName, '_(pre|post)fatigue\.mat$', '', ...
        'ignorecase'));
end

%% Get bad channels for one participant
function [badChannelsVM, badChannelsVL] = badChannelsForParticipant( ...
        participant, badChannelConfig)
    configParticipants = string({badChannelConfig.Participant});
    configIdx = find(configParticipants == participant, 1);

    if isempty(configIdx)
        badChannelsVM = [];
        badChannelsVL = [];
        return;
    end

    badChannelsVM = badChannelConfig(configIdx).VM;
    badChannelsVL = badChannelConfig(configIdx).VL;
    validateBadChannels(badChannelsVM, "badChannelsVM");
    validateBadChannels(badChannelsVL, "badChannelsVL");
end

%% Validate bad-channel numbers
function validateBadChannels(badChannels, variableName)
    if ~isnumeric(badChannels) || ...
            (~isempty(badChannels) && ~isvector(badChannels)) || ...
            any(~isfinite(badChannels(:))) || ...
            any(badChannels(:) ~= round(badChannels(:))) || ...
            any(badChannels(:) < 1 | badChannels(:) > 64)
        error('%s must contain integer channel numbers from 1 to 64.', ...
            variableName);
    end
end

%% Convert channel numbers to 13 x 5 grid positions
function gridPositions = channelNumbersToGrid(channelNumbers)
    % Channel orientation:
    % (1,1) invalid, (2,1)=Ch 1, (13,1)=Ch 12,
    % (1,2)=Ch 13, (13,2)=Ch 25, ..., (13,5)=Ch 64.
    linearIndices = channelNumbers(:) + 1;
    [gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
    gridPositions = [gridRows, gridColumns];
end

%% Calculate RMS map and windowed RMS traces over the plateau
function rmsData = calculatePlateauRMSData(emgArray, fs, plateauRange, ...
        badChannels, windowDuration)
    windowSamples = round(windowDuration * fs);
    if windowSamples < 1
        error('windowDuration is shorter than one sample at fs = %g Hz.', fs);
    end

    badGridPositions = channelNumbersToGrid(badChannels);
    rmsMap = NaN(size(emgArray));
    rmsCells = cell(size(emgArray));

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
            emg = emg(plateauRange(1):plateauRange(2));
            emg = emg - mean(emg, 'omitnan');
            emg = adaptiveNotchFilter(emg, fs);
            emg = bandpassignals(emg, fs);

            rmsMap(rowIdx, colIdx) = sqrt(mean(emg.^2, 'omitnan'));

            nWindows = floor(numel(emg) / windowSamples);
            rmsValues = NaN(nWindows, 1);
            for windowIdx = 1:nWindows
                sampleRange = ...
                    (windowIdx - 1) * windowSamples + 1:windowIdx * windowSamples;
                rmsValues(windowIdx) = sqrt(mean(emg(sampleRange).^2, 'omitnan'));
            end
            rmsCells{rowIdx, colIdx} = rmsValues;
        end
    end

    if all(isnan(rmsMap(:)))
        error('No usable EMG channels were found.');
    end

    validRMS = rmsCells(~cellfun(@isempty, rmsCells));
    maxWindows = max(cellfun(@numel, validRMS));
    rmsMatrix = NaN(maxWindows, numel(validRMS));
    for channelIdx = 1:numel(validRMS)
        rmsMatrix(1:numel(validRMS{channelIdx}), channelIdx) = validRMS{channelIdx};
    end

    rmsData = struct();
    rmsData.map = rmsMap;
    rmsData.cells = rmsCells;
    rmsData.meanTrace = mean(rmsMatrix, 2, 'omitnan');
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

%% Create channel-level RMS change rows
function rows = createIndividualRows(participant, muscleName, preRmsMap, postRmsMap)
    rows = table();

    for rowIdx = 1:size(preRmsMap, 1)
        for colIdx = 1:size(preRmsMap, 2)
            preValue = preRmsMap(rowIdx, colIdx);
            postValue = postRmsMap(rowIdx, colIdx);

            if isnan(preValue) && isnan(postValue)
                continue;
            end

            change = postValue - preValue;
            percentChange = 100 * change / preValue;

            newRow = table(participant, muscleName, rowIdx, colIdx, ...
                preValue, postValue, change, percentChange, ...
                'VariableNames', {'Participant', 'Muscle', 'GridRow', ...
                'GridColumn', 'PreRMS', 'PostRMS', 'AbsoluteChange', ...
                'PercentChange'});
            rows = [rows; newRow]; %#ok<AGROW>
        end
    end
end

%% Plot PRE and POST channel RMS traces for one participant
function plotPrePostRMS(participant, preVM, postVM, preVL, postVL, windowDuration)
    figure('Color', 'w', 'Position', [50 50 1500 900]);
    layout = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    preVMAxes = nexttile(layout, 1);
    plotMuscleRMS(preVMAxes, preVM.cells, preVM.meanTrace, 'PRE VM', ...
        windowDuration);

    postVMAxes = nexttile(layout, 2);
    plotMuscleRMS(postVMAxes, postVM.cells, postVM.meanTrace, 'POST VM', ...
        windowDuration);

    preVLAxes = nexttile(layout, 3);
    plotMuscleRMS(preVLAxes, preVL.cells, preVL.meanTrace, 'PRE VL', ...
        windowDuration);

    postVLAxes = nexttile(layout, 4);
    plotMuscleRMS(postVLAxes, postVL.cells, postVL.meanTrace, 'POST VL', ...
        windowDuration);

    linkaxes([preVMAxes, preVLAxes, postVMAxes, postVLAxes], 'xy');
    sgtitle(layout, sprintf('%s PRE and POST plateau RMS', participant));
end

%% Plot mean RMS traces together for one participant
function plotMeanRMSComparison(participant, preVM, postVM, preVL, postVL, ...
        windowDuration)
    figure('Color', 'w', 'Position', [100 100 1000 600]);
    axesHandle = axes();
    hold(axesHandle, 'on');

    traceData = {preVM.meanTrace, preVL.meanTrace, ...
        postVM.meanTrace, postVL.meanTrace};
    traceLabels = {'PRE VM', 'PRE VL', 'POST VM', 'POST VL'};
    traceColors = [0.00 0.45 0.74; 0.85 0.33 0.10; ...
        0.00 0.45 0.74; 0.85 0.33 0.10];
    lineStyles = {':', ':', '-', '-'};
    lineWidths = [2, 2, 3.5, 3.5];

    for traceIdx = 1:numel(traceData)
        meanTrace = traceData{traceIdx};
        time = (1:numel(meanTrace))' * windowDuration;
        plot(axesHandle, time, meanTrace, ...
            'Color', traceColors(traceIdx, :), ...
            'LineStyle', lineStyles{traceIdx}, ...
            'LineWidth', lineWidths(traceIdx), ...
            'DisplayName', traceLabels{traceIdx});
    end

    hold(axesHandle, 'off');
    grid(axesHandle, 'on');
    xlabel(axesHandle, 'Plateau time (s)');
    ylabel(axesHandle, 'Mean RMS amplitude');
    ylim(axesHandle, [0 .25]);
    title(axesHandle, sprintf('%s mean RMS comparison', participant));
    legend(axesHandle, 'Location', 'best');
end

%% Plot every usable channel plus the mean trace
function plotMuscleRMS(axesHandle, rmsCells, averageRMS, muscleName, ...
        windowDuration)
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

%% Plot overall VM and VL PRE/POST RMS comparison for all participants
function plotOverallVMVLComparison(overallSummary)
    participants = unique(overallSummary.Participant, 'stable');
    muscles = ["VM", "VL"];

    figure('Color', 'w', 'Position', [150 150 1200 600]);
    layout = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    for muscleIdx = 1:numel(muscles)
        axesHandle = nexttile(layout);
        muscleName = muscles(muscleIdx);
        preValues = NaN(numel(participants), 1);
        postValues = NaN(numel(participants), 1);

        for participantIdx = 1:numel(participants)
            rowMask = overallSummary.Participant == participants(participantIdx) & ...
                overallSummary.Muscle == muscleName;
            preValues(participantIdx) = overallSummary.PreOverallRMS(rowMask);
            postValues(participantIdx) = overallSummary.PostOverallRMS(rowMask);
        end

        bar(axesHandle, categorical(participants), [preValues, postValues]);
        grid(axesHandle, 'on');
        ylabel(axesHandle, 'Overall plateau RMS');
        title(axesHandle, muscleName + " overall RMS");
        legend(axesHandle, {'PRE', 'POST'}, 'Location', 'best');
    end

    sgtitle(layout, 'Overall VM and VL PRE/POST RMS comparison');
end
