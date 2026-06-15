%% Detect, verify, mark, and save the PRE/POST split
% Select one or more combined *_pre_post.mat files. For every selected file,
% this script:
%   1. Detects the longest low-force rest gap between PRE and POST.
%   2. Shows PRE and POST as colored regions on the force trace.
%   3. Lets you accept the split or select a different split with the mouse.
%   4. Saves a complete marked copy as *_split_marked_pre_post.mat.
%
% The saved splitSample field is used directly by the recruitment and
% derecruitment threshold comparison scripts.

%% Phase 1: Prepare the MATLAB session
clearvars -except selectedFiles selectedPath;
close all;
clc;

%% Phase 2: Select combined PRE/POST files
[selectedFiles, selectedPath] = uigetfile( ...
    '*_pre_post.mat', ...
    'Select combined PRE/POST MAT file(s)', ...
    'MultiSelect', 'on');

if isequal(selectedFiles, 0)
    disp('No files selected.');
    return;
end

if ischar(selectedFiles)
    selectedFiles = {selectedFiles};
end

%% Phase 3: Detect, verify, and save each split
splitSummary = table();

for fileIdx = 1:numel(selectedFiles)
    inputFile = fullfile(selectedPath, selectedFiles{fileIdx});
    data = load(inputFile);
    validateInputData(data, inputFile);

    fs = data.fsamp;
    force = data.force(:);
    forceFiltered = lowpassForce(force, fs);

    [splitSample, detectionMethod] = detectSplit(forceFiltered, fs);
    [splitSample, detectionMethod] = verifySplit( ...
        forceFiltered, fs, splitSample, detectionMethod, selectedFiles{fileIdx});

    % Mark the split using compact sample ranges instead of large masks.
    nSamples = numel(forceFiltered);
    splitTimeSeconds = (splitSample - 1) / fs;
    preSampleRange = [1, splitSample - 1];
    postSampleRange = [splitSample, nSamples];

    data.splitSample = splitSample;
    data.splitTimeSeconds = splitTimeSeconds;
    data.preSampleRange = preSampleRange;
    data.postSampleRange = postSampleRange;
    data.splitDetectionMethod = detectionMethod;
    data.forceFilteredForSplit = forceFiltered;

    [~, baseName] = fileparts(selectedFiles{fileIdx});
    markedBaseName = [erase(baseName, '_pre_post') '_split_marked_pre_post'];
    outputFile = fullfile(selectedPath, [markedBaseName '.mat']);
    save(outputFile, '-struct', 'data', '-v7.3');

    figureHandle = plotMarkedSplit( ...
        forceFiltered, fs, splitSample, selectedFiles{fileIdx});
    visualizationFile = fullfile(selectedPath, [baseName '_split_visualization.png']);
    exportgraphics(figureHandle, visualizationFile, 'Resolution', 200);

    newRow = table( ...
        string(selectedFiles{fileIdx}), splitSample, splitTimeSeconds, ...
        string(detectionMethod), string(outputFile), ...
        'VariableNames', {'InputFile', 'SplitSample', 'SplitTimeSeconds', ...
        'DetectionMethod', 'MarkedFile'});
    splitSummary = [splitSummary; newRow]; %#ok<AGROW>
end

%% Phase 4: Display the saved split information
disp(splitSummary);

%% Helper 1: Validate required variables
function validateInputData(data, inputFile)
    requiredVars = {'force', 'fsamp'};

    for varIdx = 1:numel(requiredVars)
        if ~isfield(data, requiredVars{varIdx})
            error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
        end
    end
end

%% Helper 2: Filter the force signal
function forceFiltered = lowpassForce(force, fs)
    cutoffHz = min(10, 0.45 * fs);
    [b, a] = butter(2, cutoffHz / (fs / 2), 'low');
    forceFiltered = filtfilt(b, a, force);
end

%% Helper 3: Detect the longest interior low-force rest gap
function [splitSample, detectionMethod] = detectSplit(forceFiltered, fs)
    forceMinimum = min(forceFiltered, [], 'omitnan');
    forceRange = max(forceFiltered, [], 'omitnan') - forceMinimum;
    lowForceLimit = forceMinimum + 0.10 * forceRange;
    lowForceMask = forceFiltered <= lowForceLimit;

    transitions = diff([false; lowForceMask; false]);
    gapStart = find(transitions == 1);
    gapEnd = find(transitions == -1) - 1;
    gapLength = gapEnd - gapStart + 1;

    nSamples = numel(forceFiltered);
    interiorGap = gapStart > round(0.05 * nSamples) & ...
        gapEnd < round(0.95 * nSamples) & ...
        gapLength >= round(2 * fs);

    if any(interiorGap)
        validStart = gapStart(interiorGap);
        validEnd = gapEnd(interiorGap);
        validLength = gapLength(interiorGap);
        [~, longestGapIdx] = max(validLength);
        splitSample = round((validStart(longestGapIdx) + validEnd(longestGapIdx)) / 2);
        detectionMethod = 'automatic longest low-force gap';
    else
        splitSample = round(nSamples / 2);
        detectionMethod = 'manual: no valid automatic gap';
    end
end

%% Helper 4: Let the user verify or adjust the detected split
function [splitSample, detectionMethod] = verifySplit( ...
        forceFiltered, fs, splitSample, detectionMethod, fileName)
    figureHandle = plotMarkedSplit(forceFiltered, fs, splitSample, fileName);

    choice = questdlg( ...
        'Accept the displayed PRE/POST split?', ...
        'Verify PRE/POST split', ...
        'Accept', 'Select manually', 'Cancel', 'Accept');

    if strcmp(choice, 'Select manually')
        title('Click the desired PRE/POST split point');
        [splitTime, ~] = ginput(1);
        splitSample = round(splitTime * fs) + 1;
        splitSample = max(2, min(numel(forceFiltered), splitSample));
        detectionMethod = 'manual selection';
        close(figureHandle);
        plotMarkedSplit(forceFiltered, fs, splitSample, fileName);
    elseif strcmp(choice, 'Cancel') || isempty(choice)
        close(figureHandle);
        error('Split marking cancelled by user.');
    end
end

%% Helper 5: Visualize marked PRE and POST regions
function figureHandle = plotMarkedSplit(forceFiltered, fs, splitSample, fileName)
    time = (0:numel(forceFiltered) - 1)' / fs;
    splitTime = (splitSample - 1) / fs;
    yMinimum = min(forceFiltered, [], 'omitnan');
    yMaximum = max(forceFiltered, [], 'omitnan');

    if yMinimum == yMaximum
        yMinimum = yMinimum - 1;
        yMaximum = yMaximum + 1;
    end

    figureHandle = figure('Color', 'w', 'Position', [100 100 1200 550]);
    axesHandle = axes(figureHandle);
    hold(axesHandle, 'on');

    patch(axesHandle, ...
        [time(1), splitTime, splitTime, time(1)], ...
        [yMinimum, yMinimum, yMaximum, yMaximum], ...
        [0.75 0.88 1.00], 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
        'DisplayName', 'PRE');
    patch(axesHandle, ...
        [splitTime, time(end), time(end), splitTime], ...
        [yMinimum, yMinimum, yMaximum, yMaximum], ...
        [1.00 0.82 0.75], 'FaceAlpha', 0.35, 'EdgeColor', 'none', ...
        'DisplayName', 'POST');

    plot(axesHandle, time, forceFiltered, 'k', 'LineWidth', 1, ...
        'DisplayName', 'Filtered force');
    xline(axesHandle, splitTime, 'r--', 'LineWidth', 2, ...
        'Label', sprintf('Split: %.2f s (sample %d)', splitTime, splitSample), ...
        'LabelVerticalAlignment', 'bottom', 'DisplayName', 'PRE/POST split');

    hold(axesHandle, 'off');
    grid(axesHandle, 'on');
    xlim(axesHandle, [time(1), time(end)]);
    ylim(axesHandle, [yMinimum, yMaximum]);
    xlabel(axesHandle, 'Time (s)');
    ylabel(axesHandle, 'Filtered force');
    title(axesHandle, ['PRE/POST split: ' strrep(fileName, '_', '\_')]);
    legend(axesHandle, 'Location', 'best');
end
