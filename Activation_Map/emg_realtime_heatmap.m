%% Real-time PRE and POST EMG heat maps for VL and VM
% Select one PRE and one POST MAT file for the same participant.
% Each file must contain EMG_VL and EMG_VM as 13 x 5 cell arrays.

%% Prepare the MATLAB session
clearvars;
close all;
clc;

%% USER SETTINGS
saveResults = false;        % true = save processed heat-map data
saveGif = true;             % true = save the animated heat map as a GIF
continuousPlayback = true; % true = repeat until the figure is closed
fs = 2048;
windowSeconds = 0.5;        % RMS window duration in seconds
playbackSpeed = 10;          % 1 = real time, 2 = twice as fast
badChannelsVM = [64];         % VM channels (1-64) to exclude, e.g. [12 54]
badChannelsVL = [19 7 8];         % VL channels (1-64) to exclude, e.g. [8 21]

%% Validate user settings
if ~islogical(saveResults) || ~isscalar(saveResults)
    error('saveResults must be true or false.');
end
if ~islogical(saveGif) || ~isscalar(saveGif)
    error('saveGif must be true or false.');
end
if ~islogical(continuousPlayback) || ~isscalar(continuousPlayback)
    error('continuousPlayback must be true or false.');
end
if ~isnumeric(fs) || ~isscalar(fs) || ~isfinite(fs) || fs <= 0
    error('fs must be one positive finite number.');
end
if ~isnumeric(windowSeconds) || ~isscalar(windowSeconds) || ...
        ~isfinite(windowSeconds) || windowSeconds <= 0
    error('windowSeconds must be one positive finite number.');
end
if ~isnumeric(playbackSpeed) || ~isscalar(playbackSpeed) || ...
        ~isfinite(playbackSpeed) || playbackSpeed <= 0
    error('playbackSpeed must be one positive finite number.');
end
validateBadChannels(badChannelsVM, 'badChannelsVM');
validateBadChannels(badChannelsVL, 'badChannelsVL');

%% Phase 2: Select and load PRE and POST files
[preFile, prePath] = uigetfile('*prefatigue.mat', 'Select PRE participant MAT file');

if isequal(preFile, 0)
    disp('No PRE file selected.');
    return;
end

[postFile, postPath] = uigetfile('*postfatigue.mat', 'Select POST participant MAT file');

if isequal(postFile, 0)
    disp('No POST file selected.');
    return;
end

preInputFile = fullfile(prePath, preFile);
postInputFile = fullfile(postPath, postFile);
preData = load(preInputFile);
postData = load(postInputFile);

validateInputData(preData, preInputFile);
validateInputData(postData, postInputFile);

if isfield(preData, 'fsamp')
    preFs = preData.fsamp;
else
    preFs = fs;
end

if isfield(postData, 'fsamp')
    postFs = postData.fsamp;
else
    postFs = fs;
end

%% Phase 3: Preprocess EMG and calculate RMS heat maps
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'myfuncs'));

[RMS_heatmap_VL_PRE, RMS_VL_PRE, EMG_VL_PRE_preprocessed] = ...
    createRMSHeatmap(preData.EMG_VL, preFs, windowSeconds, badChannelsVL);
[RMS_heatmap_VL_POST, RMS_VL_POST, EMG_VL_POST_preprocessed] = ...
    createRMSHeatmap(postData.EMG_VL, postFs, windowSeconds, badChannelsVL);
[RMS_heatmap_VM_PRE, RMS_VM_PRE, EMG_VM_PRE_preprocessed] = ...
    createRMSHeatmap(preData.EMG_VM, preFs, windowSeconds, badChannelsVM);
[RMS_heatmap_VM_POST, RMS_VM_POST, EMG_VM_POST_preprocessed] = ...
    createRMSHeatmap(postData.EMG_VM, postFs, windowSeconds, badChannelsVM);

maxWindows = max([ ...
    size(RMS_heatmap_VL_PRE, 3), size(RMS_heatmap_VL_POST, 3), ...
    size(RMS_heatmap_VM_PRE, 3), size(RMS_heatmap_VM_POST, 3)]);
RMS_heatmap_VL_PRE(:, :, end + 1:maxWindows) = NaN;
RMS_heatmap_VL_POST(:, :, end + 1:maxWindows) = NaN;
RMS_heatmap_VM_PRE(:, :, end + 1:maxWindows) = NaN;
RMS_heatmap_VM_POST(:, :, end + 1:maxWindows) = NaN;
heatmapTime = (0:maxWindows - 1) * windowSeconds;

colorLimit = max( ...
    [RMS_heatmap_VL_PRE(:); RMS_heatmap_VL_POST(:); ...
    RMS_heatmap_VM_PRE(:); RMS_heatmap_VM_POST(:)], [], 'omitnan');

if isempty(colorLimit) || isnan(colorLimit) || colorLimit == 0
    colorLimit = 1;
end

%% Phase 4: Save processed heat-map data
[~, preName] = fileparts(preFile);
outputFile = fullfile(prePath, [preName '_PRE_POST_EMG_heatmaps.mat']);
gifFile = fullfile(prePath, [preName '_PRE_POST_EMG_heatmaps.gif']);

if saveResults
    save(outputFile, ...
        'RMS_heatmap_VL_PRE', 'RMS_heatmap_VL_POST', ...
        'RMS_heatmap_VM_PRE', 'RMS_heatmap_VM_POST', ...
        'RMS_VL_PRE', 'RMS_VL_POST', 'RMS_VM_PRE', 'RMS_VM_POST', ...
        'EMG_VL_PRE_preprocessed', 'EMG_VL_POST_preprocessed', ...
        'EMG_VM_PRE_preprocessed', 'EMG_VM_POST_preprocessed', ...
        'heatmapTime', 'preFs', 'postFs', 'windowSeconds', ...
        'badChannelsVM', 'badChannelsVL', '-v7.3');
    fprintf('Saved processed heat-map data to:\n%s\n', outputFile);
else
    disp('Heat-map data were not saved because saveResults is false.');
end

if saveGif
    if exist(gifFile, 'file')
        delete(gifFile);
    end
    fprintf('Saving animated GIF to:\n%s\n', gifFile);
end

%% Phase 5: Animate PRE and POST heat maps together
figureHandle = figure('Color', 'w', 'Position', [50 50 1200 900]);
layout = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

vlPreAxes = nexttile(layout);
vlPreImage = imagesc(vlPreAxes, RMS_heatmap_VL_PRE(:, :, 1), [0 colorLimit]);
configureHeatmapAxes(vlPreAxes, vlPreImage, 'VL PRE');

vlPostAxes = nexttile(layout);
vlPostImage = imagesc(vlPostAxes, RMS_heatmap_VL_POST(:, :, 1), [0 colorLimit]);
configureHeatmapAxes(vlPostAxes, vlPostImage, 'VL POST');

vmPreAxes = nexttile(layout);
vmPreImage = imagesc(vmPreAxes, RMS_heatmap_VM_PRE(:, :, 1), [0 colorLimit]);
configureHeatmapAxes(vmPreAxes, vmPreImage, 'VM PRE');

vmPostAxes = nexttile(layout);
vmPostImage = imagesc(vmPostAxes, RMS_heatmap_VM_POST(:, :, 1), [0 colorLimit]);
configureHeatmapAxes(vmPostAxes, vmPostImage, 'VM POST');

colormap(gcf, turbo);
colorbar(vlPreAxes);
colorbar(vlPostAxes);
colorbar(vmPreAxes);
colorbar(vmPostAxes);

keepPlaying = true;
while keepPlaying && isgraphics(figureHandle)
    for windowIdx = 1:maxWindows
        if ~isgraphics(figureHandle)
            break;
        end

        updateHeatmap(vlPreImage, RMS_heatmap_VL_PRE(:, :, windowIdx));
        updateHeatmap(vlPostImage, RMS_heatmap_VL_POST(:, :, windowIdx));
        updateHeatmap(vmPreImage, RMS_heatmap_VM_PRE(:, :, windowIdx));
        updateHeatmap(vmPostImage, RMS_heatmap_VM_POST(:, :, windowIdx));

        timeLabel = sprintf('%.1f-%.1f s', ...
            heatmapTime(windowIdx), heatmapTime(windowIdx) + windowSeconds);
        title(vlPreAxes, ['VL PRE, ' timeLabel]);
        title(vlPostAxes, ['VL POST, ' timeLabel]);
        title(vmPreAxes, ['VM PRE, ' timeLabel]);
        title(vmPostAxes, ['VM POST, ' timeLabel]);

        drawnow;

        if saveGif
            capturedFrame = getframe(figureHandle);
            [indexedFrame, gifColorMap] = rgb2ind(frame2im(capturedFrame), 256);

            if windowIdx == 1
                imwrite(indexedFrame, gifColorMap, gifFile, 'gif', ...
                    'LoopCount', Inf, 'DelayTime', windowSeconds / playbackSpeed);
            else
                imwrite(indexedFrame, gifColorMap, gifFile, 'gif', ...
                    'WriteMode', 'append', 'DelayTime', windowSeconds / playbackSpeed);
            end
        end

        pause(windowSeconds / playbackSpeed);
    end

    keepPlaying = continuousPlayback && ~saveGif;
end

if saveGif && exist(gifFile, 'file')
    fprintf('Saved animated GIF to:\n%s\n', gifFile);
end

%% Helper 1: Validate required EMG arrays
function validateInputData(data, inputFile)
    requiredVars = {'EMG_VL', 'EMG_VM'};

    for varIdx = 1:numel(requiredVars)
        variableName = requiredVars{varIdx};

        if ~isfield(data, variableName)
            error('Missing "%s" in %s.', variableName, inputFile);
        end

        if ~iscell(data.(variableName)) || ~isequal(size(data.(variableName)), [13 5])
            error('%s in %s must be a 13 x 5 cell array.', variableName, inputFile);
        end
    end
end

%% Helper 2: Validate bad-channel numbers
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

function gridPositions = channelNumbersToGrid(channelNumbers)
    linearIndices = channelNumbers(:) + 1;
    [gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
    gridPositions = [gridRows, gridColumns];
end

%% Helper 3: Create a time-varying RMS heat map
function [rmsHeatmap, rmsCells, preprocessedCells] = ...
        createRMSHeatmap(emgArray, fs, windowSeconds, badChannels)
    windowSamples = round(fs * windowSeconds);
    badGridPositions = channelNumbersToGrid(badChannels);
    rmsCells = cell(size(emgArray));
    preprocessedCells = cell(size(emgArray));
    maxWindows = 0;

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
            emg = emg - mean(emg, 'omitnan');
            emg = adaptiveNotchFilter(emg, fs);
            emg = bandpassignals(emg, fs, 1);
            preprocessedCells{rowIdx, colIdx} = emg;

            nWindows = floor(numel(emg) / windowSamples);
            rmsValues = NaN(nWindows, 1);

            for windowIdx = 1:nWindows
                sampleRange = ...
                    (windowIdx - 1) * windowSamples + 1:windowIdx * windowSamples;
                rmsValues(windowIdx) = sqrt(mean(emg(sampleRange).^2, 'omitnan'));
            end

            rmsCells{rowIdx, colIdx} = rmsValues;
            maxWindows = max(maxWindows, nWindows);
        end
    end

    if maxWindows == 0
        error('No usable EMG channels were found.');
    end

    rmsHeatmap = NaN(size(emgArray, 1), size(emgArray, 2), maxWindows);

    for rowIdx = 1:size(emgArray, 1)
        for colIdx = 1:size(emgArray, 2)
            rmsValues = rmsCells{rowIdx, colIdx};

            if ~isempty(rmsValues)
                rmsHeatmap(rowIdx, colIdx, 1:numel(rmsValues)) = rmsValues;
            end
        end
    end
end

%% Helper 4: Format one heat-map panel
function configureHeatmapAxes(axesHandle, imageHandle, muscleName)
    set(imageHandle, 'AlphaData', ~isnan(imageHandle.CData));
    axis(axesHandle, 'equal', 'tight');
    set(axesHandle, 'YDir', 'normal');
    xlabel(axesHandle, 'Electrode column');
    ylabel(axesHandle, 'Electrode row');
    title(axesHandle, [muscleName ' RMS activity']);
end

%% Helper 5: Update one heat-map frame
function updateHeatmap(imageHandle, frame)
    set(imageHandle, 'CData', frame, 'AlphaData', ~isnan(frame));
end
