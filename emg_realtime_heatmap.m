%% Real-time PRE and POST EMG heat maps for VL and VM
% Select one PRE and one POST MAT file for the same participant.
% Each file must contain EMG_VL and EMG_VM as 13 x 5 cell arrays.

%% Phase 1: Prepare the MATLAB session
clearvars;
close all;
clc;

fs = 2048;
windowSeconds = 0.5;
playbackSpeed = 1;

%% Phase 2: Select and load PRE and POST files
[preFile, prePath] = uigetfile('*.mat', 'Select PRE participant MAT file');

if isequal(preFile, 0)
    disp('No PRE file selected.');
    return;
end

[postFile, postPath] = uigetfile('*.mat', 'Select POST participant MAT file');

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
addpath(fullfile(scriptDir, 'data'));

[RMS_heatmap_VL_PRE, RMS_VL_PRE, EMG_VL_PRE_preprocessed] = ...
    createRMSHeatmap(preData.EMG_VL, preFs, windowSeconds);
[RMS_heatmap_VL_POST, RMS_VL_POST, EMG_VL_POST_preprocessed] = ...
    createRMSHeatmap(postData.EMG_VL, postFs, windowSeconds);
[RMS_heatmap_VM_PRE, RMS_VM_PRE, EMG_VM_PRE_preprocessed] = ...
    createRMSHeatmap(preData.EMG_VM, preFs, windowSeconds);
[RMS_heatmap_VM_POST, RMS_VM_POST, EMG_VM_POST_preprocessed] = ...
    createRMSHeatmap(postData.EMG_VM, postFs, windowSeconds);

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

save(outputFile, ...
    'RMS_heatmap_VL_PRE', 'RMS_heatmap_VL_POST', ...
    'RMS_heatmap_VM_PRE', 'RMS_heatmap_VM_POST', ...
    'RMS_VL_PRE', 'RMS_VL_POST', 'RMS_VM_PRE', 'RMS_VM_POST', ...
    'EMG_VL_PRE_preprocessed', 'EMG_VL_POST_preprocessed', ...
    'EMG_VM_PRE_preprocessed', 'EMG_VM_POST_preprocessed', ...
    'heatmapTime', 'preFs', 'postFs', 'windowSeconds', '-v7.3');

%% Phase 5: Animate PRE and POST heat maps together
figure('Color', 'w', 'Position', [50 50 1200 900]);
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

for windowIdx = 1:maxWindows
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
    pause(windowSeconds / playbackSpeed);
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

%% Helper 2: Create a time-varying RMS heat map
function [rmsHeatmap, rmsCells, preprocessedCells] = ...
        createRMSHeatmap(emgArray, fs, windowSeconds)
    windowSamples = round(fs * windowSeconds);
    rmsCells = cell(size(emgArray));
    preprocessedCells = cell(size(emgArray));
    maxWindows = 0;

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

%% Helper 3: Format one heat-map panel
function configureHeatmapAxes(axesHandle, imageHandle, muscleName)
    set(imageHandle, 'AlphaData', ~isnan(imageHandle.CData));
    axis(axesHandle, 'equal', 'tight');
    set(axesHandle, 'YDir', 'normal');
    xlabel(axesHandle, 'Electrode column');
    ylabel(axesHandle, 'Electrode row');
    title(axesHandle, [muscleName ' RMS activity']);
end

%% Helper 4: Update one heat-map frame
function updateHeatmap(imageHandle, frame)
    set(imageHandle, 'CData', frame, 'AlphaData', ~isnan(frame));
end
