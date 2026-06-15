%% Visualize normalized VL and VM EMG channel traces
% Select a MAT file containing EMG_VL and EMG_VM. Each variable must be a
% 13 x 5 cell array, with electrode {1,1} treated as invalid.

%% Phase 1: Prepare the MATLAB session
clearvars;
close all;
clc;

%% Phase 2: Select and load an EMG MAT file
[selectedFile, selectedPath] = uigetfile('*.mat', 'Select MAT file containing EMG_VL and EMG_VM');

if isequal(selectedFile, 0)
    disp('No file selected.');
    return;
end

inputFile = fullfile(selectedPath, selectedFile);
data = load(inputFile);

validateEMGArray(data, 'EMG_VL', inputFile);
validateEMGArray(data, 'EMG_VM', inputFile);

if isfield(data, 'fsamp')
    fs = data.fsamp;
else
    fs = 2048;
end

%% Phase 3: Plot VL and VM side by side
figure('Color', 'w', 'Position', [50 50 1500 850]);
layout = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

vlAxes = nexttile(layout);
plotEMGChannels(vlAxes, data.EMG_VL, fs, 'VL');

vmAxes = nexttile(layout);
plotEMGChannels(vmAxes, data.EMG_VM, fs, 'VM');

linkaxes([vlAxes, vmAxes], 'x');
sgtitle(layout, strrep(selectedFile, '_', '\_'));

%% Helper 1: Validate an EMG variable
function validateEMGArray(data, variableName, inputFile)
    if ~isfield(data, variableName)
        error('Missing "%s" in %s.', variableName, inputFile);
    end

    emgArray = data.(variableName);

    if ~iscell(emgArray) || ~isequal(size(emgArray), [13 5])
        error('%s in %s must be a 13 x 5 cell array.', variableName, inputFile);
    end
end

%% Helper 2: Plot all valid channels for one muscle
function plotEMGChannels(axesHandle, emgArray, fs, muscleName)
    channelSignals = emgArray(:);
    channelSignals = channelSignals(2:end);
    nChannels = numel(channelSignals);
    channelLabels = strings(nChannels, 1);
    traceColors = turbo(nChannels);

    hold(axesHandle, 'on');

    for channelIdx = 1:nChannels
        [rowIdx, colIdx] = ind2sub(size(emgArray), channelIdx + 1);
        channelLabels(channelIdx) = sprintf('Ch %d (%d,%d)', ...
            channelIdx, rowIdx, colIdx);
        signal = channelSignals{channelIdx};

        if isempty(signal) || all(isnan(signal(:)))
            continue;
        end

        signal = signal(:)';
        signal = signal - mean(signal, 'omitnan');
        maxAmplitude = max(abs(signal), [], 'omitnan');

        if isempty(maxAmplitude) || isnan(maxAmplitude) || maxAmplitude == 0
            maxAmplitude = 1;
        end

        time = (0:numel(signal) - 1) / fs;
        plot(axesHandle, time, signal / maxAmplitude + channelIdx, ...
            'Color', traceColors(channelIdx, :));
    end

    hold(axesHandle, 'off');
    grid(axesHandle, 'on');
    ylim(axesHandle, [0 nChannels + 1]);
    yticks(axesHandle, 1:nChannels);
    yticklabels(axesHandle, channelLabels);
    xlabel(axesHandle, 'Time (s)');
    ylabel(axesHandle, [muscleName ' channel']);
    title(axesHandle, ['Normalized EMG\_' muscleName ' channel traces']);
end
