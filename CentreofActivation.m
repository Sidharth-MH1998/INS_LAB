%% average RMS value of the platue in PRE and POST data for VL and VM
% Select one PRE and one POST MAT file for the same participant.
% Each file must contain EMG_VL and EMG_VM as 13 x 5 cell arrays.
% The heat maps are calculated only from plateau_start to plateau_stop.

%% Prepare the MATLAB session
clearvars;
close all;
clc;

%% USER SETTING
fs = 2048;
badChannelsVM =[17 18 32 33 44 45 46 51 64];        
badChannelsVL = [19 34 ];   


%'Participant', {'P01', 'P02', 'P03'}, ...
% 'VM', {[4 5 7 26 28 32 34 39 52 54 57 58 59 60 64], [17 18 32 33 44 45 46 51 64], 64}, ...
% 'VL', {24, [19 34 ], [7 19]});


%% Select and load PRE and POST files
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

%load files
preInputFile = fullfile(prePath, preFile);
postInputFile = fullfile(postPath, postFile);
preData = load(preInputFile);
postData = load(postInputFile);

preFs = fs;
postFs = fs;

%choose only plateu
prePlateauRange = round([preData.plateau_start, preData.plateau_stop]);
postPlateauRange = round([postData.plateau_start, postData.plateau_stop]);

%% Preprocess EMG and calculate average plateau RMS map

plateauRMS_VL_PRE = createPlateauRMSMap(preData.EMG_VL, preFs, prePlateauRange, badChannelsVL);
plateauRMS_VL_POST = createPlateauRMSMap(postData.EMG_VL, postFs, postPlateauRange, badChannelsVL);
plateauRMS_VM_PRE = createPlateauRMSMap(preData.EMG_VM, preFs, prePlateauRange, badChannelsVM);
plateauRMS_VM_POST = createPlateauRMSMap(postData.EMG_VM, postFs, postPlateauRange, badChannelsVM);

[maxRow_VL_PRE, maxCol_VL_PRE, maxValue_VL_PRE] = findMaxActivation(plateauRMS_VL_PRE);
[maxRow_VL_POST, maxCol_VL_POST, maxValue_VL_POST] = findMaxActivation(plateauRMS_VL_POST);
[maxRow_VM_PRE, maxCol_VM_PRE, maxValue_VM_PRE] = findMaxActivation(plateauRMS_VM_PRE);
[maxRow_VM_POST, maxCol_VM_POST, maxValue_VM_POST] = findMaxActivation(plateauRMS_VM_POST);

colorLimit = max( ...
    [plateauRMS_VL_PRE(:); plateauRMS_VL_POST(:); ...
    plateauRMS_VM_PRE(:); plateauRMS_VM_POST(:)], [], 'omitnan');


%% Plot average plateau RMS maps
figureHandle = figure('Color', 'w', 'Position', [50 50 1200 900]);
layout = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

vlPreAxes = nexttile(layout);
vlPreImage = imagesc(vlPreAxes, plateauRMS_VL_PRE, [0 colorLimit]);
configureHeatmapAxes(vlPreAxes, vlPreImage, 'VL  Pre-fatigue plateau');
markMaxActivation(vlPreAxes, maxRow_VL_PRE, maxCol_VL_PRE, maxValue_VL_PRE);

vlPostAxes = nexttile(layout);
vlPostImage = imagesc(vlPostAxes, plateauRMS_VL_POST, [0 colorLimit]);
configureHeatmapAxes(vlPostAxes, vlPostImage, 'VL Post-fatigue');
markMaxActivation(vlPostAxes, maxRow_VL_POST, maxCol_VL_POST, maxValue_VL_POST);

vmPreAxes = nexttile(layout);
vmPreImage = imagesc(vmPreAxes, plateauRMS_VM_PRE, [0 colorLimit]);
configureHeatmapAxes(vmPreAxes, vmPreImage, 'VM Pre-fatigue ');
markMaxActivation(vmPreAxes, maxRow_VM_PRE, maxCol_VM_PRE, maxValue_VM_PRE);

vmPostAxes = nexttile(layout);
vmPostImage = imagesc(vmPostAxes, plateauRMS_VM_POST, [0 colorLimit]);
configureHeatmapAxes(vmPostAxes, vmPostImage, 'VM Post-fatigue');
markMaxActivation(vmPostAxes, maxRow_VM_POST, maxCol_VM_POST, maxValue_VM_POST);

colormap(gcf, turbo);
colorbar(vlPreAxes);
colorbar(vlPostAxes);
colorbar(vmPreAxes);
colorbar(vmPostAxes);
% creating maps

%% channel to grid
function gridPositions = channelNumbersToGrid(channelNumbers)
    linearIndices = channelNumbers(:) + 1;
    [gridRows, gridColumns] = ind2sub([13, 5], linearIndices);
    gridPositions = [gridRows, gridColumns];
end

%% Create an average plateau RMS map
function plateauRmsMap = createPlateauRMSMap(emgArray, fs, plateauRange, badChannels)
    badGridPositions = channelNumbersToGrid(badChannels);
    plateauRmsMap = NaN(size(emgArray));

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

            emg = emg(plateauRange(1):plateauRange(2)); %clip plateu 
            emg = emg - mean(emg, 'omitnan'); %remove Dc offset
            emg = adaptiveNotchFilter(emg, fs); %notch filter 
            emg = bandpassignals(emg, fs); %BPF 

            plateauRmsMap(rowIdx, colIdx) = sqrt(mean(emg.^2, 'omitnan'));
        end
    end

end

%% Find electrode with maximum plateau activation
function [maxRow, maxColumn, maxValue] = findMaxActivation(activityMap)
    [maxValue, maxIndex] = max(activityMap(:), [], 'omitnan');
    [maxRow, maxColumn] = ind2sub(size(activityMap), maxIndex);
end

%% Mark maximum activation point on one heat-map panel
function markMaxActivation(axesHandle, maxRow, maxColumn, maxValue)
    if isnan(maxRow) || isnan(maxColumn)
        return;
    end

    hold(axesHandle, 'on');
    plot(axesHandle, maxColumn, maxRow, 'wo', ...
        'MarkerSize', 12, 'LineWidth', 2);
    plot(axesHandle, maxColumn, maxRow, 'kx', ...
        'MarkerSize', 12, 'LineWidth', 2);
    text(axesHandle, maxColumn + 0.15, maxRow, ...
        sprintf('  %.4g', maxValue),'Color', 'k', 'FontWeight', 'bold');
    hold(axesHandle, 'off');
end

%% Format one heat-map panel
function configureHeatmapAxes(axesHandle, imageHandle, muscleName)
    set(imageHandle, 'AlphaData', ~isnan(imageHandle.CData));
    axis(axesHandle, 'equal', 'tight');
    set(axesHandle, 'YDir', 'normal');
    xlabel(axesHandle, 'Electrode column');
    ylabel(axesHandle, 'Electrode row');
    title(axesHandle, [muscleName ' RMS activity']);
end

