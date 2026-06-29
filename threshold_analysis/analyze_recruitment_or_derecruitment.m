%% Analyze recruitment OR derecruitment thresholds
% Set analyzeRecruitment below:
%   true  = recruitment threshold (force at the first MU discharge)
%   false = derecruitment threshold (force at the last MU discharge)
%
% Select one combined PRE/POST MAT file . The input file must contain 
% MUPulses_VM, MUPulses_VL, force, fsamp, and split_sample.
% Results are displayed, plotted, and saved beside this script as a MAT file.

%% USER SETTING: choose the threshold analysis

analyzeRecruitment = false;   % true  = recruitment , false = derecruitment

%% USER SETTING: choose whether to save the result MAT file

saveResults = false; % true  = save results beside this script ,false = do not save results

%% Prepare the MATLAB session
close all;
clc;

if ~islogical(analyzeRecruitment) || ~isscalar(analyzeRecruitment)
    error('analyzeRecruitment must be one logical value: true or false.');  %must be logical single value
end

if ~islogical(saveResults) || ~isscalar(saveResults)
    error('saveResults must be one logical value: true or false.');   %must be logical single value
end

if analyzeRecruitment
    analysisName = 'recruitment';
else
    analysisName = 'derecruitment';
end

%% Select one combined PRE/POST file
[selectedFile, selectedPath] = uigetfile( ...
    {'*_combined.mat', 'Combined MAT files (*_combined.mat)'}, ...
    ['Select one combined file for ' analysisName ' threshold analysis']);

if isequal(selectedFile, 0)
    disp('No files selected.');
    return;
end

%% Process the selected participant file
inputFile = fullfile(selectedPath, selectedFile); %Combines the selected folder and filename into one complete path.
data = load(inputFile);   %load all value to data struct
validateInputData(data, inputFile);

fs = data.fsamp;
forceFiltered = lowpassForce(data.force(:), fs);  %remove high freq noise and pass low freq
splitSample = round(data.split_sample);

if splitSample > numel(forceFiltered)
    error('split_sample (%d) exceeds the force length (%d) in %s.', ...
        splitSample, numel(forceFiltered), inputFile);
end

[~, subjectName] = fileparts(selectedFile);
subjectName = erase(subjectName, {'_combined'});

thresholdResults = [
    calculateThresholds(data.MUPulses_VM, 'Vastus Medialis', subjectName, ...
        forceFiltered, fs, splitSample, analyzeRecruitment);
    calculateThresholds(data.MUPulses_VL, 'Vastus Lateralis', subjectName, ...
        forceFiltered, fs, splitSample, analyzeRecruitment)
];

plotThresholdComparison(thresholdResults, subjectName, analysisName);

%% Display and save results
disp(thresholdResults);

if saveResults
    scriptFolder = fileparts(mfilename('fullpath'));
    outputFile = fullfile(scriptFolder, [analysisName '_threshold_results.mat']);
    save(outputFile, 'thresholdResults', 'analysisName', ...
        'analyzeRecruitment', 'selectedFile', 'selectedPath');
    fprintf('%s threshold results saved to:\n%s\n', ...
        upperFirst(analysisName), outputFile);
else
    fprintf('%s threshold results were not saved.\n', ...
        upperFirst(analysisName));
end

%% Validate required input variables
function validateInputData(data, inputFile)
    requiredVars = {'MUPulses_VM', 'MUPulses_VL', 'force', 'fsamp', 'split_sample'};

    for varIdx = 1:numel(requiredVars)
        if ~isfield(data, requiredVars{varIdx})
            error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
        end
    end

    if ~isnumeric(data.fsamp) || ~isscalar(data.fsamp) || ...
            ~isfinite(data.fsamp)
        error('"fsamp" in %s must be one finite numeric value.', ...
            inputFile);
    end

    if ~isnumeric(data.split_sample) || ~isscalar(data.split_sample) || ...
            ~isfinite(data.split_sample)
        error('"split_sample" in %s must be one finite numeric sample index .', ...
            inputFile);
    end
end

%% Low-pass filter the force signal
function forceFiltered = lowpassForce(force, fs)
    cutoffHz = 10;
    [b, a] = butter(2, cutoffHz / (fs / 2), 'low');  %2nd order butterowrth filter
    forceFiltered = filtfilt(b, a, force); %remove phase delay
end

%% Calculate thresholds for one muscle
function results = calculateThresholds(MUPulses, muscleName, subjectName, ...
        forceFiltered, fs, splitSample, analyzeRecruitment)
    nMUs = numel(MUPulses); %no of MUs
    subject = repmat(string(subjectName), nMUs, 1);
    muscle = repmat(string(muscleName), nMUs, 1);
    mu = (1:nMUs)';

    %Initialise empty thresholds
    preThreshold = NaN(nMUs, 1);
    postThreshold = NaN(nMUs, 1);
    
    for muIdx = 1:nMUs
        pulses = round(MUPulses{muIdx}(:));
        pulses = pulses(pulses >= 1 & pulses <= numel(forceFiltered));
        prePulses = pulses(pulses < splitSample);
        postPulses = pulses(pulses >= splitSample);

        %find the first or large discharge
        if analyzeRecruitment
            prePulse = firstOrNaN(prePulses);
            postPulse = firstOrNaN(postPulses);
        else
            prePulse = lastOrNaN(prePulses);
            postPulse = lastOrNaN(postPulses);
        end

        %get pre treshold and time
        if ~isnan(prePulse)
            preThreshold(muIdx) = forceFiltered(prePulse);     
        end

        %get post thrshold and time
        if ~isnan(postPulse)
            postThreshold(muIdx) = forceFiltered(postPulse);
        end
        
    end

    deltaThreshold = postThreshold - preThreshold;

    results = table(subject, muscle, mu, ...
        preThreshold, postThreshold, deltaThreshold);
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

%% Plot PRE versus POST thresholds
function plotThresholdComparison(results, subjectName, analysisName)

    figure('Color', 'w', 'Position', [100 100 700 550]);
    hold on;

    muscleColors = containers.Map( ...
        {'Vastus Medialis', 'Vastus Lateralis'}, ...
        {[0.20 0.45 0.85], [0.85 0.30 0.25]});  %VM is blue and VL is red

    vmMarker = plot(NaN, NaN, 'o-', ...
        'Color', muscleColors('Vastus Medialis'), 'LineWidth', 1);
    vlMarker = plot(NaN, NaN, 'o-', ...
        'Color', muscleColors('Vastus Lateralis'), 'LineWidth', 1);

    for rowIdx = 1:height(results)  % loops through the table 
        muscleName = char(results.muscle(rowIdx));

        if isKey(muscleColors, muscleName)
            lineColor = muscleColors(muscleName);
        else
            lineColor = [0.60 0.60 0.60];  %unknown muscle
        end

        plot([1 2], ...
            [results.preThreshold(rowIdx), results.postThreshold(rowIdx)], ...
            'o-', 'Color', lineColor, 'LineWidth', 1);
    end

    averageThreshold = [ ...
        mean(results.preThreshold, 'omitnan'), ...
        mean(results.postThreshold, 'omitnan')];
    plot([1 2], averageThreshold, 'ko-', ...
        'LineWidth', 3, 'MarkerSize', 9, 'MarkerFaceColor', 'k');

    hold off;
    grid on;
    xlim([0.75 2.25]);
    xticks([1 2]);
    xticklabels({'Pre-fatigue', 'Post-fatigue'});
    ylabel([upperFirst(analysisName) ' threshold (%MVC)']);
    title([subjectName ' VM and VL ' analysisName ' thresholds'], ...
        'Interpreter', 'none');
    legend([vmMarker, vlMarker], {'Vastus Medialis', 'Vastus Lateralis'}, ...
        'Location', 'best');
end

function text = upperFirst(text) %convert to uppercase
    text(1) = upper(text(1));
end
