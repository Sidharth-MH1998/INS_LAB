%% Compare CV of force in pre-fatiguie and post-fatigue of a paticipant
% Select one Prefatigue file and one postfatigue file.
% Each file must contain force,fsamp, plateau_start, and plateau_stop.
%

%% Prepare the MATLAB session
close all;
clc;

%% USER SETTING: choose whether to save the result MAT file
saveResults = false; % true = save results beside this script, false = do not save results

%% Select the PRE and POST files
[preFile, prePath] = uigetfile('*prefatigue.mat', 'Select prefatigue participant file');

if isequal(preFile, 0)
    disp('No PRE file selected.');
    return;
end

[postFile, postPath] = uigetfile('*postfatigue.mat', 'Select postfatigue participant file');

if isequal(postFile, 0)
    disp('No POST file selected.');
    return;
end


%Load full path
preInputFile = fullfile(prePath, preFile);
postInputFile = fullfile(postPath, postFile);
%load file
preData = load(preInputFile);
postData = load(postInputFile);
% validate the .MAT files
validateInputData(preData, preInputFile);
validateInputData(postData, postInputFile);

%% Extract and filter both marked plateaus
[preForceRaw, preForceFiltered, preStart, preStop] = ...
    extractFilteredPlateau(preData, preInputFile);
[postForceRaw, postForceFiltered, postStart, postStop] = ...
    extractFilteredPlateau(postData, postInputFile);

%% Calculate and save PRE and POST CV
meanForce = [ ...
    mean(preForceFiltered, 'omitnan'); ...
    mean(postForceFiltered, 'omitnan')];

sdForce = [ ...
    std(preForceFiltered, 'omitnan'); ...
    std(postForceFiltered, 'omitnan')];

cvForce = 100 * sdForce ./ meanForce;

condition = ["Pre-fatigue"; "Post-fatigue"];
file = [string(preFile); string(postFile)];
plateauStart = [preStart; postStart];
plateauStop = [preStop; postStop];

forceResults = table( ...
    condition, file, plateauStart, plateauStop, meanForce, sdForce, cvForce, ...
    'VariableNames', {'Condition', 'File', 'PlateauStart', 'PlateauStop', ...
    'MeanForce', 'SDForce', 'CVForce'});

if saveResults
    scriptFolder = fileparts(mfilename('fullpath'));
    outputFile = fullfile(scriptFolder, 'pre_post_force_cv_results.mat');
    save(outputFile, 'forceResults');
    fprintf('Results saved to: %s\n', outputFile);
else
    disp('Results were not saved because saveResults is false.');
end

disp(forceResults);

%% Plot both filtered force plateaus
figure('Color', 'w', 'Position', [100 100 1000 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact');

nexttile;
plot((0:numel(preForceRaw) - 1) / preData.fsamp, preForceRaw, ...
    'Color', [0.70 0.70 0.70]);
hold on;
plot((0:numel(preForceFiltered) - 1) / preData.fsamp, preForceFiltered, 'b');
hold off;
grid on;
xlabel('Time from plateau start (s)');
ylabel('Force in percentage of MVC');
title(sprintf('Pre-fatigue plateau, CV = %.2f%%', cvForce(1)));
legend('Raw force', 'Filtered force', 'Location', 'best');

nexttile;
plot((0:numel(postForceRaw) - 1) / postData.fsamp, postForceRaw, ...
    'Color', [0.70 0.70 0.70]);
hold on;
plot((0:numel(postForceFiltered) - 1) / postData.fsamp, postForceFiltered, 'r');
hold off;
grid on;
xlabel('Time from plateau start (s)');
ylabel('Force in percentage of MVC');
title(sprintf('Post-fatigue plateau, CV = %.2f%%', cvForce(2)));
legend('Raw force', 'Filtered force', 'Location', 'best');

%% Plot PRE versus POST CV
figure('Color', 'w', 'Position', [150 150 550 500]);
barHandle = bar([1 2], cvForce, 'FaceColor', 'flat');
barHandle.CData = [0.20 0.45 0.85; 0.85 0.30 0.25];

grid on;
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Force coefficient of variation (%)');
title('force CV');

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
function [forceRaw, forceFiltered, plateauStart, plateauStop] = extractFilteredPlateau(data, inputFile)
    force = data.force(:);
    plateauStart = round(data.plateau_start);
    plateauStop = round(data.plateau_stop);

    if plateauStart < 1 || plateauStop > numel(force) || plateauStart >= plateauStop
        error('Invalid plateau_start or plateau_stop in %s.', inputFile);
    end

    forceRaw = force(plateauStart:plateauStop);
    cutoffHz = 10;
    [b, a] = butter(5, cutoffHz / (data.fsamp / 2), 'low');
    forceFiltered = filtfilt(b, a, forceRaw);
end
