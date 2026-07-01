%% Plot instantaneous firing rate for all participants
% Loads all *_combined.mat files in the root folder.
% Each file must contain MUPulses_VM, MUPulses_VL, force, fsamp, and split_sample.

%% Prepare the MATLAB session
close all;
clc;
clear;

%% Find all combined files in the root folder
scriptFolder = fileparts(mfilename('fullpath'));
selectedPath = scriptFolder;

% Find every participant combined file.
dataFiles = dir(fullfile(selectedPath, '*combined.mat'));

%% Prepare variables
nParticipants = numel(dataFiles);
participantNames = strings(nParticipants, 1);
preMeanFiringRate = NaN(nParticipants, 1);
postMeanFiringRate = NaN(nParticipants, 1);

%% Load each participant and plot instantaneous firing rate
for fileIdx = 1:numel(dataFiles)
    fileName = dataFiles(fileIdx).name;
    inputFile = fullfile(selectedPath, fileName);

    % Load one participant file at a time.
    data = load(inputFile);

    fsamp = data.fsamp;

    % split_sample marks where pre-fatigue ends and post-fatigue starts.
    splitSample = round(data.split_sample);

    % Store results for this participant in one structure.
    IFR = struct();
    IFR.sourceFile = inputFile;
    IFR.fsamp = fsamp;
    IFR.splitSample = splitSample;
    IFR.force = data.force(:);

    % Calculate instantaneous firing rate separately for VM and VL.
    IFR.VM = calculateMuscleRates(data.MUPulses_VM, fsamp, splitSample);
    IFR.VL = calculateMuscleRates(data.MUPulses_VL, fsamp, splitSample);

    [~, baseName] = fileparts(inputFile);
    participantNames(fileIdx) = erase(baseName, '_combined');

    % Mean firing rate across all VM and VL motor units for this participant.
    [preMeanFiringRate(fileIdx), postMeanFiringRate(fileIdx)] = ...
        calculateParticipantMeanRate(IFR);

    % Make the IFR plot for this participant.
    plotRates(IFR, baseName);
end

%% Plot mean firing rate summaries
plotParticipantMeanRate(participantNames, preMeanFiringRate, postMeanFiringRate);
plotOverallMeanRate(preMeanFiringRate, postMeanFiringRate);


%% Calculate instantaneous firing rate for one muscle
function muscleRates = calculateMuscleRates(MUPulses, fsamp, splitSample)
nMUs = numel(MUPulses);
%create a struct for storing data
muscleRates = repmat(struct( ...
    'mu', [], ...
    'preTimeSeconds', [], ...
    'preRateHz', [], ...
    'postTimeSeconds', [], ...
    'postRateHz', []), nMUs, 1);

for muIdx = 1:nMUs
    % Get spike sample numbers for one motor unit.
    pulses = MUPulses{muIdx}(:);

    % Time between consecutive spikes, in samples.
    intervalSamples = diff(pulses);
    %firing rate assigned to the second spike of each pair
    intervalStarts = pulses(1:end - 1);
    ratePulseSamples = pulses(2:end);

    % Remove only the interval that crosses from pre-fatigue to post-fatigue.
    sameSegment = (intervalStarts < splitSample & ratePulseSamples < splitSample) | ...
        (intervalStarts >= splitSample & ratePulseSamples >= splitSample);

    intervalSamples = intervalSamples(sameSegment);
    ratePulseSamples = ratePulseSamples(sameSegment);

    % Instantaneous firing rate = sampling frequency / inter-spike interval.
    rateHz = fsamp ./ intervalSamples;

    % Separate rates into pre-fatigue and post-fatigue.
    preMask = ratePulseSamples < splitSample;
    postMask = ratePulseSamples >= splitSample;

    % Save time and rate values for plotting.
    muscleRates(muIdx).mu = muIdx;

    muscleRates(muIdx).preTimeSeconds = (ratePulseSamples(preMask) - 1) / fsamp;
    muscleRates(muIdx).preRateHz = rateHz(preMask);

    muscleRates(muIdx).postTimeSeconds = (ratePulseSamples(postMask) - splitSample) / fsamp;
    muscleRates(muIdx).postRateHz = rateHz(postMask);
end
end

%% Calculate participant mean firing rate
function [preMeanRate, postMeanRate] = calculateParticipantMeanRate(IFR)
allMotorUnits = [IFR.VM; IFR.VL];

%empty cells to store values
preRateCells = cell(numel(allMotorUnits), 1);
postRateCells = cell(numel(allMotorUnits), 1);

for muIdx = 1:numel(allMotorUnits)
    preRateCells{muIdx} = allMotorUnits(muIdx).preRateHz(:);
    postRateCells{muIdx} = allMotorUnits(muIdx).postRateHz(:);
end

preRates = vertcat(preRateCells{:});
postRates = vertcat(postRateCells{:});

preMeanRate = mean(preRates, 'omitnan');
postMeanRate = mean(postRates, 'omitnan');
end

%% Plot instantaneous firing rates with force
function plotRates(IFR, fileName)
figure('Color', 'w', 'Position', [100 100 1200 750]);

muscleNames = {'VM', 'VL'};

% Split force into pre-fatigue and post-fatigue parts.
preForce = IFR.force(1:IFR.splitSample - 1);
postForce = IFR.force(IFR.splitSample:end);
preForceTime = (0:numel(preForce) - 1) / IFR.fsamp;
postForceTime = (0:numel(postForce) - 1) / IFR.fsamp;

for muscleIdx = 1:numel(muscleNames)
    muscleName = muscleNames{muscleIdx};
    rates = IFR.(muscleName);
    colors = lines(max(numel(rates), 1));

    ax = subplot(2, 2, 2 * muscleIdx - 1);
    hold(ax, 'on');

    % Left axis: instantaneous firing rate for each motor unit.
    yyaxis(ax, 'left');
    for muIdx = 1:numel(rates)
        plot(ax, rates(muIdx).preTimeSeconds, rates(muIdx).preRateHz, '.-', ...
            'Color', colors(muIdx, :));
    end
    ylabel(ax, 'Instantaneous firing rate (Hz)');
    ylim([0 20]);

    % Right axis: force overlay.
    yyaxis(ax, 'right');
    plot(ax, preForceTime, preForce, 'k-', 'LineWidth', 1);
    ylabel(ax, 'Force (% MVC)');
    ylim([0 35]);

    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time (s)');
    title(ax, [muscleName ' Pre-fatigue']);

    ax = subplot(2, 2, 2 * muscleIdx);
    hold(ax, 'on');

    % Left axis: post-fatigue instantaneous firing rate.
    yyaxis(ax, 'left');
    for muIdx = 1:numel(rates)
        plot(ax, rates(muIdx).postTimeSeconds, rates(muIdx).postRateHz, '.-', ...
            'Color', colors(muIdx, :));
    end
    ylabel(ax, 'Instantaneous firing rate (Hz)');
    ylim([0 20]);

    % Right axis: post-fatigue force overlay.
    yyaxis(ax, 'right');
    plot(ax, postForceTime, postForce, 'k-', 'LineWidth', 1);
    ylabel(ax, 'Force (% MVC)');
    ylim([0 35]);

    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time (s)');
    title(ax, [muscleName ' Post-fatigue']);
end

sgtitle(['Instantaneous firing rate: ' strrep(fileName, '_', '\_')]);
end

%% Plot mean firing rate for each participant
function plotParticipantMeanRate(participantNames, preMeanRate, postMeanRate)
figure('Color', 'w');
hold on;

colors = lines(numel(participantNames));

for participantIdx = 1:numel(participantNames)
    plot([1 2], [preMeanRate(participantIdx) postMeanRate(participantIdx)], ...
        'o-', 'Color', colors(participantIdx, :), ...
        'LineWidth', 2, 'MarkerFaceColor', colors(participantIdx, :));
end

hold off;
grid on;
xlim([0.75 2.25]);
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Mean firing rate (Hz)');
title('Participant mean firing rate');
legend(cellstr(participantNames), 'Location', 'best', 'Interpreter', 'none');
end

%% Plot overall mean firing rate
function plotOverallMeanRate(preMeanRate, postMeanRate)
overallMeanRate = [mean(preMeanRate, 'omitnan'), mean(postMeanRate, 'omitnan')];

figure('Color', 'w');
bar(overallMeanRate);
grid on;
xticks([1 2]);
xticklabels({'Pre-fatigue', 'Post-fatigue'});
ylabel('Mean firing rate (Hz)');
title('Overall mean firing rate');

for barIdx = 1:numel(overallMeanRate)
    text(barIdx, overallMeanRate(barIdx), sprintf('%.2f Hz', overallMeanRate(barIdx)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
end
end
