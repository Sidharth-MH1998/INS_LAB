%% Calculate instantaneous firing rate
% Select one combined PRE/POST MAT file .
% The file must contain MUPulses_VM, MUPulses_VL, force, fsamp, and split_sample.
% Instantaneous firing rate is calculated from consecutive motor-unit
% discharges. Results are displayed, plotted, and optionally saved.

%% USER SETTING: choose whether to save the result MAT file
saveResults = false; % true = save results , false = do not save results

%% Prepare the MATLAB session
close all;
clc;

if ~islogical(saveResults) || ~isscalar(saveResults)
    error('saveResults must be one logical value: true or false.');
end

%% Select one split PRE/POST file
[selectedFile, selectedPath] = uigetfile( ...
    {'*_combined.mat', 'combined MAT files (*_combined.mat)'}, ...
    'Select a combined file file');

if isequal(selectedFile, 0)
    disp('No file selected.');
    return;
end

%% Process the selected participant file
inputFile = fullfile(selectedPath, selectedFile); %combine folder and file
data = load(inputFile); % load data
validateInputData(data, inputFile); % validate the file

fsamp = data.fsamp;
splitSample = round(data.split_sample);
splitTimeSeconds = (splitSample - 1) / fsamp;

instantaneousFiringRate = struct();
instantaneousFiringRate.sourceFile = inputFile;
instantaneousFiringRate.fsamp = fsamp;
instantaneousFiringRate.splitSample = splitSample;
instantaneousFiringRate.splitTimeSeconds = splitTimeSeconds;
instantaneousFiringRate.force = data.force(:);
instantaneousFiringRate.VM = calculateMuscleRates(data.MUPulses_VM, fsamp, splitSample);
instantaneousFiringRate.VL = calculateMuscleRates(data.MUPulses_VL, fsamp, splitSample);

%% Save and plot results
[inputPath, baseName] = fileparts(inputFile);
outputBaseName = [erase(baseName, '_combined') '_instantaneous_firing_rate'];
outputFile = fullfile(inputPath, [outputBaseName '.mat']);

if saveResults
    save(outputFile, 'instantaneousFiringRate');
    fprintf('Saved instantaneous firing rate data to:\n%s\n', outputFile);
else
    disp('Instantaneous firing rate data were not saved because saveResults is false.');
end

plotRates(instantaneousFiringRate, baseName);
plotMeanRates(instantaneousFiringRate, baseName);
plotSpikeCounts(instantaneousFiringRate, baseName);

%% Validate required input variables
function validateInputData(data, inputFile)
requiredVars = {'MUPulses_VM', 'MUPulses_VL', 'force', 'fsamp', 'split_sample'};

for varIdx = 1:numel(requiredVars)
    if ~isfield(data, requiredVars{varIdx})
        error('Missing "%s" in %s.', requiredVars{varIdx}, inputFile);
    end
end

if ~isnumeric(data.fsamp) || ~isscalar(data.fsamp) || ...
        ~isfinite(data.fsamp) || data.fsamp <= 0
    error('"fsamp" must be one positive finite number.');
end

if ~isnumeric(data.split_sample) || ~isscalar(data.split_sample) || ...
        ~isfinite(data.split_sample) || data.split_sample < 2
    error('"split_sample" must be one finite sample index greater than 1.');
end
end

%% Calculate instantaneous firing rate for one muscle
function muscleRates = calculateMuscleRates(MUPulses, fsamp, splitSample)
nMUs = numel(MUPulses);
muscleRates = repmat(struct( ...
    'mu', [], ...
    'spikeSamples', [], ...
    'rateHz', [], ...
    'preTimeSeconds', [], ...
    'preRateHz', [], ...
    'preMeanRateHz', [], ...
    'preSpikeCount', [], ...
    'postTimeSeconds', [], ...
    'postRateHz', [], ...
    'postMeanRateHz', [], ...
    'postSpikeCount', []), nMUs, 1);

for muIdx = 1:nMUs
    pulses = unique(round(MUPulses{muIdx}(:)));
    pulses = pulses(isfinite(pulses) & pulses >= 1);

    % Each rate belongs to the second discharge in its inter-spike interval.
    intervalSamples = diff(pulses);  %diff between pulses and teh arte assigned to the second
    intervalStarts = pulses(1:end - 1); 
    ratePulseSamples = pulses(2:end);

    % Do not calculate one artificial long interval across the PRE/POST gap.
    sameSegment = (intervalStarts < splitSample & ratePulseSamples < splitSample) | ...
        (intervalStarts >= splitSample & ratePulseSamples >= splitSample);

    intervalSamples = intervalSamples(sameSegment);
    ratePulseSamples = ratePulseSamples(sameSegment);

    rateHz = fsamp ./ intervalSamples; %instantaneous firing rate

    %seperate pre and post
    preMask = ratePulseSamples < splitSample;
    postMask = ratePulseSamples >= splitSample;
    preSpikeCount = sum(pulses < splitSample);
    postSpikeCount = sum(pulses >= splitSample);

    % stores everything
    muscleRates(muIdx).mu = muIdx;
    muscleRates(muIdx).spikeSamples = pulses;
    muscleRates(muIdx).rateHz = rateHz;

    muscleRates(muIdx).preTimeSeconds = ...
        (ratePulseSamples(preMask) - 1) / fsamp;
    muscleRates(muIdx).preRateHz = rateHz(preMask);
    muscleRates(muIdx).preMeanRateHz = mean(rateHz(preMask), 'omitnan');
    muscleRates(muIdx).preSpikeCount = preSpikeCount;
    muscleRates(muIdx).postTimeSeconds = ...
        (ratePulseSamples(postMask) - splitSample) / fsamp;
    muscleRates(muIdx).postRateHz = rateHz(postMask);
    muscleRates(muIdx).postMeanRateHz = mean(rateHz(postMask), 'omitnan');
    muscleRates(muIdx).postSpikeCount = postSpikeCount;
end
end

%% Plot instantaneous firing rates with force
function plotRates(results, fileName)
figure('Color', 'w', 'Position', [100 100 1200 750]);
muscleNames = {'VM', 'VL'};
allMotorUnits = [results.VM; results.VL];
rateCells = arrayfun(@(x) [x.preRateHz(:); x.postRateHz(:)], allMotorUnits, ...
    'UniformOutput', false);
allRates = vertcat(rateCells{:});
rateLimits = paddedLimits(allRates);
forceLimits = paddedLimits(results.force);
preForce = results.force(1:results.splitSample - 1);
postForce = results.force(results.splitSample:end);
preForceTime = (0:numel(preForce) - 1) / results.fsamp;
postForceTime = (0:numel(postForce) - 1) / results.fsamp;

for muscleIdx = 1:numel(muscleNames)
    muscleName = muscleNames{muscleIdx};
    rates = results.(muscleName);

    ax = subplot(2, 2, 2 * muscleIdx - 1);
    hold(ax, 'on');
    colors = lines(max(numel(rates), 1));

    yyaxis(ax, 'left');
    for muIdx = 1:numel(rates)
        plot(ax, rates(muIdx).preTimeSeconds, rates(muIdx).preRateHz, '.-', ...
            'Color', colors(muIdx, :), ...
            'DisplayName', sprintf('MU %d', rates(muIdx).mu));
    end

    ylim(ax, rateLimits);
    ylabel(ax, 'Instantaneous firing rate (Hz)');

    yyaxis(ax, 'right');
    plot(ax, preForceTime, preForce, 'k-', 'LineWidth', 1, ...
        'DisplayName', 'Force');
    ylim(ax, forceLimits);
    ylabel(ax, 'Force');

    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time (s)');
    title(ax, [muscleName ' Pre-fatigue']);
   

    ax = subplot(2, 2, 2 * muscleIdx);
    hold(ax, 'on');

    yyaxis(ax, 'left');
    for muIdx = 1:numel(rates)
        plot(ax, rates(muIdx).postTimeSeconds, rates(muIdx).postRateHz, '.-', ...
            'Color', colors(muIdx, :), ...
            'DisplayName', sprintf('MU %d', rates(muIdx).mu));
    end

    ylim(ax, rateLimits);
    ylabel(ax, 'Instantaneous firing rate (Hz)');

    yyaxis(ax, 'right');
    plot(ax, postForceTime, postForce, 'k-', 'LineWidth', 1, ...
        'DisplayName', 'Force');
    ylim(ax, forceLimits);
    ylabel(ax, 'Force');

    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'Time (s)');
    title(ax, [muscleName ' Post-fatigue']);
    
end

sgtitle(['Instantaneous firing rate: ' strrep(fileName, '_', '\_')]);
end

%% Plot PRE versus POST mean firing rates
function plotMeanRates(results, fileName)
figure('Color', 'w', 'Position', [150 150 1000 500]);
muscleNames = {'VM', 'VL'};
muscleColors = {[0.20 0.45 0.85], [0.85 0.30 0.25]};
allMeanRates = [[results.VM.preMeanRateHz], [results.VM.postMeanRateHz],[results.VL.preMeanRateHz], [results.VL.postMeanRateHz]];
meanRateLimits = paddedLimits([0, allMeanRates]);

for muscleIdx = 1:numel(muscleNames)
    muscleName = muscleNames{muscleIdx};
    rates = results.(muscleName);
    meanRates = [[rates.preMeanRateHz]', [rates.postMeanRateHz]'];
    muNumbers = [rates.mu];

    ax = subplot(1, 2, muscleIdx);
    bars = bar(ax, muNumbers, meanRates, ...
        'grouped');
    bars(1).FaceColor = muscleColors{muscleIdx};
    bars(2).FaceColor = min(muscleColors{muscleIdx} + 0.35, 1);
    grid(ax, 'on');
    xlabel(ax, 'Motor unit');
    ylabel(ax, 'Mean firing rate (Hz)');
    title(ax, [muscleName ' Mean firing rate']);
    xticks(ax, muNumbers);
    ylim(ax, meanRateLimits);
    legend(ax, {'Pre-fatigue', 'Post-fatigue'}, 'Location', 'best');

    for conditionIdx = 1:numel(bars)
        for muIdx = 1:numel(muNumbers)
            value = meanRates(muIdx, conditionIdx);
            if isfinite(value)
                text(ax, bars(conditionIdx).XEndPoints(muIdx), ...
                    bars(conditionIdx).YEndPoints(muIdx), ...
                    sprintf('%.2f ', value), ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom');
            end
        end
    end
end

sgtitle(['Mean firing rate comparison: ' strrep(fileName, '_', '\_')]);
end

%% Create padded axis limits
function limits = paddedLimits(values)
values = values(isfinite(values));

if isempty(values)
    limits = [0 1];
    return;
end

minimum = min(values);
maximum = max(values);

if minimum == maximum
    padding = max(abs(minimum) * 0.05, 1);
else
    padding = 0.05 * (maximum - minimum);
end

limits = [minimum - padding, maximum + padding];
end

%% Plot PRE versus POST spike counts
function plotSpikeCounts(results, fileName)
figure('Color', 'w', 'Position', [200 200 1000 500]);
muscleNames = {'VM', 'VL'};
muscleColors = {[0.20 0.45 0.85], [0.85 0.30 0.25]};
allCounts = [[results.VM.preSpikeCount], [results.VM.postSpikeCount], ...
    [results.VL.preSpikeCount], [results.VL.postSpikeCount]];
countLimits = [0, max([allCounts, 1]) * 1.10];

for muscleIdx = 1:numel(muscleNames)
    muscleName = muscleNames{muscleIdx};
    rates = results.(muscleName);
    spikeCounts = [[rates.preSpikeCount]', [rates.postSpikeCount]'];
    muNumbers = [rates.mu];

    ax = subplot(1, 2, muscleIdx);
    bars = bar(ax, muNumbers, spikeCounts, 'grouped');
    bars(1).FaceColor = muscleColors{muscleIdx};
    bars(2).FaceColor = min(muscleColors{muscleIdx} + 0.35, 1);
    grid(ax, 'on');
    xlabel(ax, 'Motor unit');
    ylabel(ax, 'Number of spikes');
    title(ax, [muscleName ' Spike count']);
    xticks(ax, muNumbers);
    ylim(ax, countLimits);
    legend(ax, {'Pre-fatigue', 'Post-fatigue'}, 'Location', 'best');

    for conditionIdx = 1:numel(bars)
        for muIdx = 1:numel(muNumbers)
            text(ax, bars(conditionIdx).XEndPoints(muIdx), ...
                bars(conditionIdx).YEndPoints(muIdx), ...
                sprintf('%d', spikeCounts(muIdx, conditionIdx)), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom');
        end
    end
end

sgtitle(['Spike counts comparison: ' strrep(fileName, '_', '\_')]);
end
