function outputFile = plot_instantaneous_firing_rate(inputFile)
%PLOT_INSTANTANEOUS_FIRING_RATE Calculate, save, and plot MU firing rates.
%   plot_instantaneous_firing_rate() selects a *_splited.mat file using
%   uigetfile. Instantaneous firing rate is calculated from consecutive
%   motor-unit discharges and saved as *_instantaneous_firing_rate.mat.
%
%   plot_instantaneous_firing_rate(inputFile) processes the supplied file.

if nargin < 1 || isempty(inputFile)
    [fileName, filePath] = uigetfile( ...
        '*_splited.mat', 'Select a split motor-unit data file');

    if isequal(fileName, 0)
        disp('No file selected.');
        outputFile = '';
        return;
    end

    inputFile = fullfile(filePath, fileName);
end

data = load(inputFile);
validateInputData(data, inputFile);

fsamp = data.fsamp;
splitSample = round(data.split_sample);
splitTimeSeconds = (splitSample - 1) / fsamp;

instantaneousFiringRate = struct();
instantaneousFiringRate.sourceFile = inputFile;
instantaneousFiringRate.fsamp = fsamp;
instantaneousFiringRate.splitSample = splitSample;
instantaneousFiringRate.splitTimeSeconds = splitTimeSeconds;
instantaneousFiringRate.force = data.force(:);
instantaneousFiringRate.VM = calculateMuscleRates( ...
    data.MUPulses_VM, fsamp, splitSample);
instantaneousFiringRate.VL = calculateMuscleRates( ...
    data.MUPulses_VL, fsamp, splitSample);

[inputPath, baseName] = fileparts(inputFile);
outputBaseName = [erase(baseName, '_splited') '_instantaneous_firing_rate'];
outputFile = fullfile(inputPath, [outputBaseName '.mat']);
save(outputFile, 'instantaneousFiringRate');

plotRates(instantaneousFiringRate, baseName);
plotMeanRates(instantaneousFiringRate, baseName);
plotSpikeCounts(instantaneousFiringRate, baseName);
fprintf('Saved instantaneous firing rate data to:\n%s\n', outputFile);
end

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

function muscleRates = calculateMuscleRates(MUPulses, fsamp, splitSample)
nMUs = numel(MUPulses);
muscleRates = repmat(struct( ...
    'mu', [], ...
    'spikeSamples', [], ...
    'pulseSamples', [], ...
    'timeSeconds', [], ...
    'rateHz', [], ...
    'meanRateHz', [], ...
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
    intervalSamples = diff(pulses);
    intervalStarts = pulses(1:end - 1);
    ratePulseSamples = pulses(2:end);

    % Do not calculate one artificial long interval across the PRE/POST gap.
    sameSegment = (intervalStarts < splitSample & ratePulseSamples < splitSample) | ...
        (intervalStarts >= splitSample & ratePulseSamples >= splitSample);
    intervalSamples = intervalSamples(sameSegment);
    ratePulseSamples = ratePulseSamples(sameSegment);
    rateHz = fsamp ./ intervalSamples;
    timeSeconds = (ratePulseSamples - 1) / fsamp;

    preMask = ratePulseSamples < splitSample;
    postMask = ratePulseSamples >= splitSample;
    preSpikeCount = sum(pulses < splitSample);
    postSpikeCount = sum(pulses >= splitSample);

    muscleRates(muIdx).mu = muIdx;
    muscleRates(muIdx).spikeSamples = pulses;
    muscleRates(muIdx).pulseSamples = ratePulseSamples;
    muscleRates(muIdx).timeSeconds = timeSeconds;
    muscleRates(muIdx).rateHz = rateHz;
    muscleRates(muIdx).meanRateHz = mean(rateHz, 'omitnan');
    muscleRates(muIdx).preTimeSeconds = timeSeconds(preMask);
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

function plotRates(results, fileName)
figure('Color', 'w', 'Position', [100 100 1200 750]);
muscleNames = {'VM', 'VL'};
allMotorUnits = [results.VM; results.VL];
rateCells = arrayfun(@(x) x.rateHz(:), allMotorUnits, ...
    'UniformOutput', false);
allRates = vertcat(rateCells{:});
rateLimits = paddedLimits(allRates);
forceLimits = paddedLimits(results.force);

for muscleIdx = 1:numel(muscleNames)
    muscleName = muscleNames{muscleIdx};
    rates = results.(muscleName);

    ax = subplot(2, 1, muscleIdx);
    hold(ax, 'on');
    colors = lines(max(numel(rates), 1));

    for muIdx = 1:numel(rates)
        plot(ax, rates(muIdx).timeSeconds, rates(muIdx).rateHz, '.-', ...
            'Color', colors(muIdx, :), ...
            'DisplayName', sprintf('MU %d', rates(muIdx).mu));
    end

    yyaxis(ax, 'right');
    forceTime = (0:numel(results.force) - 1) / results.fsamp;
    plot(ax, forceTime, results.force, 'k-', 'LineWidth', 1, ...
        'DisplayName', 'Force');
    ylabel(ax, 'Force');
    ylim(ax, forceLimits);

    yyaxis(ax, 'left');
    ylim(ax, rateLimits);
    xline(ax, results.splitTimeSeconds, 'k--', 'LineWidth', 1.5, ...
        'Label', 'PRE / POST split', 'HandleVisibility', 'off');
    hold(ax, 'off');
    grid(ax, 'on');
    ylabel(ax, 'Instantaneous firing rate (Hz)');
    title(ax, [muscleName ' motor units']);
    legend(ax, 'Location', 'bestoutside');
end

xlabel('Trial time (s)');
sgtitle(['Instantaneous firing rate: ' strrep(fileName, '_', '\_')]);
end

function plotMeanRates(results, fileName)
figure('Color', 'w', 'Position', [150 150 1000 500]);
muscleNames = {'VM', 'VL'};
muscleColors = {[0.20 0.45 0.85], [0.85 0.30 0.25]};
allMeanRates = [[results.VM.preMeanRateHz], [results.VM.postMeanRateHz], ...
    [results.VL.preMeanRateHz], [results.VL.postMeanRateHz]];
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
    title(ax, [muscleName ' PRE versus POST mean firing rate']);
    xticks(ax, muNumbers);
    ylim(ax, meanRateLimits);
    legend(ax, {'PRE', 'POST'}, 'Location', 'best');

    for conditionIdx = 1:numel(bars)
        for muIdx = 1:numel(muNumbers)
            value = meanRates(muIdx, conditionIdx);
            if isfinite(value)
                text(ax, bars(conditionIdx).XEndPoints(muIdx), ...
                    bars(conditionIdx).YEndPoints(muIdx), ...
                    sprintf('%.2f Hz', value), ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom');
            end
        end
    end
end

sgtitle(['PRE versus POST mean firing rate: ' strrep(fileName, '_', '\_')]);
end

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
    title(ax, [muscleName ' PRE versus POST spike count']);
    xticks(ax, muNumbers);
    ylim(ax, countLimits);
    legend(ax, {'PRE', 'POST'}, 'Location', 'best');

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

sgtitle(['PRE versus POST spike counts: ' strrep(fileName, '_', '\_')]);
end
