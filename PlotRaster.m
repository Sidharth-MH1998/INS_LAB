%% Plot VM and VL motor unit spikes with force overlay
%choose the .MAT file to plot using the uigetfile.

%% prepare matlab workspace
clear; 
clc; 
close all;

%% Load MAT file
[fileName, filePath] = uigetfile('*.mat', 'Select MAT file');

if isequal(fileName, 0)
    disp('No file selected.');
    return;
end

data = load(fullfile(filePath, fileName));

fs = data.fsamp;
force = data.force(:);
nSamples = numel(force);
tForce = (0:nSamples - 1) / fs;

MUPulsesAll = {data.MUPulses_VM, data.MUPulses_VL};
muscleNames = {'Vastus Medialis', 'Vastus Lateralis'};

%% Raster plots
figure('Color', 'w');

for muscleIdx = 1:2
    MUPulses = MUPulsesAll{muscleIdx};
    nMUs = numel(MUPulses);
    colors = lines(nMUs);
    spikeCounts = zeros(1, nMUs);

    for mu = 1:nMUs
        spikes = MUPulses{mu};
        spikes = spikes(:);
        spikes = spikes(spikes >= 1 & spikes <= nSamples);
        spikeCounts(mu) = numel(spikes);
    end

    [sortedSpikeCounts, sortIdx] = sort(spikeCounts, 'descend'); %sorted mUS acc to no of spikes

    subplot(2, 1, muscleIdx);
    hold on;

    yyaxis left
    for row = 1:nMUs
        mu = sortIdx(row);
        spikes = MUPulses{mu};
        spikes = spikes(:);
        spikes = spikes(spikes >= 1 & spikes <= nSamples);
        tSpikes = (spikes - 1) / fs;

        line([tSpikes'; tSpikes'], ...
            repmat([row - 0.35; row + 0.35], 1, numel(tSpikes)),'Color', colors(mu, :),'LineStyle', '-','Marker', 'none');
    end

    ylabel(' motor units');
    ylim([0 nMUs + 1]);
    yticks(1:nMUs);
    labels = cell(1, nMUs);
    for row = 1:nMUs
        labels{row} = sprintf('MU %d (%d spikes)', ...
            sortIdx(row), sortedSpikeCounts(row));
    end
    yticklabels(labels);

    yyaxis right
    plot(tForce, force, 'k', 'LineWidth', 1.5);
    ylabel('Force (% MVC)');

    xlabel('Time (s)');
    title(muscleNames{muscleIdx} );
    xlim([0 tForce(end)]);
    grid on;
    hold off;
end

sgtitle('Raster plot with force ');
