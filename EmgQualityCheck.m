%% Plot all VL and VM channels from a combined MAT file

% prepare workspace
clear; clc; close all;

% Open a file selection window
[fileName, filePath] = uigetfile('*_combined.mat', 'Select combined MAT file');

if isequal(fileName, 0)
    disp('No file selected.');
    return;
end

% Load the selected combined MAT file.
load(fullfile(filePath, fileName));

%% plot
figure('Color', 'w');

% Plot VL channels.
subplot(1, 2, 1);
plot_emg_channels(SIG_VL, fsamp, 'Vastus Lateralis');

% Plot VM channels.
subplot(1, 2, 2);
plot_emg_channels(SIG_VM, fsamp, ['Vastus Medialis' ...
    '']);

% Add the selected file name as the main figure title.
sgtitle("Raw EMG visualisation");

%% Function to plot all channels from one EMG cell array.
function plot_emg_channels(SIG, fsamp, muscleName)

    hold on;

    % Count how many valid channels are plotted.
    channelNumber = 0;

    % Prepare labels for the y-axis channel names.
    labels = cell(numel(SIG) - 1, 1);

    % Loop through all rows of the electrode grid.
    for c = 1:size(SIG, 1)
        % Loop through all columns of the electrode grid.
        for r = 1:size(SIG, 2)
            % Skip electrode position {1,1}, because it is invalid.
            if r == 1 && c == 1
                continue;
            end

            % Get the signal from this electrode position.
            x = SIG{c, r};

            % Skip empty channels.
            if isempty(x)
                continue;
            end

            channelNumber = channelNumber + 1;

            % Store the electrode row and column as the y-axis label.
            labels{channelNumber} = sprintf('%d,%d', c, r);

            % Convert the signal to a row vector and double format.
            x = double(x(:)');

            % Create the time vector in seconds.
            t = (0:length(x)-1) / fsamp;

            % Plot raw signal and shift it upward by channel number.
            plot(t, x + channelNumber);
        end
    end

    hold off;
    grid on;
    ylim([0 channelNumber + 1]);
    yticks(1:channelNumber);
    yticklabels(labels(1:channelNumber));
    xlabel('Time (s)');
    ylabel([muscleName ' channels']);
    title(muscleName );
end
