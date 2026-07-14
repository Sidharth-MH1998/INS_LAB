%% Plot all VL and VM channels from a combined MAT file
%plot the channels to identify the bad channels and visually inspect the
%channels .The .MAT file can be selected with the uiget file.

%% prepare workspace
clear; clc; close all;

%% Open a file selection window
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

    %% Channel orientation:
    % (1,1) invalid, (2,1)=Ch 1, (13,1)=Ch 12,
    % (1,2)=Ch 13, (13,2)=Ch 25, ..., (13,5)=Ch 64.


    for rowIdx = 1:size(SIG, 1)
        for colIdx = 1:size(SIG, 2)
            % Skip electrode position {1,1}
            if rowIdx == 1 && colIdx == 1
                continue;
            end

            % Get the signal from this electrode position.
            x = SIG{rowIdx, colIdx};

            % Skip empty channels.
            if isempty(x)
                continue;
            end

            channelNumber = channelNumber + 1;

            % Store channel number and electrode grid position.
            electrodeChannel = gridPositionToChannelNumber(rowIdx, colIdx);
            labels{channelNumber} = sprintf('Ch %d (%d,%d)', ...
                electrodeChannel, rowIdx, colIdx);

            % Convert the signal to a row vector and double format.
            x = double(x(:)');

            % Create the time vector in seconds.
            t = (0:length(x)-1) / fsamp;

            % Plot raw signal and shift it upward by channel number.
            plot(t, x + channelNumber);
            text(t(end), channelNumber, sprintf(' Ch %d', electrodeChannel), ...
                'FontSize', 8, 'VerticalAlignment', 'middle');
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

function channelNumber = gridPositionToChannelNumber(rowIdx, colIdx) 
    channelNumber = sub2ind([13, 5], rowIdx, colIdx) - 1;
end
