%% Plot channels before and after preprocessing

% prepare workspace
clear; clc; close all;

%% Open a file selection window
[fileName, filePath] = uigetfile('*_combined.mat', 'Select combined MAT file');

if isequal(fileName, 0)
    disp('No file selected.');
    return;
end

% Load the selected combined MAT file.
load(fullfile(filePath, fileName));

%% user settings
EmgChan = SIG_VL{1,2}; % choose channel of interest

%% apply filters
Emg = bandpassignals(EmgChan, fsamp);
Emg = adaptiveNotchFilter(Emg, fsamp, [45 55], 9,3);

%% plot before and after filtering
plotFreqSpectrumComparison(EmgChan, Emg, fsamp)
plotEmgComparison(EmgChan, Emg, fsamp)

%% function for plotting frequency spectra
function plotFreqSpectrumComparison(rawSignal, filteredSignal, fs)

% Convert inputs to double row vectors so FFT handles row/column inputs consistently.
rawSignal = double(rawSignal(:).');
filteredSignal = double(filteredSignal(:).');

[rawFreq, rawPower] = getPowerSpectrum(rawSignal, fs);
[filteredFreq, filteredPower] = getPowerSpectrum(filteredSignal, fs);

figure
subplot(2,1,1)
plot(rawFreq, rawPower)
xlabel('Frequency (Hz)')
ylabel('Power')
title('Before filtering')
xlim([0 450])

subplot(2,1,2)
plot(filteredFreq, filteredPower)
xlabel('Frequency (Hz)')
ylabel('Power')
title('After filtering')
xlim([0 450])
end

function plotEmgComparison(rawSignal, filteredSignal, fs)

% Convert inputs to double row vectors so time axes and plots match signal length.
rawSignal = double(rawSignal(:).');
filteredSignal = double(filteredSignal(:).');
tRaw = (0:length(rawSignal)-1)./fs;
tFiltered = (0:length(filteredSignal)-1)./fs;

figure
plot(tRaw, rawSignal)
hold on
plot(tFiltered, filteredSignal)
hold off
xlabel('Time (s)')
ylabel('Amplitude')
title('EMG before and after filtering')
legend('Before filtering', 'After filtering')
end

function [freq, power] = getPowerSpectrum(signal, fs)

n = length(signal);
y = fftshift(fft(signal));
freq = (-n/2:n/2-1).*(fs/n);
power = abs(y).^2./n;

end
