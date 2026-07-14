%% Plot channels before and after preprocessing
%plot the frequency spectrum of the selected channels pre and post
%filtering. The channel can be changed in the user settings.The .MAT file
%can be selected with the uigetfile.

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

%% user settings
EmgChan = SIG_VL{1,2}; % choose channel of interest

%% apply filters
Emg = bandpassignals(EmgChan, fsamp);
Emg = adaptiveNotchFilter(Emg, fsamp, [48 52], 3,3);

%% plot before and after filtering
plotFreqSpectrumComparison(EmgChan, Emg, fsamp)
plotEmgComparison(EmgChan, Emg, fsamp)

%% function for plotting frequency spectra
function plotFreqSpectrumComparison(rawSignal, filteredSignal, fs)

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
y = fftshift(fft(signal)); %time domain to freq domain
freq = (-n/2:n/2-1).*(fs/n);
power = abs(y).^2./n;

end
