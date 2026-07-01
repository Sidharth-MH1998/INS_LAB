%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Band pass filter 

% Input: 
% signal: row-wise signal
% fsamp: sampling frequency

% Output:
% filteredsignal: row-wise filtered signal
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function filteredsignal = bandpassignals(signal,fsamp)
    [b,a] = butter(2, [20 500]/(fsamp/2)); % Bandpass Butterworth 2nd order, Cutoff 10-500Hz
    filteredsignal = filtfilt(b, a, signal.').';

end