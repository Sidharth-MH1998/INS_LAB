function filteredsignal = bandpassignals(signal,fsamp)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Band pass filter 
    
    % Input: signal , fsamp
    % Output:filteredsignal
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [b,a] = butter(2, [20 500]/(fsamp/2)); % Bandpass Butterworth 2nd order, Cutoff 20-500Hz
    filteredsignal = filtfilt(b, a, signal.').';

end