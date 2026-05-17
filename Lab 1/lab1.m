%% Lab 1: Line Codes - Digital Baseband Modulation
% This script generates random bits and modulates them using different
% line coding schemes, then plots the waveforms and their PSDs.

clc; clear; close all;

%% ========== Parameters ==========
N = 20;           % Number of bits
Ts = 1;           % Symbol period (seconds)
fs = 100;         % Samples per second (oversampling factor = fs*Ts = 100 samples/bit)
spb = fs * Ts;    % Samples per bit

% Generate random binary sequence
bits = randi([0, 1], 1, N);

% Time axis for waveform
t = (0 : N*spb - 1) / fs;

%% ========== Line Code Encoding Functions ==========

% --- 1. Polar NRZ ---
% 1 -> +1, 0 -> -1
polar_nrz = zeros(1, N*spb);
for i = 1:N
    if bits(i) == 1
        polar_nrz((i-1)*spb+1 : i*spb) = 1;
    else
        polar_nrz((i-1)*spb+1 : i*spb) = -1;
    end
end

% --- 2. Inverted Polar NRZ ---
% 1 -> -1, 0 -> +1 (inverted version)
inv_polar_nrz = -polar_nrz;

% --- 3. Polar RZ ---
% 1 -> +1 for first half, 0 for second half
% 0 -> -1 for first half, 0 for second half
polar_rz = zeros(1, N*spb);
half = spb / 2;
for i = 1:N
    if bits(i) == 1
        polar_rz((i-1)*spb+1 : (i-1)*spb+half) = 1;
    else
        polar_rz((i-1)*spb+1 : (i-1)*spb+half) = -1;
    end
    % Second half remains zero (return to zero)
end

% --- 4. Bipolar NRZ (AMI - Alternate Mark Inversion) ---
% 0 -> 0, alternating 1 -> +1 or -1
bipolar_nrz = zeros(1, N*spb);
last_sign = -1;
for i = 1:N
    if bits(i) == 1
        last_sign = -last_sign;
        bipolar_nrz((i-1)*spb+1 : i*spb) = last_sign;
    end
    % 0 stays at 0
end

% --- 5. Bipolar RZ ---
% Same as Bipolar NRZ but each pulse occupies only half the bit period
bipolar_rz = zeros(1, N*spb);
last_sign2 = -1;
for i = 1:N
    if bits(i) == 1
        last_sign2 = -last_sign2;
        bipolar_rz((i-1)*spb+1 : (i-1)*spb+half) = last_sign2;
    end
end

% --- 6. Manchester Encoding ---
% 1 -> +1 first half, -1 second half
% 0 -> -1 first half, +1 second half
manchester = zeros(1, N*spb);
for i = 1:N
    if bits(i) == 1
        manchester((i-1)*spb+1 : (i-1)*spb+half) = 1;
        manchester((i-1)*spb+half+1 : i*spb)      = -1;
    else
        manchester((i-1)*spb+1 : (i-1)*spb+half) = -1;
        manchester((i-1)*spb+half+1 : i*spb)      = 1;
    end
end

%% ========== Figure 1: Waveforms ==========
figure('Name','Line Code Waveforms','NumberTitle','off','Position',[100 50 900 800]);

signals   = {polar_nrz, inv_polar_nrz, polar_rz, bipolar_nrz, bipolar_rz, manchester};
titles    = {'Polar NRZ', 'Inverted Polar NRZ', 'Polar RZ', ...
             'Bipolar NRZ (AMI)', 'Bipolar RZ', 'Manchester'};

for k = 1:6
    subplot(6,1,k);
    plot(t, signals{k}, 'b', 'LineWidth', 1.2);
    title(titles{k}, 'FontSize', 9);
    ylim([-1.5, 1.5]);
    xlim([0, N*Ts]);
    ylabel('Amplitude');
    grid on;
end
xlabel('Time (s)');
annotation('textbox', [0 0.97 1 0.03], 'String', ['Line Code Waveforms | Bits: [' num2str(bits) ']'], ...
    'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'EdgeColor', 'none');

%% ========== Figure 2: Power Spectral Density ==========
figure('Name','Power Spectral Density','NumberTitle','off','Position',[100 50 900 800]);

for k = 1:6
    subplot(6,1,k);
    % Use pwelch to estimate PSD
    [pxx, f] = pwelch(signals{k}, [], [], [], fs, 'centered'); %pwelch(x, window, noverlap, nfft, fs, spectrumtype)
    %pxx -output k - 6 line forms 
    %window default hamming 256, noverlap sample overlapping 50%, nfft no of fft same as
    %window 256
    plot(f, 10*log10(pxx), 'r', 'LineWidth', 1.2);
    title(['PSD: ' titles{k}], 'FontSize', 9);
    ylabel('Power/Hz (dB)');
    grid on;
    xlim([-fs/2, fs/2]);
end
xlabel('Frequency (Hz)');
annotation('textbox', [0 0.97 1 0.03], 'String', 'Power Spectral Density of Line Codes', ...
    'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'EdgeColor', 'none');

%% ========== Display bit sequence ==========
fprintf('Generated bit sequence (%d bits):\n', N);
disp(bits);
fprintf('\nScript completed successfully.\n');
fprintf('Figure 1: Waveforms of all 6 line codes.\n');
fprintf('Figure 2: PSD of all 6 line codes.\n');