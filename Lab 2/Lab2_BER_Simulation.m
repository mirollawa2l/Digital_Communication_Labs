% =========================================================
% Experiment 2: BER Simulation over AWGN Channel
% Introduction to Probability of Error Calculation using MATLAB
% Digital Communications Lab
% =========================================================

clear all; close all; clc;

% --- Simulation Parameters ---
N      = 1e6;       % Number of bits per SNR point
SNR_dB = 0:2:30;   % SNR range: 0 to 30 dB in steps of 2 dB
BER    = [];        % Initialize BER results vector

% --- Main BER Simulation Loop (iterates over each SNR value) ---
for snr = SNR_dB

    % Step 1: Generate random binary data vector (0s and 1s)
    bits = randi([0 1], 1, N);

    % Step 2: Calculate transmitted signal power
    % (bits are 0 or 1, so power is NOT unity - must be measured)
    P_signal = mean(bits .^ 2);            % Measured signal power ~ 0.5
    SNR_lin  = 10 ^ (snr / 10);           % Convert SNR from dB to linear
    sigma    = sqrt(P_signal / SNR_lin);   % Noise standard deviation

    % Step 3: Add AWGN noise to the transmitted bits
    noise       = sigma * randn(1, N);     % Gaussian noise with correct power
    Rx_sequence = bits + noise;            % Received noisy signal

    % Alternatively, using MATLAB's built-in awgn function:
    % Rx_sequence = awgn(bits, snr, 'measured');
    % ('measured' tells awgn to measure actual signal power, not assume 1W)

    % Step 4: Decision device - detect bits using threshold = 0.5
    % (midpoint between 0 and 1; uses relational operator for efficiency)
    detected_bits = (Rx_sequence >= 0.5);  % Returns logical 1 or 0

    % Step 5: Compare original and detected bits, count errors
    % xor returns 1 wherever bits differ (i.e., an error occurred)
    num_errors = sum(xor(bits, detected_bits));
    prob_error = num_errors / N;           % BER = errors / total bits

    % Step 6: Save probability of error for this SNR into BER matrix
    BER = [BER, prob_error];

end

% Step 7: Plot the BER curve against SNR using semilogy
figure;
semilogy(SNR_dB, BER, 'b-o', 'LineWidth', 2, 'MarkerSize', 6);
grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('BER vs SNR for Binary Signaling over AWGN Channel');
legend('Simulated BER');
xlim([0 20]);
ylim([1e-6 1]);
