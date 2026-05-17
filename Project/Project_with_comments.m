clear all; close all; clc;

%% PARAMETERS
% Define the total number of bits to simulate (1 million bits for a smooth BER curve)
num_bits = 1e6; 
% Define the Signal-to-Noise Ratio (SNR) range in Decibels (dB) from 0 to 60 in steps of 3
SNR_dB = 0:3:60;
% Convert SNR from logarithmic (dB) scale to linear scale for use in noise power calculations
SNR_linear = 10.^(SNR_dB / 10);

%% CUSTOM IMPLEMENTATION
% Generate a uniform random sequence of 1s and 0s
bits = randi([0 1], 1, num_bits);

% Modulate
% 1. On-Off Keying (OOK): Bit 1 -> Amplitude 1, Bit 0 -> Amplitude 0
sig_ook = bits;
% 2. Phase Reversal Keying (PRK / BPSK): Antipodal signaling. Bit 1 -> +1, Bit 0 -> -1
sig_prk = 2 * bits - 1;
% 3. Binary Frequency Shift Keying (BFSK): Orthogonal signaling represented in the complex plane. 
% Bit 0 -> 1 (real axis), Bit 1 -> 1i (imaginary axis) ensuring cross-correlation is zero.
sig_bfsk = zeros(1, num_bits);
sig_bfsk(bits==0) = 1;
sig_bfsk(bits==1) = 1i;

% Signal power
% Calculate the average power of each modulated signal (Expected value of the squared magnitude)
pow_ook = mean(abs(sig_ook).^2);
pow_prk = mean(abs(sig_prk).^2);
pow_bfsk = mean(abs(sig_bfsk).^2);

% BER arrays
% Pre-allocate memory for the Bit Error Rate arrays to speed up the loop execution
BER_OOK_custom = zeros(1, length(SNR_dB));
BER_PRK_custom = zeros(1, length(SNR_dB));
BER_BFSK_custom = zeros(1, length(SNR_dB));

% Simulation
for k = 1:length(SNR_dB)
    % Generate Additive White Gaussian Noise (AWGN)
    % Real noise for 1D signals (OOK, PRK)
    noise_real = randn(1, num_bits);
    % Complex noise for 2D orthogonal signals (BFSK). Divided by sqrt(2) to normalize variance.
    noise_complex = (randn(1, num_bits) + 1i * randn(1, num_bits)) / sqrt(2);
    
    % Pass the signals through the AWGN channel. 
    % Noise is scaled by sqrt(Signal_Power / SNR_linear) to achieve the target SNR.
    rx_ook = sig_ook + sqrt(pow_ook / SNR_linear(k)) * noise_real;
    rx_prk = sig_prk + sqrt(pow_prk / SNR_linear(k)) * noise_real;
    rx_bfsk = sig_bfsk + sqrt(pow_bfsk / SNR_linear(k)) * noise_complex;
    
    % Receiver Detection (Thresholding)
    % OOK threshold is at 0.5 (midpoint between 0 and 1)
    det_ook = real(rx_ook) > 0.5;
    % PRK threshold is at 0 (midpoint between -1 and +1)
    det_prk = real(rx_prk) > 0;
    % BFSK threshold compares the imaginary part to the real part. 
    % If imaginary > real, it's closer to 1i (Bit 1), else closer to 1 (Bit 0).
    det_bfsk = imag(rx_bfsk) > real(rx_bfsk);
    
    % Calculate BER by comparing detected bits to original bits and dividing by total bits
    BER_OOK_custom(k) = sum(bits ~= det_ook) / num_bits;
    BER_PRK_custom(k) = sum(bits ~= det_prk) / num_bits;
    BER_BFSK_custom(k) = sum(bits ~= det_bfsk) / num_bits;
end

%% BUILT-IN IMPLEMENTATION
% Generate a new set of random bits for the built-in function verification
bits = randi([0 1], 1, num_bits);

% Use MATLAB's communications toolbox functions to modulate
sig_ook_bi = pammod(bits, 2);           % 2-PAM is equivalent to OOK/BPSK depending on offset
sig_prk_bi = pskmod(bits, 2);           % 2-PSK is identical to PRK/BPSK
sig_bfsk_bi = fskmod(bits, 2, 1, 2);    % 2-FSK with separation of 1 Hz and sampling frequency 2 Hz

% Calculate average power for the built-in modulated signals
pow_ook_bi = mean(abs(sig_ook_bi).^2);
pow_prk_bi = mean(abs(sig_prk_bi).^2);
pow_bfsk_bi = mean(abs(sig_bfsk_bi).^2);

% Pre-allocate BER arrays for built-in simulations
BER_OOK_bi = zeros(1, length(SNR_dB));
BER_PRK_bi = zeros(1, length(SNR_dB));
BER_BFSK_bi = zeros(1, length(SNR_dB));

for k = 1:length(SNR_dB)
    % Generate noise arrays again. Built-in FSK often outputs more samples, hence 2*num_bits
    noise_real = randn(1, num_bits);
    noise_bfsk = (randn(1, 2*num_bits) + 1i * randn(1, 2*num_bits)) / sqrt(2);
    
    % Add AWGN. Note: Using MATLAB's 'awgn' function directly for PRK as an alternative method
    rx_ook_bi = sig_ook_bi + sqrt(pow_ook_bi / SNR_linear(k)) * noise_real;
    rx_prk_bi = awgn(sig_prk_bi, SNR_dB(k), 'measured');
    rx_bfsk_bi = sig_bfsk_bi + sqrt(pow_bfsk_bi / SNR_linear(k)) * noise_bfsk;
    
    % Demodulate using MATLAB's built-in receiver functions
    det_ook_bi = pamdemod(rx_ook_bi, 2);
    det_prk_bi = pskdemod(rx_prk_bi, 2);
    det_bfsk_bi = fskdemod(rx_bfsk_bi, 2, 1, 2);
    
    % Calculate BER for built-in methods
    BER_OOK_bi(k) = sum(bits ~= det_ook_bi) / num_bits;
    BER_PRK_bi(k) = sum(bits ~= det_prk_bi) / num_bits;
    BER_BFSK_bi(k) = sum(bits ~= det_bfsk_bi) / num_bits;
end

%% PLOT
figure;
% Plot custom implementations with solid lines and distinct markers
semilogy(SNR_dB, BER_OOK_custom, 'b-o', 'LineWidth', 2, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_PRK_custom, 'r-*', 'LineWidth', 2, 'MarkerSize', 6);
semilogy(SNR_dB, BER_BFSK_custom, 'k-^', 'LineWidth', 2, 'MarkerSize', 6);
% Plot built-in implementations with dashed lines to show overlap/validation
semilogy(SNR_dB, BER_OOK_bi, 'b--s', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_PRK_bi, 'r--d', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_BFSK_bi, 'k--v', 'LineWidth', 1.5, 'MarkerSize', 5);

% Formatting the plot for readability
grid on; xlim([0 15]); ylim([1e-6 1]);
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('Part I: BER vs SNR for OOK, PRK, BFSK');
legend('OOK Custom', 'PRK Custom', 'BFSK Custom', ...
       'OOK Built-in', 'PRK Built-in', 'BFSK Built-in');
%% ========================================================================
%  PART II: Compare the Performance of M-ASK for M = 2, 4, 8
%  ========================================================================
disp('Running Part II: 2-ASK, 4-ASK, 8-ASK...');

% Define the constellation sizes to test
M_values = [2, 4, 8];
BER_MASK = zeros(length(M_values), length(SNR_dB));

for m_idx = 1:length(M_values)
    M      = M_values(m_idx);
    k_bits = log2(M);                     % Number of bits grouped per symbol
    num_sym = floor(num_bits / k_bits);   % Total number of symbols transmitted

    % --- Step 3: Generate random M-ary symbols and map to amplitudes ---
    % Symbol mapping: 0 -> -(M-1), 1 -> -(M-3), ..., (M-1) -> +(M-1)
    % This ensures minimum distance d = 2 between adjacent levels for all M.
    %   2-ASK: levels { -1, +1 }
    %   4-ASK: levels { -3, -1, +1, +3 }
    %   8-ASK: levels { -7, -5, -3, -1, +1, +3, +5, +7 }
    sym_in   = randi([0 M-1], 1, num_sym);       % Generate integer symbols from 0 to M-1
    sig_mask = 2 * sym_in - (M - 1);     % Map symbol index to discrete amplitude level
    pow_mask = mean(abs(sig_mask).^2);    % Average signal power of the M-ASK constellation

    for k = 1:length(SNR_dB)

        % Real-valued AWGN (ASK is a 1D real baseband signal, no imaginary component needed)
        noise = randn(1, num_sym);

        % Add scaled noise according to the specific M-ASK power and current SNR
        rx_mask = sig_mask + sqrt(pow_mask / SNR_linear(k)) * noise;

        % --- Step 5: Detection — round to nearest amplitude level ---
        % Reverse the mapping algebraicly: amplitude -> symbol index
        det_sym = round((rx_mask + (M - 1)) / 2);

        % Clamp decisions to the valid symbol range [0, M-1] to prevent out-of-bounds indexing
        det_sym = max(0, min(M-1, det_sym));

        % --- Steps 6-7: Convert symbols to bits manually and compute BER ---
        % No built-in functions used. Each symbol index is decomposed into
        % k_bits binary digits using repeated floor/mod (integer division).
        % This is equivalent to natural binary encoding of the symbol index.
        bits_in  = zeros(k_bits, num_sym);
        bits_out = zeros(k_bits, num_sym);
        for b = 1:k_bits
            % Extract bit (k_bits - b) from MSB down to LSB using bitwise math logic
            bits_in(b,:)  = floor(mod(sym_in,  2^(k_bits - b + 1)) / 2^(k_bits - b));
            bits_out(b,:) = floor(mod(det_sym, 2^(k_bits - b + 1)) / 2^(k_bits - b));
        end
        bits_in  = bits_in(:).';   % Flatten 2D bit matrix back to a 1D row vector for comparison
        bits_out = bits_out(:).';  % Flatten output matrix as well

        % Calculate Bit Error Rate for this specific M value at this SNR
        BER_MASK(m_idx, k) = sum(bits_in ~= bits_out) / length(bits_in);
    end
end

% --- Step 8: Plot Part II BER curves ---
figure;
semilogy(SNR_dB, BER_MASK(1,:), 'r-o', 'LineWidth', 2); hold on;
semilogy(SNR_dB, BER_MASK(2,:), 'b-s', 'LineWidth', 2);
semilogy(SNR_dB, BER_MASK(3,:), 'k-d', 'LineWidth', 2);
grid on; xlim([0 30]); ylim([1e-6 1]);
title('Part II: BER vs SNR for M-ary ASK (M = 2, 4, 8)');
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
legend('2-ASK', '4-ASK', '8-ASK', 'Location', 'southwest');


%% ========================================================================
%  PART III: Compare Performance of Rectangular BPSK, QPSK, 4-QAM
%            and overlay 4-ASK from Part II
%  ========================================================================
% Key design note:
%   All three schemes use the SAME minimum distance d = 2 between
%   adjacent constellation points, ensuring a fair performance comparison.
%
%   BPSK   constellation: { -1, +1 }              -> d = 2,  1 bit/symbol
%   QPSK   constellation: { ±1 ± j }              -> d = 2,  2 bits/symbol
%   4-QAM  constellation: { ±1 ± j } (identical) -> d = 2,  2 bits/symbol
%
%   Note: Rectangular QPSK and 4-QAM are mathematically equivalent when
%   both use the square { ±1 ± j } constellation with the same mapping.
%   Therefore they share a single simulation (one curve labelled QPSK/4-QAM).
%
%   4-ASK from Part II is overlaid for comparison (1D vs 2D modulation).
% =========================================================================
disp('Running Part III: BPSK, QPSK/4-QAM, and 4-ASK overlay...');

% ---- 3a. BPSK (same as PRK — included again here for self-contained Part III) ----
% 1 bit per symbol. Constellation on the real axis: bit 0 -> -1, bit 1 -> +1.
num_sym_bpsk = num_bits;
bits_bpsk    = randi([0 1], 1, num_sym_bpsk);
sig_bpsk     = 2 * bits_bpsk - 1;   % Symbols: {-1, +1}, d = 2
pow_bpsk     = mean(abs(sig_bpsk).^2); % Average power is explicitly 1.0

% ---- 3b. QPSK / 4-QAM (rectangular, 2 bits per symbol) ----
% Two independent BPSK streams sent on orthogonal carriers: the I (real) and Q (imaginary) axes.
%
%   Bit mapping per symbol (b1, b2):
%     b1 controls I branch: 0 -> -1, 1 -> +1
%     b2 controls Q branch: 0 -> -j, 1 -> +j
%
%   Constellation points { -1-j, -1+j, +1-j, +1+j }
%   Minimum distance between adjacent points = 2 (horizontal or vertical).
%   Minimum distance to diagonal neighbors   = 2*sqrt(2) > 2.
%
num_sym_qam = floor(num_bits / 2);         % Since 2 bits are consumed per symbol, total symbols is half
bits_qam    = randi([0 1], 2, num_sym_qam); % Matrix form: Row 1 = I-channel bits, Row 2 = Q-channel bits
sig_qam     = (2 * bits_qam(1,:) - 1) + 1i * (2 * bits_qam(2,:) - 1); % Combine I and Q into complex signal
pow_qam     = mean(abs(sig_qam).^2);        % Average power = E[I^2] + E[Q^2] = 1^2 + 1^2 = 2

% ---- Pre-allocate BER vectors for speed ----
BER_BPSK = zeros(1, length(SNR_dB));
BER_QAM  = zeros(1, length(SNR_dB));

% ---- Simulation loop ----
for k = 1:length(SNR_dB)

    % --- BPSK: real noise only (1D signal on the I-axis) ---
    noise_bpsk = randn(1, num_sym_bpsk);
    rx_bpsk    = sig_bpsk + sqrt(pow_bpsk / SNR_linear(k)) * noise_bpsk;

    % --- QPSK/4-QAM: complex AWGN (2D signal, noise independently corrupts both I and Q) ---
    noise_qam = (randn(1, num_sym_qam) + 1i * randn(1, num_sym_qam)) / sqrt(2);
    rx_qam    = sig_qam + sqrt(pow_qam / SNR_linear(k)) * noise_qam;

    % --- BPSK Detection ---
    % Decision threshold at 0 (midpoint of the -1 and +1 constellation states)
    det_bpsk = real(rx_bpsk) > 0;   % Logical check: > 0 maps to bit 1, < 0 maps to bit 0

    % --- QPSK/4-QAM Detection ---
    % I and Q branches are completely orthogonal so they are decoded independently.
    % Each branch acts as its own BPSK detector with a threshold at 0.
    det_qam_I    = real(rx_qam) > 0;         % Detected I bits (real axis)
    det_qam_Q    = imag(rx_qam) > 0;         % Detected Q bits (imaginary axis)
    det_qam_bits = [det_qam_I; det_qam_Q];   % Recombine into a 2 x num_sym_qam matrix

    % --- Compute BER ---
    % Count total bit errors and divide by total bits transmitted for each scheme
    BER_BPSK(k) = sum(bits_bpsk ~= det_bpsk)          / num_sym_bpsk;
    BER_QAM(k)  = sum(bits_qam(:) ~= det_qam_bits(:)) / (2 * num_sym_qam);
end

% ---- Step 8: Plot Part III ----
figure;
semilogy(SNR_dB, BER_BPSK,       'r-*',  'LineWidth', 2); hold on;
semilogy(SNR_dB, BER_QAM,        'b-s',  'LineWidth', 2);
semilogy(SNR_dB, BER_MASK(2,:),  'k-d',  'LineWidth', 2); % Brings in the 4-ASK data previously computed in Part II
grid on; xlim([0 25]); ylim([1e-6 1]);
title('Part III: BER vs SNR — BPSK, QPSK/4-QAM, and 4-ASK (overlay)');
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
legend('BPSK (1 bit/sym)', 'QPSK / 4-QAM (2 bits/sym)', ...
       '4-ASK (2 bits/sym, from Part II)', 'Location', 'southwest');

disp('Simulation Complete!');