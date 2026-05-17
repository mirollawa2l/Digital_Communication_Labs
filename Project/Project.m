clear all; close all; clc;

%% PARAMETERS
num_bits = 1e6;
SNR_dB = 0:3:60;
SNR_linear = 10.^(SNR_dB / 10);

%% CUSTOM IMPLEMENTATION
bits = randi([0 1], 1, num_bits);

% Modulate
sig_ook = bits;
sig_prk = 2 * bits - 1;
sig_bfsk = zeros(1, num_bits);
sig_bfsk(bits==0) = 1;
sig_bfsk(bits==1) = 1i;

% Signal power
pow_ook = mean(abs(sig_ook).^2);
pow_prk = mean(abs(sig_prk).^2);
pow_bfsk = mean(abs(sig_bfsk).^2);

% BER arrays
BER_OOK_custom = zeros(1, length(SNR_dB));
BER_PRK_custom = zeros(1, length(SNR_dB));
BER_BFSK_custom = zeros(1, length(SNR_dB));

% Simulation
for k = 1:length(SNR_dB)
    noise_real = randn(1, num_bits);
    noise_complex = (randn(1, num_bits) + 1i * randn(1, num_bits)) / sqrt(2);
    
    rx_ook = sig_ook + sqrt(pow_ook / SNR_linear(k)) * noise_real;
    rx_prk = sig_prk + sqrt(pow_prk / SNR_linear(k)) * noise_real;
    rx_bfsk = sig_bfsk + sqrt(pow_bfsk / SNR_linear(k)) * noise_complex;
    
    det_ook = real(rx_ook) > 0.5;
    det_prk = real(rx_prk) > 0;
    det_bfsk = imag(rx_bfsk) > real(rx_bfsk);
    
    BER_OOK_custom(k) = sum(bits ~= det_ook) / num_bits;
    BER_PRK_custom(k) = sum(bits ~= det_prk) / num_bits;
    BER_BFSK_custom(k) = sum(bits ~= det_bfsk) / num_bits;
end

%% BUILT-IN IMPLEMENTATION
bits = randi([0 1], 1, num_bits);

sig_ook_bi = pammod(bits, 2);
sig_prk_bi = pskmod(bits, 2);
sig_bfsk_bi = fskmod(bits, 2, 1, 2);

pow_ook_bi = mean(abs(sig_ook_bi).^2);
pow_prk_bi = mean(abs(sig_prk_bi).^2);
pow_bfsk_bi = mean(abs(sig_bfsk_bi).^2);

BER_OOK_bi = zeros(1, length(SNR_dB));
BER_PRK_bi = zeros(1, length(SNR_dB));
BER_BFSK_bi = zeros(1, length(SNR_dB));

for k = 1:length(SNR_dB)
    noise_real = randn(1, num_bits);
    noise_bfsk = (randn(1, 2*num_bits) + 1i * randn(1, 2*num_bits)) / sqrt(2);
    
    rx_ook_bi = sig_ook_bi + sqrt(pow_ook_bi / SNR_linear(k)) * noise_real;
    rx_prk_bi = awgn(sig_prk_bi, SNR_dB(k), 'measured');
    rx_bfsk_bi = sig_bfsk_bi + sqrt(pow_bfsk_bi / SNR_linear(k)) * noise_bfsk;
    
    det_ook_bi = pamdemod(rx_ook_bi, 2);
    det_prk_bi = pskdemod(rx_prk_bi, 2);
    det_bfsk_bi = fskdemod(rx_bfsk_bi, 2, 1, 2);
    
    BER_OOK_bi(k) = sum(bits ~= det_ook_bi) / num_bits;
    BER_PRK_bi(k) = sum(bits ~= det_prk_bi) / num_bits;
    BER_BFSK_bi(k) = sum(bits ~= det_bfsk_bi) / num_bits;
end

%% PLOT
figure;
semilogy(SNR_dB, BER_OOK_custom, 'b-o', 'LineWidth', 2, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_PRK_custom, 'r-*', 'LineWidth', 2, 'MarkerSize', 6);
semilogy(SNR_dB, BER_BFSK_custom, 'k-^', 'LineWidth', 2, 'MarkerSize', 6);
semilogy(SNR_dB, BER_OOK_bi, 'b--s', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_PRK_bi, 'r--d', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_BFSK_bi, 'k--v', 'LineWidth', 1.5, 'MarkerSize', 5);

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

M_values = [2, 4, 8];
BER_MASK = zeros(length(M_values), length(SNR_dB));

for m_idx = 1:length(M_values)
    M      = M_values(m_idx);
    k_bits = log2(M);                     % Number of bits per symbol
    num_sym = floor(num_bits / k_bits);   % Total number of symbols

    % --- Step 3: Generate random M-ary symbols and map to amplitudes ---
    % Symbol mapping: 0 -> -(M-1), 1 -> -(M-3), ..., (M-1) -> +(M-1)
    % This ensures minimum distance d = 2 between adjacent levels for all M.
    %   2-ASK: levels { -1, +1 }
    %   4-ASK: levels { -3, -1, +1, +3 }
    %   8-ASK: levels { -7, -5, -3, -1, +1, +3, +5, +7 }
    sym_in   = randi([0 M-1], 1, num_sym);
    sig_mask = 2 * sym_in - (M - 1);     % Map symbol index to amplitude level
    pow_mask = mean(abs(sig_mask).^2);    % Average signal power

    for k = 1:length(SNR_dB)

        % Real-valued AWGN (ASK is a 1D real baseband signal)
        noise = randn(1, num_sym);

        % Add scaled noise
        rx_mask = sig_mask + sqrt(pow_mask / SNR_linear(k)) * noise;

        % --- Step 5: Detection — round to nearest amplitude level ---
        % Reverse the mapping: amplitude -> symbol index
        det_sym = round((rx_mask + (M - 1)) / 2);

        % Clamp decisions to the valid symbol range [0, M-1]
        det_sym = max(0, min(M-1, det_sym));

        % --- Steps 6-7: Convert symbols to bits manually and compute BER ---
        % No built-in functions used. Each symbol index is decomposed into
        % k_bits binary digits using repeated floor/mod (integer division).
        % This is equivalent to natural binary encoding of the symbol index.
        bits_in  = zeros(k_bits, num_sym);
        bits_out = zeros(k_bits, num_sym);
        for b = 1:k_bits
            % Extract bit (k_bits - b) from MSB down to LSB
            bits_in(b,:)  = floor(mod(sym_in,  2^(k_bits - b + 1)) / 2^(k_bits - b));
            bits_out(b,:) = floor(mod(det_sym, 2^(k_bits - b + 1)) / 2^(k_bits - b));
        end
        bits_in  = bits_in(:).';   % Flatten to row vector
        bits_out = bits_out(:).';  % Flatten to row vector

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
%   BPSK   constellation: { -1, +1 }             -> d = 2,  1 bit/symbol
%   QPSK   constellation: { ±1 ± j }             -> d = 2,  2 bits/symbol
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
pow_bpsk     = mean(abs(sig_bpsk).^2); % = 1.0

% ---- 3b. QPSK / 4-QAM (rectangular, 2 bits per symbol) ----
% Two independent BPSK streams sent on the I (real) and Q (imaginary) axes.
%
%   Bit mapping per symbol (b1, b2):
%     b1 controls I branch: 0 -> -1, 1 -> +1
%     b2 controls Q branch: 0 -> -j, 1 -> +j
%
%   Constellation points { -1-j, -1+j, +1-j, +1+j }
%   Minimum distance between adjacent points = 2 (horizontal or vertical).
%   Minimum distance to diagonal neighbors   = 2*sqrt(2) > 2.
%
num_sym_qam = floor(num_bits / 2);         % 2 bits consumed per symbol
bits_qam    = randi([0 1], 2, num_sym_qam); % Row 1 = I bits, Row 2 = Q bits
sig_qam     = (2 * bits_qam(1,:) - 1) + 1i * (2 * bits_qam(2,:) - 1);
pow_qam     = mean(abs(sig_qam).^2);        % = 1^2 + 1^2 = 2

% ---- Pre-allocate BER vectors ----
BER_BPSK = zeros(1, length(SNR_dB));
BER_QAM  = zeros(1, length(SNR_dB));

% ---- Simulation loop ----
for k = 1:length(SNR_dB)

    % --- BPSK: real noise only (1D signal) ---
    noise_bpsk = randn(1, num_sym_bpsk);
    rx_bpsk    = sig_bpsk + sqrt(pow_bpsk / SNR_linear(k)) * noise_bpsk;

    % --- QPSK/4-QAM: complex AWGN (2D signal, noise on both I and Q) ---
    noise_qam = (randn(1, num_sym_qam) + 1i * randn(1, num_sym_qam)) / sqrt(2);
    rx_qam    = sig_qam + sqrt(pow_qam / SNR_linear(k)) * noise_qam;

    % --- BPSK Detection ---
    % Decision threshold at 0 (midpoint of -1 and +1)
    det_bpsk = real(rx_bpsk) > 0;   % 0 -> bit 0, 1 -> bit 1

    % --- QPSK/4-QAM Detection ---
    % I and Q branches are decoded independently (rectangular constellation).
    % Each branch is effectively a BPSK detector with threshold at 0.
    det_qam_I    = real(rx_qam) > 0;         % Detected I bits
    det_qam_Q    = imag(rx_qam) > 0;         % Detected Q bits
    det_qam_bits = [det_qam_I; det_qam_Q];   % 2 x num_sym_qam matrix

    % --- Compute BER ---
    BER_BPSK(k) = sum(bits_bpsk ~= det_bpsk)          / num_sym_bpsk;
    BER_QAM(k)  = sum(bits_qam(:) ~= det_qam_bits(:)) / (2 * num_sym_qam);
end

% ---- Step 8: Plot Part III ----
figure;
semilogy(SNR_dB, BER_BPSK,       'r-*',  'LineWidth', 2); hold on;
semilogy(SNR_dB, BER_QAM,        'b-s',  'LineWidth', 2);
semilogy(SNR_dB, BER_MASK(2,:),  'k-d',  'LineWidth', 2); % 4-ASK overlay from Part II
grid on; xlim([0 25]); ylim([1e-6 1]);
title('Part III: BER vs SNR — BPSK, QPSK/4-QAM, and 4-ASK (overlay)');
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
legend('BPSK (1 bit/sym)', 'QPSK / 4-QAM (2 bits/sym)', ...
       '4-ASK (2 bits/sym, from Part II)', 'Location', 'southwest');

disp('Simulation Complete!');