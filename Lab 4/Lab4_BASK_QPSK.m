%% =========================================================
%  Lab 4: BASK and QPSK Signal Space Representation
%  Digital Communications
%  =========================================================
%  Description:
%    This script implements BASK and QPSK modulation from scratch
%    using orthonormal basis functions, adds AWGN noise, visualizes
%    constellation diagrams, and plots decision boundaries.
%
%  Note: No built-in modulation functions are used (e.g., no
%        qammod, pskmod, etc.). Everything is implemented manually.
% =========================================================

clc; clear; close all;

%% =========================================================
%  PARAMETERS
% =========================================================
N       = 1000;       % Number of symbols to transmit
Tb      = 1;          % Bit duration (seconds)
fc      = 10;         % Carrier frequency (Hz)
Fs      = 100;        % Sampling frequency (Hz)
SNR_dB  = [10, 20];   % SNR values in dB to test
t_bit   = 0:1/Fs:Tb - 1/Fs;  % Time vector for one bit period

%% =========================================================
%  STEP 1: GENERATE RANDOM BINARY DATA
% =========================================================
% For BASK: N bits
data_BASK = randi([0, 1], 1, N);

% For QPSK: 2N bits grouped into N symbols (2 bits per symbol)
data_QPSK_bits = randi([0, 1], 1, 2*N);

fprintf('Generated %d random bits for BASK.\n', N);
fprintf('Generated %d random bits (%d symbols) for QPSK.\n', 2*N, N);

%% =========================================================
%  STEP 2: DEFINE ORTHONORMAL BASIS FUNCTIONS
% =========================================================
%
%  --- BASK Basis Function ---
%  BASK uses ONE basis function:
%    phi1(t) = sqrt(2/Tb) * cos(2*pi*fc*t),  0 <= t < Tb
%
%  Proof of orthonormality:
%    <phi1, phi1> = integral_0^Tb [2/Tb * cos^2(2*pi*fc*t)] dt
%                = (2/Tb) * (Tb/2) = 1  (using cos^2 integral = T/2)
%  => phi1 is normalized (energy = 1). ✓
%
%  --- QPSK Basis Functions ---
%  QPSK uses TWO orthonormal basis functions:
%    phi1(t) = sqrt(2/Tb) * cos(2*pi*fc*t),  0 <= t < Tb
%    phi2(t) = sqrt(2/Tb) * sin(2*pi*fc*t),  0 <= t < Tb   (note: -sin)
%
%  Proof of orthonormality:
%  (i)  <phi1, phi1> = (2/Tb) * integral cos^2(2*pi*fc*t) dt = 1  ✓
%  (ii) <phi2, phi2> = (2/Tb) * integral sin^2(2*pi*fc*t) dt = 1  ✓
%  (iii)<phi1, phi2> = (2/Tb) * integral cos()*sin() dt = 0  ✓
%       (product of sin and cos integrates to 0 over full periods)
% =========================================================

% Basis functions (vectors over one bit period)
phi1 = sqrt(2/Tb) * cos(2*pi*fc*t_bit);   % In-phase basis
phi2 = sqrt(2/Tb) * sin(2*pi*fc*t_bit);   % Quadrature basis

% Verify orthonormality numerically
norm_phi1 = trapz(t_bit, phi1.^2);
norm_phi2 = trapz(t_bit, phi2.^2);
inner_12  = trapz(t_bit, phi1 .* phi2);

fprintf('\n--- Orthonormality Verification (numerical) ---\n');
fprintf('<phi1, phi1> = %.4f  (should be 1)\n', norm_phi1);
fprintf('<phi2, phi2> = %.4f  (should be 1)\n', norm_phi2);
fprintf('<phi1, phi2> = %.4f  (should be 0)\n', inner_12);

%% =========================================================
%  STEP 3: BASK MODULATION & SIGNAL SPACE COORDINATES
% =========================================================
%
%  BASK signal constellation:
%    bit 0 -> s0 = [0]      (no transmission)
%    bit 1 -> s1 = [sqrt(Eb)] (transmit carrier)
%
%  The symbol energy Eb is chosen as 1 for simplicity.
%  Signal space coordinate: project s(t) onto phi1(t)
%    s1_coord = sqrt(Eb) = 1,  s0_coord = 0
% =========================================================

Eb_BASK = 1;  % Symbol energy for BASK

% Map bits to signal space coordinates (1D)
% bit 1 -> +sqrt(Eb), bit 0 -> 0
BASK_coords = sqrt(Eb_BASK) * data_BASK;   % 1 x N vector of {0, 1}

fprintf('\nBASK modulation: %d symbols generated.\n', N);

%% =========================================================
%  STEP 4: QPSK MODULATION & SIGNAL SPACE COORDINATES
% =========================================================
%
%  QPSK maps 2 bits to one of 4 phase shifts.
%  Gray coding is used (adjacent symbols differ by 1 bit).
%
%  Gray-coded mapping (I, Q coordinates):
%    00 -> (+1, +1) / sqrt(2)
%    01 -> (-1, +1) / sqrt(2)
%    11 -> (-1, -1) / sqrt(2)
%    10 -> (+1, -1) / sqrt(2)
%
%  Signal space coordinates:
%    s_I = sqrt(Es/2) * cos(theta),  s_Q = sqrt(Es/2) * sin(theta)
% =========================================================

Es_QPSK = 2;  % Symbol energy for QPSK (Es = 2*Eb)

% Reshape bits into 2-bit groups (dibits)
dibits = reshape(data_QPSK_bits, 2, N);  % 2 x N matrix

% Gray-coded QPSK symbol mapping
%   Gray code: [00, 01, 11, 10] -> phases [45, 135, 225, 315] degrees
QPSK_I = zeros(1, N);
QPSK_Q = zeros(1, N);

for k = 1:N
    b1 = dibits(1, k);  % First bit of the dibit
    b2 = dibits(2, k);  % Second bit of the dibit

    % Gray-coded mapping:
    %  b1=0,b2=0 -> ( 1, 1)/sqrt(2): quadrant I   (phase = 45°)
    %  b1=0,b2=1 -> (-1, 1)/sqrt(2): quadrant II  (phase = 135°)
    %  b1=1,b2=1 -> (-1,-1)/sqrt(2): quadrant III (phase = 225°)
    %  b1=1,b2=0 -> ( 1,-1)/sqrt(2): quadrant IV  (phase = 315°)
    if     b1==0 && b2==0
        QPSK_I(k) =  sqrt(Es_QPSK/2);
        QPSK_Q(k) =  sqrt(Es_QPSK/2);
    elseif b1==0 && b2==1
        QPSK_I(k) = -sqrt(Es_QPSK/2);
        QPSK_Q(k) =  sqrt(Es_QPSK/2);
    elseif b1==1 && b2==1
        QPSK_I(k) = -sqrt(Es_QPSK/2);
        QPSK_Q(k) = -sqrt(Es_QPSK/2);
    else   % b1==1, b2==0
        QPSK_I(k) =  sqrt(Es_QPSK/2);
        QPSK_Q(k) = -sqrt(Es_QPSK/2);
    end
end

fprintf('QPSK modulation: %d symbols generated.\n', N);

%% =========================================================
%  STEP 5 & 6: ADD AWGN AND PLOT CONSTELLATIONS
% =========================================================
%  AWGN noise standard deviation:
%    For BASK (1D): sigma = sqrt(Eb / (2 * 10^(SNR_dB/10)))
%    For QPSK (2D): sigma = sqrt(Es / (2 * 10^(SNR_dB/10)))
%
%  The noise is added to the signal space coordinates directly.
% =========================================================

figure('Name', 'BASK Constellation Diagrams', 'NumberTitle', 'off', ...
       'Position', [100, 100, 1100, 450]);

for idx = 1:length(SNR_dB)
    snr = SNR_dB(idx);

    % ---- BASK: Add AWGN ----
    % SNR_linear = Eb / N0, noise variance per dimension = N0/2
    SNR_lin_BASK = 10^(snr/10);
    sigma_BASK   = sqrt(Eb_BASK / (2 * SNR_lin_BASK));

    noise_BASK   = sigma_BASK * randn(1, N);  % 1D Gaussian noise
    rx_BASK      = BASK_coords + noise_BASK;  % Received signal coords

    % --- Plot BASK constellation ---
    subplot(1, 2, idx);
    hold on;

    % Plot received symbols (color by original bit)
    idx0 = (data_BASK == 0);  % Indices of '0' bits
    idx1 = (data_BASK == 1);  % Indices of '1' bits

    scatter(rx_BASK(idx0), zeros(1, sum(idx0)), 20, 'b', 'filled', ...
            'DisplayName', 'Bit 0 (received)', 'MarkerFaceAlpha', 0.4);
    scatter(rx_BASK(idx1), zeros(1, sum(idx1)), 20, 'r', 'filled', ...
            'DisplayName', 'Bit 1 (received)', 'MarkerFaceAlpha', 0.4);

    % Plot ideal constellation points
    plot(0, 0, 'bs', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'Ideal: Bit 0');
    plot(sqrt(Eb_BASK), 0, 'r^', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'Ideal: Bit 1');

    % Decision boundary for BASK: threshold at midpoint = sqrt(Eb)/2
    xline(sqrt(Eb_BASK)/2, 'k--', 'LineWidth', 2, 'DisplayName', 'Decision Boundary');

    xlabel('\phi_1 axis', 'FontSize', 11);
    ylabel('Amplitude (1D)', 'FontSize', 11);
    title(sprintf('BASK Constellation (SNR = %d dB)', snr), 'FontSize', 12);
    legend('Location', 'best', 'FontSize', 8);
    grid on; axis tight;
    xlim([-1.5, 2.5]);
    ylim([-0.5, 0.5]);
    hold off;
end

% ---- QPSK: Add AWGN and plot ----
figure('Name', 'QPSK Constellation Diagrams', 'NumberTitle', 'off', ...
       'Position', [100, 600, 1100, 490]);

% Define colors for the 4 QPSK symbols
colors = {'b', 'r', 'g', 'm'};
sym_labels = {'00', '01', '11', '10'};

% Ideal QPSK coordinates (for reference)
ideal_I = [ sqrt(Es_QPSK/2), -sqrt(Es_QPSK/2), -sqrt(Es_QPSK/2),  sqrt(Es_QPSK/2)];
ideal_Q = [ sqrt(Es_QPSK/2),  sqrt(Es_QPSK/2), -sqrt(Es_QPSK/2), -sqrt(Es_QPSK/2)];
% Corresponding dibits for labeling
ideal_bits = [0 0; 0 1; 1 1; 1 0];

for idx = 1:length(SNR_dB)
    snr = SNR_dB(idx);

    % QPSK: Add 2D AWGN
    SNR_lin_QPSK = 10^(snr/10);
    sigma_QPSK   = sqrt(Es_QPSK / (2 * SNR_lin_QPSK));  % Per-dimension std

    noise_I = sigma_QPSK * randn(1, N);   % In-phase noise component
    noise_Q = sigma_QPSK * randn(1, N);   % Quadrature noise component

    rx_I = QPSK_I + noise_I;   % Received in-phase coordinate
    rx_Q = QPSK_Q + noise_Q;   % Received quadrature coordinate

    subplot(1, 2, idx);
    hold on;

    % Plot received symbols colored by their original dibit
    for s = 1:4
        b1 = ideal_bits(s,1);  b2 = ideal_bits(s,2);
        % Find indices where original symbol matches this dibit
        sym_idx = (dibits(1,:)==b1) & (dibits(2,:)==b2);
        scatter(rx_I(sym_idx), rx_Q(sym_idx), 18, colors{s}, 'filled', ...
                'DisplayName', ['Rx: ' sym_labels{s}], 'MarkerFaceAlpha', 0.35);
    end

    % Plot ideal QPSK constellation points
    for s = 1:4
        plot(ideal_I(s), ideal_Q(s), 'k*', 'MarkerSize', 14, 'LineWidth', 2);
        text(ideal_I(s)+0.05, ideal_Q(s)+0.08, sym_labels{s}, 'FontSize', 10, ...
             'FontWeight', 'bold', 'Color', 'k');
    end

    % Decision boundaries: vertical (I=0) and horizontal (Q=0) lines
    xline(0, 'k--', 'LineWidth', 2, 'DisplayName', 'Decision Boundary (I=0)');
    yline(0, 'k-.', 'LineWidth', 2, 'DisplayName', 'Decision Boundary (Q=0)');

    xlabel('In-phase (\phi_1)', 'FontSize', 11);
    ylabel('Quadrature (\phi_2)', 'FontSize', 11);
    title(sprintf('QPSK Constellation (SNR = %d dB)', snr), 'FontSize', 12);
    legend('Location', 'best', 'FontSize', 7);
    grid on; axis equal;
    lim = 2.5;
    xlim([-lim lim]); ylim([-lim lim]);
    hold off;
end

%% =========================================================
%  STEP 7: DECISION & BER CALCULATION
% =========================================================
%
%  --- BASK Decision ---
%  Decision threshold = sqrt(Eb_BASK)/2 (midpoint between 0 and 1)
%  If rx > threshold -> decoded as '1', else -> decoded as '0'
%
%  --- QPSK Decision ---
%  Decision regions are the four quadrants.
%  I >= 0 and Q >= 0 -> '00' (first quadrant)
%  I <  0 and Q >= 0 -> '01' (second quadrant)
%  I <  0 and Q <  0 -> '11' (third quadrant)
%  I >= 0 and Q <  0 -> '10' (fourth quadrant)
% =========================================================

fprintf('\n--- Bit Error Rate (BER) Analysis ---\n');

for idx = 1:length(SNR_dB)
    snr = SNR_dB(idx);

    % --- BASK BER ---
    SNR_lin_BASK = 10^(snr/10);
    sigma_BASK   = sqrt(Eb_BASK / (2 * SNR_lin_BASK));
    noise_BASK   = sigma_BASK * randn(1, N);
    rx_BASK      = BASK_coords + noise_BASK;

    threshold_BASK = sqrt(Eb_BASK) / 2;            % Decision threshold
    decoded_BASK   = (rx_BASK >= threshold_BASK);  % 1 if above threshold
    BER_BASK       = sum(decoded_BASK ~= data_BASK) / N;

    % --- QPSK BER ---
    SNR_lin_QPSK = 10^(snr/10);
    sigma_QPSK   = sqrt(Es_QPSK / (2 * SNR_lin_QPSK));
    noise_I      = sigma_QPSK * randn(1, N);
    noise_Q      = sigma_QPSK * randn(1, N);
    rx_I         = QPSK_I + noise_I;
    rx_Q         = QPSK_Q + noise_Q;

    % Decode each received symbol to 2 bits (quadrant detection)
    decoded_bits_QPSK = zeros(1, 2*N);
    for k = 1:N
        if     rx_I(k) >= 0 && rx_Q(k) >= 0
            decoded_bits_QPSK(2*k-1:2*k) = [0 0];
        elseif rx_I(k) < 0  && rx_Q(k) >= 0
            decoded_bits_QPSK(2*k-1:2*k) = [0 1];
        elseif rx_I(k) < 0  && rx_Q(k) < 0
            decoded_bits_QPSK(2*k-1:2*k) = [1 1];
        else
            decoded_bits_QPSK(2*k-1:2*k) = [1 0];
        end
    end
    BER_QPSK = sum(decoded_bits_QPSK ~= data_QPSK_bits) / (2*N);

    fprintf('\nSNR = %d dB:\n', snr);
    fprintf('  BASK BER = %.5f\n', BER_BASK);
    fprintf('  QPSK BER = %.5f\n', BER_QPSK);
end

fprintf('\nSimulation complete.\n');
