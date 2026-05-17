% Digital Communications Laboratory
% Lab 4: BASK and QPSK Signal Space Representation

%% 1. Generate random binary data vector
N = 10000; % Number of bits for a smooth constellation diagram
bits = randi([0 1], 1, N); 

%% 2, 3, & 5. BASK Modulation & AWGN (SNR = 10 dB & 20 dB)
Eb_bask = 1;
% On-Off Keying mapping: 0 -> 0, 1 -> sqrt(Eb)
bask_sym = bits * sqrt(Eb_bask);

% Additive White Gaussian Noise for BASK (SNR = 10 dB)
SNR_dB_10 = 10;
SNR_linear_10 = 10^(SNR_dB_10/10);
sig_power_bask = mean(bask_sym.^2);
noise_power_bask_10 = sig_power_bask / SNR_linear_10;
noise_bask_10 = sqrt(noise_power_bask_10) * randn(1, N); 
rx_bask_10 = bask_sym + noise_bask_10;

% Additive White Gaussian Noise for BASK (SNR = 20 dB)
SNR_dB_20 = 20;
SNR_linear_20 = 10^(SNR_dB_20/10);
noise_power_bask_20 = sig_power_bask / SNR_linear_20;
noise_bask_20 = sqrt(noise_power_bask_20) * randn(1, N); 
rx_bask_20 = bask_sym + noise_bask_20;

% Plot BASK Constellations
figure('Name', 'BASK Constellations');
subplot(1,2,1);
scatter(rx_bask_10, zeros(1, N), '.b');
hold on;
yl = ylim; % Get current y-axis limits
plot([sqrt(Eb_bask)/2, sqrt(Eb_bask)/2], yl, 'r--', 'LineWidth', 2);
title('BASK Constellation (SNR = 10 dB)');
xlabel('In-phase'); ylabel('Quadrature');
grid on;

subplot(1,2,2);
scatter(rx_bask_20, zeros(1, N), '.b');
hold on;
yl = ylim; 
plot([sqrt(Eb_bask)/2, sqrt(Eb_bask)/2], yl, 'r--', 'LineWidth', 2);
title('BASK Constellation (SNR = 20 dB)');
xlabel('In-phase'); ylabel('Quadrature');
grid on;

%% 2. QPSK Modulation (Gray Coded)
Eb_qpsk = 1;
% Reshape bits into pairs for QPSK
bits_qpsk = reshape(bits, 2, N/2)';
qpsk_sym = zeros(1, N/2);

% Manual Gray Code Mapping
for i = 1:N/2
    if isequal(bits_qpsk(i,:), [0 0])
        qpsk_sym(i) = sqrt(Eb_qpsk/2)*(1 + 1i);
    elseif isequal(bits_qpsk(i,:), [0 1])
        qpsk_sym(i) = sqrt(Eb_qpsk/2)*(-1 + 1i);
    elseif isequal(bits_qpsk(i,:), [1 1])
        qpsk_sym(i) = sqrt(Eb_qpsk/2)*(-1 - 1i);
    elseif isequal(bits_qpsk(i,:), [1 0])
        qpsk_sym(i) = sqrt(Eb_qpsk/2)*(1 - 1i);
    end
end

%% 3 & 5. QPSK AWGN (SNR = 10 dB and 20 dB)
sig_power_qpsk = mean(abs(qpsk_sym).^2);

% Calculate noise for SNR = 10 dB
noise_power_qpsk_10 = sig_power_qpsk / SNR_linear_10;
noise_qpsk_10 = sqrt(noise_power_qpsk_10/2) * (randn(1, N/2) + 1i*randn(1, N/2));
rx_qpsk_10 = qpsk_sym + noise_qpsk_10;

% Calculate noise for SNR = 20 dB
noise_power_qpsk_20 = sig_power_qpsk / SNR_linear_20;
noise_qpsk_20 = sqrt(noise_power_qpsk_20/2) * (randn(1, N/2) + 1i*randn(1, N/2));
rx_qpsk_20 = qpsk_sym + noise_qpsk_20;

%% 4 & 6. Plot QPSK Constellations and Decision Boundaries
figure('Name', 'QPSK Constellations');
subplot(1,2,1);
scatter(real(rx_qpsk_10), imag(rx_qpsk_10), '.b'); hold on;
% Decision boundaries for QPSK
xl = xlim; yl = ylim; % Get current axis limits
plot([0 0], yl, 'r--', 'LineWidth', 1.5); 
plot(xl, [0 0], 'r--', 'LineWidth', 1.5);
title('QPSK Constellation (SNR = 10 dB)');
xlabel('In-phase'); ylabel('Quadrature');
grid on;

subplot(1,2,2);
scatter(real(rx_qpsk_20), imag(rx_qpsk_20), '.b'); hold on;
% Decision boundaries for QPSK
xl = xlim; yl = ylim;
plot([0 0], yl, 'r--', 'LineWidth', 1.5); 
plot(xl, [0 0], 'r--', 'LineWidth', 1.5);
title('QPSK Constellation (SNR = 20 dB)');
xlabel('In-phase'); ylabel('Quadrature');
grid on;