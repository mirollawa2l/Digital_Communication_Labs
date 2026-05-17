%% Lab 3: Inter-Symbol Interference (ISI) due to Band-Limited Channels
% =========================================================================
% Course: Digital Communications
% Description:
%   This script investigates the effect of a band-limited channel (low-pass
%   filter) on square pulses and raised cosine pulses. It demonstrates ISI
%   and shows how raised cosine shaping eliminates it.
%
% Parameters:
%   B  = 100 kHz  (channel bandwidth)
%   fs = 1 MHz    (sampling frequency)
%   r  = 0.5      (roll-off factor for raised cosine)
%
% NOTE: All vertical marker lines use plot() for compatibility with
%       MATLAB versions prior to R2018b (no xline required).
% =========================================================================

clear; close all; clc;

%% ======================= SIMULATION PARAMETERS ==========================

B  = 100e3;    % Channel bandwidth (Hz)
fs = 1e6;      % Sampling frequency (Hz)
T  = 2 / B;    % Pulse duration = 2/B (seconds)
r  = 0.5;      % Roll-off factor for raised cosine

dt = 1 / fs;   % Sampling interval (seconds)

% Number of samples for one pulse duration T
N_pulse = round(T * fs);   % = 20 samples for T=20us, fs=1MHz

fprintf('Simulation Parameters:\n');
fprintf('  Channel bandwidth  B  = %.0f kHz\n', B/1e3);
fprintf('  Sampling frequency fs = %.0f MHz\n', fs/1e6);
fprintf('  Pulse duration     T  = %.1f us\n',  T*1e6);
fprintf('  Samples per pulse     = %d\n', N_pulse);

%% ===================== CHANNEL: LOW-PASS FILTER =========================
% Model the band-limited channel as a Butterworth low-pass filter
% with cutoff frequency B = 100 kHz.

filter_order = 6;           % 6th-order Butterworth (sharp rolloff)
Wn = B / (fs/2);            % Normalized cutoff (0..1, where 1 = Nyquist)

[b_lpf, a_lpf] = butter(filter_order, Wn, 'low');

fprintf('\nLow-pass filter: Butterworth order %d, cutoff %.0f kHz\n', ...
    filter_order, B/1e3);

%% =======================================================================
%%                    PART 1: SINGLE SQUARE PULSE
%% =======================================================================

fprintf('\n--- PART 1: Single Square Pulse ---\n');

% Total signal: padding on both sides so we can see the filter response
N_pad   = 5 * N_pulse;
N_total = N_pad + N_pulse + N_pad;

% Time vector, shifted so the pulse starts near t = 0
t_sq = (0 : N_total-1) * dt;
t_sq = t_sq - N_pad * dt;

% Square pulse: ON during [N_pad+1 .. N_pad+N_pulse]
square_pulse = zeros(1, N_total);
square_pulse(N_pad+1 : N_pad+N_pulse) = 1;

% Pass through the channel (LPF)
filtered_pulse = filter(b_lpf, a_lpf, square_pulse);

% --- Frequency domain ---
NFFT   = 2^nextpow2(N_total);
f_axis = (-NFFT/2 : NFFT/2-1) * (fs / NFFT);

Sq_fft   = fftshift(fft(square_pulse,   NFFT));
Filt_fft = fftshift(fft(filtered_pulse, NFFT));

Sq_dB   = 20 * log10(abs(Sq_fft)   / max(abs(Sq_fft))   + eps);
Filt_dB = 20 * log10(abs(Filt_fft) / max(abs(Filt_fft)) + eps);

% --------- FIGURE 1: Time Domain -----------------------------------------
figure('Name','Part 1 - Time Domain','NumberTitle','off');

subplot(1,2,1);
plot(t_sq*1e6, square_pulse, 'b', 'LineWidth', 1.5);
title('Square Pulse - Before Channel');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-50 100]); ylim([-0.3 1.5]);
grid on; hold on;
% Vertical markers using plot() -- compatible with all MATLAB versions

plot([0       0      ], [-0.3 1.5], '--r', 'LineWidth', 1, 'HandleVisibility','off');
plot([T*1e6   T*1e6  ], [-0.3 1.5], '--r', 'LineWidth', 1, 'HandleVisibility','off');
text(1,         1.42, 't=0',                              'Color','r','FontSize',8);
text(T*1e6+1,   1.42, ['t=T=' num2str(T*1e6) 'us'],      'Color','r','FontSize',8);
legend('Square pulse','Location','northeast');
hold off;



subplot(1,2,2);
plot(t_sq*1e6, filtered_pulse, 'r', 'LineWidth', 1.5);
title('Square Pulse - After Channel (LPF)');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-50 100]); ylim([-0.3 1.5]);
grid on; hold on;
plot([0       0      ], [-0.3 1.5], '--b', 'LineWidth', 1, 'HandleVisibility','off');
plot([T*1e6   T*1e6  ], [-0.3 1.5], '--b', 'LineWidth', 1, 'HandleVisibility','off');
text(1,         1.42, 't=0',                              'Color','b','FontSize',8);
text(T*1e6+1,   1.42, ['t=T=' num2str(T*1e6) 'us'],      'Color','b','FontSize',8);
legend('Filtered pulse','Location','northeast');
hold off;

title('Part 1: Square Pulse - Time Domain');

% --------- FIGURE 2: Frequency Domain ------------------------------------
figure('Name','Part 1 - Frequency Domain','NumberTitle','off');

subplot(1,2,1);
plot(f_axis/1e3, Sq_dB, 'b', 'LineWidth', 1.5);
title('Square Pulse Spectrum - Before Channel');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
xlim([-500 500]); ylim([-80 5]);
grid on; hold on;
plot([ B/1e3  B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
plot([-B/1e3 -B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
text( B/1e3+8, -73, '+B', 'Color',[0 0.6 0],'FontSize',9);
text(-B/1e3+8, -73, '-B', 'Color',[0 0.6 0],'FontSize',9);
legend('|X(f)|','Location','northeast');
hold off;

subplot(1,2,2);
plot(f_axis/1e3, Filt_dB, 'r', 'LineWidth', 1.5);
title('Square Pulse Spectrum - After Channel (LPF)');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
xlim([-500 500]); ylim([-80 5]);
grid on; hold on;
plot([ B/1e3  B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
plot([-B/1e3 -B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
text( B/1e3+8, -73, '+B', 'Color',[0 0.6 0],'FontSize',9);
text(-B/1e3+8, -73, '-B', 'Color',[0 0.6 0],'FontSize',9);
legend('|Y(f)|','Location','northeast');
hold off;

title('Part 1: Square Pulse - Frequency Domain');

fprintf('Part 1 figures generated.\n');

%% =======================================================================
%%                PART 2: TWO CONSECUTIVE SQUARE PULSES
%% =======================================================================
% Pulses are passed SEPARATELY through the channel (as required),
% then overlaid to reveal ISI at the sampling instants.

fprintf('\n--- PART 2: Two Consecutive Square Pulses ---\n');

% Pulse 1: ON during [N_pad+1 .. N_pad+N_pulse]
pulse1_tx = zeros(1, N_total);
pulse1_tx(N_pad+1 : N_pad+N_pulse) = 1;

% Pulse 2: ON during [N_pad+N_pulse+1 .. N_pad+2*N_pulse]
pulse2_tx = zeros(1, N_total);
pulse2_tx(N_pad+N_pulse+1 : N_pad+2*N_pulse) = 1;

% Pass each separately through the channel
pulse1_rx = filter(b_lpf, a_lpf, pulse1_tx);
pulse2_rx = filter(b_lpf, a_lpf, pulse2_tx);

% --------- FIGURE 3: Before Channel --------------------------------------
figure('Name','Part 2 - Before Channel','NumberTitle','off');
hold on;
plot(t_sq*1e6, pulse1_tx, 'b',  'LineWidth', 2, 'DisplayName','Pulse 1 (Tx)');
plot(t_sq*1e6, pulse2_tx, 'r--','LineWidth', 2, 'DisplayName','Pulse 2 (Tx)');
plot([T/2*1e6   T/2*1e6  ], [-0.2 1.4], '--k', 'LineWidth', 1, 'HandleVisibility','off');
plot([3*T/2*1e6 3*T/2*1e6], [-0.2 1.4], '--k', 'LineWidth', 1, 'HandleVisibility','off');
text(T/2*1e6+1,   1.32, 'Sample 1', 'FontSize', 9);
text(3*T/2*1e6+1, 1.32, 'Sample 2', 'FontSize', 9);
title('Two Consecutive Square Pulses - Before Channel');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-20 120]); ylim([-0.2 1.4]);
grid on; legend('Location','northeast');
hold off;

% --------- FIGURE 4: After Channel (ISI visible) -------------------------
figure('Name','Part 2 - After Channel','NumberTitle','off');
hold on;
plot(t_sq*1e6, pulse1_rx, 'b',  'LineWidth', 2, 'DisplayName','Pulse 1 (Rx, filtered)');
plot(t_sq*1e6, pulse2_rx, 'r--','LineWidth', 2, 'DisplayName','Pulse 2 (Rx, filtered)');
plot([T/2*1e6   T/2*1e6  ], [-0.3 1.2], '--k', 'LineWidth', 1, 'HandleVisibility','off');
plot([3*T/2*1e6 3*T/2*1e6], [-0.3 1.2], '--k', 'LineWidth', 1, 'HandleVisibility','off');
text(T/2*1e6+1,   1.12, 'Sample 1', 'FontSize', 9);
text(3*T/2*1e6+1, 1.12, 'Sample 2', 'FontSize', 9);
title('Two Consecutive Square Pulses - After Channel (ISI visible)');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-20 120]); ylim([-0.3 1.2]);
grid on; legend('Location','northeast');

% Measure and annotate ISI: value of pulse1 at pulse2 sampling instant
[~, idx_s2] = min(abs(t_sq - 3*T/2));
isi_val = pulse1_rx(idx_s2);
fprintf('  ISI of Pulse 1 at Pulse 2 sampling instant: %.4f\n', isi_val);
text(3*T/2*1e6 + 2, isi_val + 0.05, ...
    ['ISI = ' num2str(isi_val,'%.3f')], 'Color','b','FontSize',10,'FontWeight','bold');
hold off;

title('Part 2: ISI due to Band-Limited Channel');

fprintf('Part 2 figures generated.\n');

%% =======================================================================
%%              THEORETICAL: ZERO-ISI CONDITION & PULSE SHAPES
%% =======================================================================
%
% NYQUIST ZERO-ISI CRITERION:
%   A pulse p(t) causes NO ISI if and only if:
%       p(nT) = 1  for n = 0
%       p(nT) = 0  for n ~= 0
%   i.e., the pulse equals 1 at its own sampling instant and 0 at all
%   other symbol sampling instants. Equivalently in frequency domain:
%       Sum_{k} P(f - k/T) = T   for all f
%
% TWO ZERO-ISI PULSE SHAPES:
%
%   1. SINC PULSE: p(t) = sinc(t/T)
%      - Perfectly rectangular spectrum, minimum Nyquist bandwidth 1/(2T).
%      - Zero crossings at t = +/-T, +/-2T, ... => zero ISI.
%      - Impractical: requires infinite duration; sensitive to timing errors.
%
%   2. RAISED COSINE PULSE (roll-off factor r in [0,1]):
%      p(t) = sinc(t/T) * cos(pi*r*t/T) / (1 - (2r*t/T)^2)
%      - Zero crossings at t = +/-T, +/-2T, ... => zero ISI.
%      - Tails decay as 1/t^3 => robust to timing errors.
%      - Bandwidth = (1+r)/(2T); r=0 gives sinc, r=1 gives widest rolloff.
%
fprintf('\nNyquist zero-ISI conditions documented in code comments above.\n');

%% =======================================================================
%%                  PART 3: RAISED COSINE PULSE
%% =======================================================================

fprintf('\n--- PART 3: Raised Cosine Pulse ---\n');

sps  = N_pulse;   % Samples per symbol (= 20)
span = 10;        % Pulse spans 10 symbol periods

rc_pulse_shape = rcosdesign(r, span, sps, 'normal');

N_rc = length(rc_pulse_shape);
t_rc = (-(N_rc-1)/2 : (N_rc-1)/2) * dt;

% Frequency spectrum of RC pulse
NFFT_rc   = 2^nextpow2(N_rc * 4);
RC_fft    = fftshift(fft(rc_pulse_shape, NFFT_rc));
f_rc      = (-NFFT_rc/2 : NFFT_rc/2-1) * (fs / NFFT_rc);
RC_mag_dB = 20 * log10(abs(RC_fft) / max(abs(RC_fft)) + eps);

% --------- FIGURE 5: RC Pulse Before Channel (time + freq) ---------------
figure('Name','Part 3 - RC Pulse Shape','NumberTitle','off');

subplot(1,2,1);
plot(t_rc*1e6, rc_pulse_shape, 'b', 'LineWidth', 1.5);
title('Raised Cosine Pulse - Time Domain (Before Channel)');
xlabel('Time (us)'); ylabel('Amplitude');
ylo_rc = min(rc_pulse_shape) - 0.05;
yhi_rc = max(rc_pulse_shape) + 0.1;
ylim([ylo_rc yhi_rc]);
grid on; hold on;
% Mark Nyquist zero crossings at multiples of T
for k = -span/2 : span/2
    if k ~= 0
        plot([k*T*1e6 k*T*1e6], [ylo_rc yhi_rc], ':g', 'LineWidth', 0.8, ...
            'HandleVisibility','off');
    end
end
plot([0 0], [ylo_rc yhi_rc], '--k', 'LineWidth', 1, 'HandleVisibility','off');
text(1, max(rc_pulse_shape)*0.88, 't=0', 'FontSize', 9);
legend('RC pulse','Location','northeast');
hold off;

subplot(1,2,2);
plot(f_rc/1e3, RC_mag_dB, 'b', 'LineWidth', 1.5);
title('Raised Cosine Pulse - Frequency Domain (Before Channel)');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
xlim([-500 500]); ylim([-80 5]);
grid on; hold on;
plot([ B/1e3  B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
plot([-B/1e3 -B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
text( B/1e3+8, -73, '+B', 'Color',[0 0.6 0],'FontSize',9);
text(-B/1e3+8, -73, '-B', 'Color',[0 0.6 0],'FontSize',9);
legend('RC spectrum','Location','northeast');
hold off;

title(['Part 3: RC Pulse (r=' num2str(r) ') - Before Channel']);

% --- Single RC pulse through channel -------------------------------------
rc_filtered    = filter(b_lpf, a_lpf, rc_pulse_shape);
RC_filt_fft    = fftshift(fft(rc_filtered, NFFT_rc));
RC_filt_mag_dB = 20 * log10(abs(RC_filt_fft) / max(abs(RC_filt_fft)) + eps);

% --------- FIGURE 6: RC Before vs After ----------------------------------
figure('Name','Part 3 - RC Before vs After','NumberTitle','off');

subplot(1,2,1);
hold on;
plot(t_rc*1e6, rc_pulse_shape, 'b',  'LineWidth', 2, 'DisplayName','RC (before channel)');
plot(t_rc*1e6, rc_filtered,    'r--','LineWidth', 2, 'DisplayName','RC (after channel)');
title('RC Pulse - Time Domain: Before vs After Channel');
xlabel('Time (us)'); ylabel('Amplitude');
grid on; legend('Location','northeast');
hold off;

subplot(1,2,2);
hold on;
plot(f_rc/1e3, RC_mag_dB,      'b',  'LineWidth', 2, 'DisplayName','RC before channel');
plot(f_rc/1e3, RC_filt_mag_dB, 'r--','LineWidth', 2, 'DisplayName','RC after channel');
plot([ B/1e3  B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
plot([-B/1e3 -B/1e3], [-80 5], '--g', 'LineWidth', 1.2, 'HandleVisibility','off');
text( B/1e3+8, -73, '+B', 'Color',[0 0.6 0],'FontSize',9);
text(-B/1e3+8, -73, '-B', 'Color',[0 0.6 0],'FontSize',9);
title('RC Pulse - Frequency Domain: Before vs After Channel');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
xlim([-500 500]); ylim([-80 5]);
grid on; legend('Location','northeast');
hold off;

title('Part 3: RC Pulse vs Band-Limited Channel');

%% --- TWO RC PULSES (ISI check) ------------------------------------------

N_long = N_rc + 4 * N_pulse;
t_long = (0 : N_long-1) * dt;
t_long = t_long - (N_rc-1)/2 * dt;

% Pulse 1: RC shape starting at index 1
rc_pulse1_vec = zeros(1, N_long);
rc_pulse1_vec(1 : N_rc) = rc_pulse_shape;

% Pulse 2: RC shape shifted by one symbol period T
rc_pulse2_vec = zeros(1, N_long);
rc_pulse2_vec(N_pulse+1 : N_pulse+N_rc) = rc_pulse_shape;

% Pass each separately through the channel
rc_pulse1_rx = filter(b_lpf, a_lpf, rc_pulse1_vec);
rc_pulse2_rx = filter(b_lpf, a_lpf, rc_pulse2_vec);

t_samp1 = 0;
t_samp2 = T;

% --------- FIGURE 7: Two RC Pulses Before Channel ------------------------
figure('Name','Part 3 - Two RC Before','NumberTitle','off');
hold on;
plot(t_long*1e6, rc_pulse1_vec, 'b',  'LineWidth', 2, 'DisplayName','RC Pulse 1 (Tx)');
plot(t_long*1e6, rc_pulse2_vec, 'r--','LineWidth', 2, 'DisplayName','RC Pulse 2 (Tx)');
ylo7 = min([rc_pulse1_vec rc_pulse2_vec]) - 0.05;
yhi7 = max([rc_pulse1_vec rc_pulse2_vec]) + 0.12;
plot([t_samp1*1e6 t_samp1*1e6], [ylo7 yhi7], '--k', 'LineWidth', 1, 'HandleVisibility','off');
plot([t_samp2*1e6 t_samp2*1e6], [ylo7 yhi7], '--k', 'LineWidth', 1, 'HandleVisibility','off');
text(t_samp1*1e6+1, yhi7-0.04, 'Sample 1', 'FontSize', 9);
text(t_samp2*1e6+1, yhi7-0.04, 'Sample 2', 'FontSize', 9);
title('Two Consecutive RC Pulses - Before Channel');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-50 120]); grid on; legend('Location','northeast');
hold off;

% --------- FIGURE 8: Two RC Pulses After Channel -------------------------
figure('Name','Part 3 - Two RC After','NumberTitle','off');
hold on;
plot(t_long*1e6, rc_pulse1_rx, 'b',  'LineWidth', 2, 'DisplayName','RC Pulse 1 (Rx)');
plot(t_long*1e6, rc_pulse2_rx, 'r--','LineWidth', 2, 'DisplayName','RC Pulse 2 (Rx)');
ylo8 = min([rc_pulse1_rx rc_pulse2_rx]) - 0.05;
yhi8 = max([rc_pulse1_rx rc_pulse2_rx]) + 0.12;
plot([t_samp1*1e6 t_samp1*1e6], [ylo8 yhi8], '--k', 'LineWidth', 1, 'HandleVisibility','off');
plot([t_samp2*1e6 t_samp2*1e6], [ylo8 yhi8], '--k', 'LineWidth', 1, 'HandleVisibility','off');
text(t_samp1*1e6+1, yhi8-0.04, 'Sample 1', 'FontSize', 9);
text(t_samp2*1e6+1, yhi8-0.04, 'Sample 2', 'FontSize', 9);
title('Two Consecutive RC Pulses - After Channel (Minimal ISI)');
xlabel('Time (us)'); ylabel('Amplitude');
xlim([-50 120]); grid on; legend('Location','northeast');

% Measure and annotate ISI
[~, idx_rc_s2] = min(abs(t_long - t_samp2));
isi_rc = rc_pulse1_rx(idx_rc_s2);
fprintf('  ISI of RC Pulse 1 at Pulse 2 sampling instant: %.4f\n', isi_rc);
text(t_samp2*1e6 + 2, isi_rc + 0.05, ...
    ['ISI = ' num2str(isi_rc,'%.4f')], 'Color','b','FontSize',10,'FontWeight','bold');
hold off;

title('Part 3: Two Consecutive RC Pulses');

%% =======================================================================
%%                       COMPARISON SUMMARY
%% =======================================================================
fprintf('\n--- COMPARISON SUMMARY ---\n');
fprintf('ISI at sampling instant (Pulse 1 contribution at Pulse 2 sample):\n');
fprintf('  Square pulse:        ISI = %.4f\n', isi_val);
fprintf('  Raised cosine pulse: ISI = %.4f\n', isi_rc);
fprintf('\nConclusion:\n');
fprintf('  RC pulse ISI is near-zero because its spectrum already fits\n');
fprintf('  within B and satisfies the Nyquist criterion (p(nT)=0 for n~=0).\n');
fprintf('  The square pulse violates this -- its filtered tails bleed into\n');
fprintf('  adjacent symbol intervals, causing significant ISI.\n');

fprintf('\n=== ALL 8 FIGURES GENERATED SUCCESSFULLY ===\n');
fprintf('  Fig 1 - Part 1: Square pulse, time domain\n');
fprintf('  Fig 2 - Part 1: Square pulse, frequency domain\n');
fprintf('  Fig 3 - Part 2: Two square pulses, before channel\n');
fprintf('  Fig 4 - Part 2: Two square pulses, after channel (ISI)\n');
fprintf('  Fig 5 - Part 3: RC pulse shape (time + freq, before channel)\n');
fprintf('  Fig 6 - Part 3: RC pulse before vs after channel\n');
fprintf('  Fig 7 - Part 3: Two RC pulses, before channel\n');
fprintf('  Fig 8 - Part 3: Two RC pulses, after channel (minimal ISI)\n');
