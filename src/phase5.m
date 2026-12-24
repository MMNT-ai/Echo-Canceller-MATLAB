%% phase5.m - Phase 5 (Q38-Q43)
% Merged from Q38_39_40.m, Q41.m and phase5_q42_q43.m (the helper
% functions adc_model, agc_gain, dac_model, design_lowpass and
% mysosfilt also exist as separate files in this folder; the simplest
% duplicate of each is included once at the end).
% The original files are unchanged and the question code below is copied
% as-is. Only merging changes: the repeated 'close all; clc;' at the start
% of each question was removed (so earlier figures/output stay visible),
% duplicate helper functions are included once at the end, and the two
% different chain functions were renamed chain_q41 / chain_q42 (with
% their call sites) so MATLAB can tell them apart. baseline_setup, used
% by Q42/Q43 but not present in the phase5 folder, is copied as-is from
% phase4/baseline_setup.m at the end of this file. For duplicated
% helpers the best version was used (ls_channel from phase4), or the
% simplest-written one when performance is the same.
clear; close all; clc;

%% ===================== Q38, Q39 and Q40 (Q38_39_40.m) =====================
%% phase5_q38_q39_q40.m  -  Phase 5: Echo Cancellation (Q38, Q39, Q40)
% Self-contained script. Requires in the current folder:
%   ResearcherA.wav, ResearcherB.wav, room_A.txt, room_B.txt
%
% Timeline (18 s total, fs = 16 kHz):
%   0-2 s   : Training burst 1 (white noise), room_A, near-end silent
%   2-7 s   : Far-end speech only,            room_A, near-end silent
%   7-10 s  : Double talk (A + B),            room_A
%   10-13 s : Double talk (A + B),            room_B (mic moved at t = 10 s)
%   13-15 s : Training burst 2 (white noise), room_B, near-end silent
%   15-18 s : Far-end speech only,            room_B, near-end silent

clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible

reqFiles = {'ResearcherA.wav', 'ResearcherB.wav', 'room_A.txt', 'room_B.txt'};
for k = 1:numel(reqFiles)
    if ~exist(reqFiles{k}, 'file')
        error('Missing required file in current folder: %s', reqFiles{k});
    end
end

figDir   = fullfile(pwd, 'figures');
audioDir = fullfile(pwd, 'audio_phase5');
if ~exist(figDir, 'dir'),   mkdir(figDir);   end
if ~exist(audioDir, 'dir'), mkdir(audioDir); end

%% ===================== Baseline Setup (Table 3, Phases 0-3) =====================
Fa     = 192000;
fs     = 16000;
OSR    = Fa / fs;
fp     = 7200;
fst    = fs - fp;
BD     = 14;
BA     = 14;
N      = 1024;          % 64 ms FIR model
M_tr   = 2 * fs;        % 2 s training burst (32,000 samples)
enrTgt = 30;            % Target ENR = 30 dB for baseline white noise

[rec, ~] = design_lowpass('ellip', fp, fst, Fa);
[aa,  ~] = design_lowpass('ellip', fp, fst, Fa);

% Load room_A and room_B
RA = load('room_A.txt');
RB = load('room_B.txt');
hcA_raw = room_grid(RA(:, 1), RA(:, 2), Fa);
hcB_raw = room_grid(RB(:, 1), RB(:, 2), Fa);

% Phase 2 Prep 1: scale room_A to ERL = 6 dB (apply SAME kroom to room_B)
rng(0);
x_cal = 0.25 * randn(M_tr, 1);
P_noQ = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);
d0    = sound_system(x_cal, hcA_raw, [], 0, P_noQ);
kroom = sqrt(mean(x_cal.^2) * 10^(-0.6) / max(mean(d0.^2), eps));
hcA   = kroom * hcA_raw;
hcB   = kroom * hcB_raw;

% Phase 2 Prep 2: static AGC calibration on training noise (p = 0)
GD  = agc_gain(x_cal, 0);
xcq = dac_model(x_cal, OSR, rec, BD, GD);
dq0 = adc_model(fftfilt(hcA, xcq), OSR, aa, Inf, 1);
GA  = agc_gain(dq0, 0);

P = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', BD, 'BA', BA, 'GD', GD, 'GA', GA);

% Phase 3 true discrete-time channels (no noise, no quantisers)
hA_true = sound_system([1; zeros(N - 1, 1)], hcA, [], 0, P_noQ);
hB_true = sound_system([1; zeros(N - 1, 1)], hcB, [], 0, P_noQ);

% Phase 3 mic noise std sigma_v for ENR = 30 dB at ADC output (baseline noise)
y_cal     = sound_system(x_cal, hcA, [], 0, P_noQ);
g_aa      = mysosfilt(aa, [1; zeros(4095, 1)]);
noiseGain = sum(g_aa.^2);
sigma_v   = sqrt(mean(y_cal.^2) * 10^(-enrTgt / 10) / noiseGain);

fprintf('=== Baseline Calibration ===\n');
fprintf('kroom = %.5f | GD = %.4f | GA = %.4f | sigma_v = %.5f\n', kroom, GD, GA, sigma_v);
fprintf('Direct delay: room_A = %.3f ms (%.2f samp) | room_B = %.3f ms (%.2f samp)\n', ...
    RA(1,1)*1e3, RA(1,1)*fs, RB(1,1)*1e3, RB(1,1)*fs);
fprintf('ERL_A = %.2f dB | ERL_B = %.2f dB | Theoretical A_echo(hA on hB) = %.2f dB\n\n', ...
    -20*log10(norm(hA_true)), -20*log10(norm(hB_true)), ...
    10*log10(sum(hB_true.^2) / max(sum((hB_true - hA_true).^2), realmin)));

%% ===================== Load Phase 0 Voices & Build 18 s Conversation =====================
[rawA, frA] = audioread('ResearcherA.wav');
[rawB, frB] = audioread('ResearcherB.wav');

ac = to_fine_grid(rawA(:, 1), Fa / frA);
sc = to_fine_grid(rawB(:, 1), Fa / frB);
ac = (0.9 / max(abs(ac) + eps)) * ac;   % Far-end peak = 0.9
sc = (0.2 / max(abs(sc) + eps)) * sc;   % Near-end peak = 0.2

if numel(ac) < 75 * Fa
    error('ResearcherA.wav is shorter than 75 s.');
end
if numel(sc) < 137 * Fa
    error('ResearcherB.wav is shorter than 137 s.');
end

% Sample Researcher A excerpt (60-75 s) using far-end ADC (calibrated on whole A)
GF    = agc_gain(adc_model(ac, OSR, aa, Inf, 1), 0);
acEx  = ac(round(60 * Fa) + 1 : round(75 * Fa));
xA_ex = adc_model(acEx, OSR, aa, BA, GF);

% Researcher B excerpt (122-137 s) on the fine grid
scEx = sc(round(122 * Fa) + 1 : round(137 * Fa));
clear rawA rawB ac sc acEx;

T_tot = 18;
M_tot = T_tot * fs;
MF    = T_tot * Fa;

% Construct digital far-end input x_raw (18 s at fs)
x_raw = zeros(M_tot, 1);
rng(10); x_raw(1 : 2*fs)            = 0.25 * randn(2*fs, 1);      % 0-2 s:  training burst 1
x_raw(2*fs+1 : 13*fs)               = xA_ex(1 : 11*fs);           % 2-13 s: A speech (single + double talk)
rng(20); x_raw(13*fs+1 : 15*fs)     = 0.25 * randn(2*fs, 1);      % 13-15 s: training burst 2
x_raw(15*fs+1 : 18*fs)              = xA_ex(11*fs+1 : 14*fs);     % 15-18 s: A speech only

% Construct continuous-time near-end speech sc_conv (18 s at Fa)
sc_conv = zeros(MF, 1);
sc_conv(7*Fa+1 : 13*Fa) = scEx(1 : 6*Fa);                         % 7-13 s: B speaks (room_A then room_B)

% Pass through DAC once (continuous), then rooms with instantaneous move at t = 10 s
[xc, ~, x] = dac_model(x_raw, OSR, rec, BD, GD);                  % x = quantised DAC reference
ycA = fftfilt(hcA, xc);
ycB = fftfilt(hcB, xc);
idx10_f = 10 * Fa;
yc  = [ycA(1:idx10_f); ycB(idx10_f+1:end)];
clear ycA ycB xc;

rng(30);
v_fine = sigma_v * randn(MF, 1);
mc     = yc + sc_conv + v_fine;

% Full ADC output d[n], plus noiseless/unquantised components for simulation metrics
d      = adc_model(mc, OSR, aa, BA, GA);
y_true = adc_model(yc, OSR, aa, Inf, 1);
s_true = adc_model(sc_conv, OSR, aa, Inf, 1);
v_true = d - y_true - s_true;                                     % filtered mic noise + ADC quant error
clear yc sc_conv v_fine mc;

%% ===================== Estimate hhat_1 From First Burst Only (0-2 s) =====================
idx_b1 = 1 : 2*fs;
hhat_1 = ls_channel(x(idx_b1), d(idx_b1), N, 0);
yhat_1 = filter(hhat_1, 1, x);
e_1    = d - yhat_1;

% Helper metrics
pow_of  = @(z) mean(z.^2);
erle_dB = @(ds, es) 10 * log10(max(pow_of(ds), realmin) / max(pow_of(es), realmin));
mis_dB  = @(h0, he) 10 * log10(sum((h0 - he).^2) / max(sum(h0.^2), realmin));

fprintf('First burst (0-2 s) misalignment vs h_A: %.2f dB\n', mis_dB(hA_true, hhat_1));
fprintf('First burst (0-2 s) misalignment vs h_B: %.2f dB\n\n', mis_dB(hB_true, hhat_1));

%% ===================== Q38: Segment-by-Segment Metrics & Plots =====================
segNames = { ...
    '0-2s  Train1 (room A)', ...
    '2-7s  FE only (room A)', ...
    '7-10s DblTalk (room A)', ...
    '10-13s DblTalk (room B)', ...
    '13-15s Train2 (room B)', ...
    '15-18s FE only (room B)'};
segBounds = [0 2; 2 7; 7 10; 10 13; 13 15; 15 18];

ERLE_seg  = zeros(6, 1);
Aecho_seg = zeros(6, 1);
fprintf('============================================================================================\n');
fprintf('Q38: Per-Segment Performance (using hhat_1 from first burst only)\n');
fprintf('============================================================================================\n');
fprintf('%-25s | %-9s | %-9s | %-10s | %-10s | %-10s\n', ...
    'Segment', 'RMS(x)', 'RMS(s)', 'ERLE (dB)', 'A_echo(dB)', 'ENR_seg');
fprintf('%s\n', repmat('-', 1, 92));

for k = 1:6
    idx = (segBounds(k, 1)*fs + 1) : (segBounds(k, 2)*fs);
    res_k = y_true(idx) - yhat_1(idx);
    ERLE_seg(k)  = erle_dB(d(idx), e_1(idx));
    Aecho_seg(k) = erle_dB(y_true(idx), res_k);
    enr_k        = erle_dB(y_true(idx), v_true(idx));
    fprintf('%-25s | %9.4f | %9.4f | %10.2f | %10.2f | %7.2f dB\n', ...
        segNames{k}, sqrt(pow_of(x(idx))), sqrt(pow_of(s_true(idx))), ...
        ERLE_seg(k), Aecho_seg(k), enr_k);
end

% Plot Q38(a): x[n], d[n], e_1[n] across full 18 s
t = (0 : M_tot - 1).' / fs;
fig38a = figure('Name', 'Q38: 18 s Conversation Signals', 'Position', [70 60 1120 720]);
bLines = [2 7 10 13 15];

subplot(3, 1, 1);
plot(t, x, 'Color', [0.10 0.35 0.78], 'LineWidth', 0.6); grid on; xlim([0 18]); ylim([-1.05 1.05]);
for b = bLines, xline(b, '--k', 'LineWidth', 1.0); end
ylabel('x[n]'); title('Q38: Far-End Reference x[n] (DAC input)');
text(1, 0.90, 'Train 1', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
text(4.5, 0.90, 'FE only (A)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
text(8.5, 0.90, 'Double Talk (A)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
text(11.5, 0.90, 'Double Talk (B)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
text(14, 0.90, 'Train 2 (B)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);
text(16.5, 0.90, 'FE only (B)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8);

subplot(3, 1, 2);
plot(t, d, 'Color', [0.75 0.25 0.12], 'LineWidth', 0.6); grid on; xlim([0 18]); ylim([-0.6 0.6]);
for b = bLines, xline(b, '--k', 'LineWidth', 1.0); end
ylabel('d[n]'); title('Microphone Signal d[n] (echo + near-end speech + noise)');

subplot(3, 1, 3);
plot(t, e_1, 'Color', [0.05 0.52 0.32], 'LineWidth', 0.6); grid on; xlim([0 18]); ylim([-0.6 0.6]);
for b = bLines, xline(b, '--k', 'LineWidth', 1.0); end
xlabel('Time (s)'); ylabel('e[n]');
title('Canceller Output e[n] = d[n] - ŷ[n]  (estimated from 0-2 s burst only)');

hide_axes_toolbar(fig38a);
exportgraphics(fig38a, fullfile(figDir, 'q38_signals_18s.png'), 'Resolution', 150);

% Plot Q38(b): ERLE vs A_echo per segment
fig38b = figure('Name', 'Q38: ERLE vs True Echo Attenuation', 'Position', [100 90 980 440]);
bar([ERLE_seg, Aecho_seg], 'grouped'); hold on;
yline(0, '-k', 'LineWidth', 0.9);
set(gca, 'XTick', 1:6, ...
    'XTickLabel', {'0-2s\newlineTrain1', '2-7s\newlineFE (A)', '7-10s\newlineDT (A)', ...
                   '10-13s\newlineDT (B)', '13-15s\newlineTrain2', '15-18s\newlineFE (B)'}, ...
    'TickLabelInterpreter', 'tex');
ylabel('dB');
title('Q38: Measurable ERLE vs True Echo Attenuation A_{echo} (hhat_1 only)');
legend('ERLE = 10log_{10}(P_d / P_e)', 'A_{echo} = 10log_{10}(P_y / P_{y - ŷ})', 'Location', 'northeast');
grid on;

hide_axes_toolbar(fig38b);
exportgraphics(fig38b, fullfile(figDir, 'q38_metrics_by_segment.png'), 'Resolution', 150);

%% ===================== Q39: Double Talk Analysis (7-10 s, room_A) =====================
idx_dtA    = (7*fs + 1) : (10*fs);
s_dtA      = s_true(idx_dtA);
y_dtA      = y_true(idx_dtA);
res_dtA    = y_dtA - yhat_1(idx_dtA);
v_dtA      = v_true(idx_dtA);
e_dtA      = e_1(idx_dtA);

P_s_dtA    = pow_of(s_dtA);
P_y_dtA    = pow_of(y_dtA);
P_res_dtA  = pow_of(res_dtA);
P_v_dtA    = pow_of(v_dtA);
s_check    = e_dtA - res_dtA - v_dtA;          % should equal s_dtA exactly

fprintf('\n============================================================================================\n');
fprintf('Q39: Double Talk (7-10 s, room_A)\n');
fprintf('============================================================================================\n');
fprintf('Near-end voice power  P_s       = %.2f dB  (RMS = %.4f)\n', 10*log10(P_s_dtA),   sqrt(P_s_dtA));
fprintf('True echo power       P_y       = %.2f dB  (RMS = %.4f)\n', 10*log10(P_y_dtA),   sqrt(P_y_dtA));
fprintf('Residual echo power   P_(y-yh)  = %.2f dB  (RMS = %.4f)\n', 10*log10(P_res_dtA), sqrt(P_res_dtA));
fprintf('Noise + quant power   P_v       = %.2f dB  (RMS = %.4f)\n', 10*log10(P_v_dtA),   sqrt(P_v_dtA));
fprintf('Ratio P_(y-yhat) / P_s          = %.2f dB  (near-end exceeds residual echo by +%.2f dB)\n', ...
    10*log10(P_res_dtA / max(P_s_dtA, realmin)), 10*log10(P_s_dtA / max(P_res_dtA, realmin)));
fprintf('Ratio P_(y-yhat) / P_v          = %.2f dB  (residual echo vs noise floor)\n', ...
    10*log10(P_res_dtA / max(P_v_dtA, realmin)));
fprintf('Max |(e - residual - v) - s|    = %.2e  (0 => near-end voice completely untouched)\n', ...
    max(abs(s_check - s_dtA)));

% Pick loudest 200 ms window inside 7-10 s for a clear zoom plot
winN = round(0.2 * fs);
envS = conv(s_dtA.^2, ones(winN, 1), 'valid');
[~, iMax] = max(envS);
zIdx = idx_dtA(iMax : iMax + winN - 1);

fig39 = figure('Name', 'Q39: Double Talk Zoom & Comparison', 'Position', [90 80 1100 440]);
subplot(1, 2, 1);
plot(t(zIdx), s_true(zIdx), 'Color', [0.10 0.55 0.25], 'LineWidth', 1.4); hold on;
plot(t(zIdx), e_1(zIdx), 'Color', [0.05 0.30 0.78], 'LineWidth', 0.9, 'LineStyle', '--');
plot(t(zIdx), y_true(zIdx) - yhat_1(zIdx), 'Color', [0.85 0.15 0.15], 'LineWidth', 1.2);
xlabel('Time (s)'); ylabel('Amplitude');
title('Q39(a): 200 ms Double-Talk Zoom (7-10 s)');
legend('Near-end voice s[n]', 'Canceller output e[n]', 'Residual echo y[n] - ŷ[n]', 'Location', 'best');
grid on;

subplot(1, 2, 2);
bar([10*log10(P_y_dtA), 10*log10(P_s_dtA), 10*log10(P_v_dtA), 10*log10(P_res_dtA)]);
set(gca, 'XTick', 1:4, ...
    'XTickLabel', {'True Echo\newlineP_y', 'Near-End\newlineP_s', 'Noise\newlineP_v', 'Residual Echo\newlineP_{y-ŷ}'}, ...
    'TickLabelInterpreter', 'tex');
ylabel('Power (dB)');
title('Q39(b): Double-Talk Power Budget (7-10 s)');
grid on;

hide_axes_toolbar(fig39);
exportgraphics(fig39, fullfile(figDir, 'q39_double_talk_comparison.png'), 'Resolution', 150);

%% ===================== Q40: Room Change & Retraining (13-15 s) =====================
idx_dtB = (10*fs + 1) : (13*fs);
idx_b2  = (13*fs + 1) : (15*fs);
idx_feB = (15*fs + 1) : (18*fs);

% Retrain on the second burst (room_B, 13-15 s) using ls_channel directly
hhat_2 = ls_channel(x(idx_b2), d(idx_b2), N, 0);

% Also compare skipping the first N rows to avoid the 64 ms tail from t < 13 s
X_b2 = toeplitz(x(idx_b2), [x(idx_b2(1)), zeros(1, N - 1)]);
hhat_2_clean = X_b2(N+1:end, :) \ d(idx_b2(N+1:end));
clear X_b2;

yhat_2 = filter(hhat_2, 1, x);
e_2    = d - yhat_2;

% Combined output if canceller switches from hhat_1 to hhat_2 right after burst 2 (t = 15 s)
e_retrained = e_1;
e_retrained(idx_feB) = e_2(idx_feB);

fprintf('\n============================================================================================\n');
fprintf('Q40: After Room Change (room_B) — Stale hhat_1 vs Retrained hhat_2 (13-15 s)\n');
fprintf('============================================================================================\n');
fprintf('Inner product term -2*hB^T*hA / ||hB||^2 = %.3f  (0 => -3 dB; >0 => worse than -3 dB)\n', ...
    -2 * (hB_true.' * hA_true) / sum(hB_true.^2));
fprintf('||hB - hA||^2 / ||hB||^2                 = %.3f  (%.2f dB => A_echo = %.2f dB)\n', ...
    sum((hB_true - hA_true).^2) / sum(hB_true.^2), ...
    mis_dB(hB_true, hA_true), -mis_dB(hB_true, hA_true));
fprintf('Misalignment of hhat_2 (naive 13-15 s)   = %.2f dB\n', mis_dB(hB_true, hhat_2));
fprintf('Misalignment of hhat_2 (skip first N)    = %.2f dB\n\n', mis_dB(hB_true, hhat_2_clean));

fprintf('%-24s | %-12s | %-12s | %-12s | %-12s\n', ...
    'room_B Segment', 'ERLE (hhat1)', 'ERLE (hhat2)', 'A_echo (h1)', 'A_echo (h2)');
fprintf('%s\n', repmat('-', 1, 82));
segsB = {idx_dtB, idx_b2, idx_feB};
labsB = {'10-13s DblTalk (B)', '13-15s Train2 (B)', '15-18s FE only (B)'};
erle_comp  = zeros(3, 2);
aecho_comp = zeros(3, 2);
for k = 1:3
    ix = segsB{k};
    erle_comp(k, 1)  = erle_dB(d(ix), e_1(ix));
    erle_comp(k, 2)  = erle_dB(d(ix), e_2(ix));
    aecho_comp(k, 1) = erle_dB(y_true(ix), y_true(ix) - yhat_1(ix));
    aecho_comp(k, 2) = erle_dB(y_true(ix), y_true(ix) - yhat_2(ix));
    fprintf('%-24s | %9.2f dB | %9.2f dB | %9.2f dB | %9.2f dB\n', ...
        labsB{k}, erle_comp(k, 1), erle_comp(k, 2), aecho_comp(k, 1), aecho_comp(k, 2));
end

% Frequency-domain view of why A_echo < 0 with stale estimate
Nfft = 4096;
[HB_f, fHz] = freqz(hB_true, 1, Nfft, fs);
[Herr1_f, ~] = freqz(hB_true - hhat_1, 1, Nfft, fs);
[Herr2_f, ~] = freqz(hB_true - hhat_2, 1, Nfft, fs);

fig40 = figure('Name', 'Q40: Room Change & Retraining', 'Position', [70 60 1160 440]);
subplot(1, 3, 1);
plot(fHz/1e3, 20*log10(max(abs(HB_f), 1e-6)), 'k', 'LineWidth', 1.2); hold on;
plot(fHz/1e3, 20*log10(max(abs(Herr1_f), 1e-6)), 'r', 'LineWidth', 0.9);
plot(fHz/1e3, 20*log10(max(abs(Herr2_f), 1e-6)), 'b', 'LineWidth', 1.0);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q40(a): |H_B| vs Residual Path Error');
legend('|H_B| (no canceller)', '|H_B - Hhat_1| (stale)', '|H_B - Hhat_2| (retrained)', 'Location', 'southwest');
xlim([0 fs/2e3]); ylim([-65 20]); grid on;

subplot(1, 3, 2);
bar([erle_comp(3, :); aecho_comp(3, :)], 'grouped'); hold on;
yline(0, '-k', 'LineWidth', 0.9);
set(gca, 'XTick', [1 2], 'XTickLabel', {'ERLE', 'A_{echo}'}, 'TickLabelInterpreter', 'tex');
ylabel('dB');
title('Q40(b): 15-18 s (FE Only, room_B)');
legend('Stale hhat_1 (0-2 s)', 'Retrained hhat_2 (13-15 s)', 'Location', 'northwest');
grid on;

subplot(1, 3, 3);
ixP = (14.8*fs + 1) : (18*fs);
plot(t(ixP), e_1(ixP), 'Color', [0.85 0.20 0.15], 'LineWidth', 0.7); hold on;
plot(t(ixP), e_retrained(ixP), 'Color', [0.05 0.52 0.32], 'LineWidth', 0.7);
xline(15, '--k', 'Switch to hhat_2', 'LabelVerticalAlignment', 'bottom');
xlabel('Time (s)'); ylabel('e[n]');
title('Q40(c): Recovery After Retraining');
legend('Stale hhat_1', 'Switched to hhat_2', 'Location', 'best');
xlim([14.8 18]); grid on;

hide_axes_toolbar(fig40);
exportgraphics(fig40, fullfile(figDir, 'q40_room_change_retrain.png'), 'Resolution', 150);

%% ===================== Save Phase 5 Audio Deliverables (Common Scale) =====================
pkCommon = max([max(abs(x)), max(abs(d)), max(abs(e_1)), max(abs(e_retrained)), eps]);
scAud    = 0.85 / max(pkCommon, 1);   % preserve relative levels unless exceeding 0.85

audiowrite(fullfile(audioDir, 'phase5_far_end_x.wav'),           scAud * x,           fs);
audiowrite(fullfile(audioDir, 'phase5_mic_d.wav'),               scAud * d,           fs);
audiowrite(fullfile(audioDir, 'phase5_out_e1_stale.wav'),        scAud * e_1,         fs);
audiowrite(fullfile(audioDir, 'phase5_out_e_retrained.wav'),     scAud * e_retrained, fs);

fprintf('\nSaved figures in:     %s\n', figDir);
fprintf('Saved audio WAVs in:  %s\n', audioDir);

%% ===================== Q41 (Q41.m) =====================
%% phase5_q41.m - Q41: ERLE vs model length N, T60 = 300 ms room
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192e3; fs = 16e3; fp = 7.2e3; OSR = Fa/fs;
[aa,~] = design_lowpass('ellip', fp, fs-fp, Fa); rec = aa;

%% Room: make_room(0.5, 0.30, 0.40, 5000), scaled to ERL = 6 dB, no mic noise,
%% converters without quantisers (isolates the truncation effect; Q42 covers resolution)
dist = 0.5; T60 = 0.30; Tmax = 0.40; K = 5000; c = 343; t0 = dist/c;
rng(41);                                           % fixed room for the whole question
[tau, a] = make_room(dist, T60, Tmax, K);
hc = accumarray(round(tau(:)*Fa)+1, a(:));

x0 = 0.25*randn(2*fs,1);                           % ERL 6 dB scaling
d0 = adc_model(fftfilt(hc, dac_model(x0,OSR,rec,Inf,1)), OSR, aa, Inf, 1);
k  = sqrt(mean(x0.^2)*10^(-0.6)/mean(d0.^2)); hc = k*hc; a = k*a;

%% Training and test data
Ns = [128 192 256 384 512 768 1024 1536 2048]; Nmax = max(Ns);
M  = round(1.5*fs); Mtest = 2*fs; nTr = 3;
ERLE = zeros(nTr, numel(Ns));
for tr = 1:nTr
    xtr = 0.25*randn(M,1);       dtr = chain_q41(xtr, hc, rec, aa, OSR);
    xte = 0.25*randn(Mtest,1);   dte = chain_q41(xte, hc, rec, aa, OSR);
    X = toeplitz(xtr, [xtr(1) zeros(1,Nmax-1)]);   % M x Nmax, built once
    G = X'*X; p = X'*dtr;                          % Gram of first N columns = G(1:N,1:N)
    for i = 1:numel(Ns)
        N = Ns(i); hh = G(1:N,1:N) \ p(1:N);
        e = dte - filter(hh,1,xte);
        ERLE(tr,i) = 10*log10(mean(dte.^2)/mean(e.^2));
    end
end
ERLEm = mean(ERLE,1);

%% Reference channel, energy beyond tap N, prediction
hfull = chain_q41([1; zeros(7999,1)], hc, rec, aa, OSR);   % 500 ms of h[n]
Etot  = sum(hfull.^2);
ERLE_h = zeros(size(Ns)); ERLE_pred = zeros(size(Ns));
tau_a = T60/(3*log(10)); rho = K/(Tmax - t0 - 0.010); t1 = t0 + 0.010;
E1 = (0.18*k)^2*rho;                               % late energy density at t0 (per s, path gains)
Eg_tot = sum(a.^2);                                % path-gain energy of the whole room
for i = 1:numel(Ns)
    N = Ns(i);
    ERLE_h(i) = 10*log10(Etot/sum(hfull(N+1:end).^2));           % from the true tail of h
    T = N/fs;                                                    % tail energy of the model (path gains)
    Et = E1*tau_a/2*(exp(-2*(max(T,t1)-t0)/tau_a) - exp(-2*(Tmax-t0)/tau_a));
    if T < t1, Et = Et + sum(a(2:4).^2.*(tau(2:4) > T)); end     % early paths not yet covered
    ERLE_pred(i) = -10*log10(Et/Eg_tot*(1 + N/M));
end

%% Slope check: 60/(fs*T60) dB per tap
pf = polyfit(Ns(Ns>=384), ERLEm(Ns>=384), 1);
fprintf('Measured slope %.4f dB/tap, predicted 60/(fs*T60) = %.4f dB/tap\n', pf(1), 60/(fs*T60));
fprintf('%6s %10s %12s %12s\n','N','ERLE meas','ERLE from h','ERLE pred');
for i = 1:numel(Ns), fprintf('%6d %10.2f %12.2f %12.2f\n', Ns(i), ERLEm(i), ERLE_h(i), ERLE_pred(i)); end

figure; plot(Ns, ERLEm, 'bo-', 'LineWidth',1.4); hold on;
plot(Ns, ERLE_h, 'g^--'); plot(Ns, ERLE_pred, 'r.-', 'LineWidth',1.2);
grid on; xlabel('model length N (taps)'); ylabel('ERLE (dB)');
legend('measured (new white noise)','from tail of true h','formula (exp. tail + (1+N/M))','Location','northwest');
title('Q41: ERLE vs N, T_{60} = 300 ms');
exportgraphics(gcf, fullfile(figDir, 'q41_erle_vs_n.png'), 'Resolution', 150);

%% ===================== Q42 and Q43 (phase5_q42_q43.m) =====================
%% phase5_q42_q43.m  -  Q42 (ERLE vs ADC bits) and Q43 (tanh loudspeaker)
clear; rng(7);  % merged: 'close all; clc;' removed so earlier figures/output stay visible
trials = 2;  M = 32000;  Mt = 64000;
keep_ENR = false;          % Q43: false = noise unchanged, true = noise scaled with the level

%% Baseline from your friend's function
S  = baseline_setup();
P.OSR = S.OSR;  P.sosRec = S.rec;  P.sosAA = S.aa;  P.hcs = S.hc;
N  = S.N;  BD = S.BD;  sf = S.sigv;  GD = S.GD;  GA = S.GA;
Py = 0.25^2*norm(S.hfull)^2;  Pv = Py/1000;               % echo power, noise power (ENR 30 dB)
fprintf('Py = %.5f | sigma_fine = %.5f | GD = %.3f | GA = %.3f\n\n', Py, sf, GD, GA);

%% ---------------- Q42: ERLE against BA ----------------
BAs = 4:16;  erle42 = zeros(size(BAs));  floor42 = zeros(size(BAs));
for i = 1:numel(BAs)
    BA = BAs(i);  r = zeros(trials,1);
    for t = 1:trials, r(t) = erle_run(1, BA, BD, 0, sf, GD, GA, N, P, M, Mt); end
    erle42(i) = mean(r);
    Pq = (2/2^BA/GA)^2/12;                               % quantisation noise power
    floor42(i) = 10*log10((Py+Pv+Pq)/(Pv+Pq));           % noise-limited ERLE
    fprintf('BA = %2d   ERLE = %5.2f dB   Pq/Pv = %6.1f dB   noise-limited ERLE = %5.1f dB\n', ...
            BA, erle42(i), 10*log10(Pq/Pv), floor42(i));
end
figure; plot(BAs, erle42, 'bo-', 'LineWidth', 1.3); hold on;
plot(BAs, floor42, 'r--'); yline(30, ':k', 'ENR = 30 dB');
plot(14, erle42(BAs==14), 'ks', 'MarkerSize', 10);
xlabel('ADC resolution B_A (bits)'); ylabel('ERLE (dB)'); grid on;
legend('measured','noise-limited prediction','','B_A = 14 (Phase 1)','Location','southeast');
title('Q42: ERLE against ADC resolution');
exportgraphics(gcf, fullfile(figDir, 'q42_erle_vs_bits.png'), 'Resolution', 150);

%% ---------------- Q43: tanh loudspeaker ----------------
levels = [1 0.1];  betas = [0 1 3];   % beta = 0: linear loudspeaker (reference)
erle43 = zeros(numel(betas), numel(levels));
for L = 1:numel(levels)
    lev = levels(L);
    if keep_ENR, sf_l = sf*lev; else, sf_l = sf; end
    xcl = lev*0.25*randn(80000,1);
    for b = 1:numel(betas)
        GD_l = agc_gain(xcl, 0);
        [~,dr] = chain_q42(xcl, Inf, Inf, 1, 1, betas(b), sf_l, P);  GA_l = agc_gain(dr, 0);
        r = zeros(trials,1);
        for t = 1:trials, r(t) = erle_run(lev, 14, 14, betas(b), sf_l, GD_l, GA_l, N, P, M, Mt); end
        erle43(b,L) = mean(r);
        fprintf('level %.1f   beta = %d   ERLE = %5.2f dB\n', lev, betas(b), erle43(b,L));
    end
end
figure; bar(erle43);
set(gca, 'XTickLabel', {'linear','\beta = 1','\beta = 3'});
ylabel('ERLE (dB)'); grid on; legend('full level','one tenth of the level');
title('Q43: ERLE with a tanh loudspeaker');
exportgraphics(gcf, fullfile(figDir, 'q43_tanh_erle.png'), 'Resolution', 150);

%% ===================== Local Helper Functions =====================
% Duplicate helper functions from the original files are included once.
% ls_channel copied as-is from phase4/ls_channel.m (best duplicate for lambda > 0)
function h = ls_channel(x, d, N, lambda)
% Least-squares channel estimate, eq. (7) (lambda = 0) and (8) (lambda > 0).
% x, d: column vectors of equal length M; N: number of taps
    if nargin < 4, lambda = 0; end
    x = x(:); d = d(:); M = numel(x);
    X = toeplitz(x, [x(1) zeros(1, N-1)]);          % M x N, zeros before n = 0
    if lambda == 0
        h = X \ d;                                  % QR-based LS, numerically stable
    else
        h = [X; sqrt(lambda)*eye(N)] \ [d; zeros(N,1)];   % same as (X'X + lambda I)^-1 X'd
    end
end

function [d, xq] = sound_system(x, hc, sc, sigma_v, P)
    [xc, ~, xq] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    mc = fftfilt(hc, xc);
    if ~isempty(sc)
        mc = mc + sc(1:numel(mc));
    end
    if sigma_v > 0
        mc = mc + sigma_v * randn(size(mc));
    end
    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
end

function hc = room_grid(tau, a, Fa)
    hc = accumarray(round(tau(:) * Fa) + 1, a(:));
end

% to_fine_grid: phase2.m version (simplest duplicate; same FFT interpolation)
function y = to_fine_grid(x, L)
    if L == 1, y = double(x(:)); return; end
    xCol = double(x(:));
    M = length(xCol);
    X = fft(xCol);
    Y = zeros(L * M, 1);
    if mod(M, 2) == 0
        half = M / 2;
        Y(1:half) = L * X(1:half);
        Y(half + 1) = 0.5 * L * X(half + 1);
        Y(L * M - half + 1) = 0.5 * L * X(half + 1);
        Y(L * M - half + 2 : L * M) = L * X(half + 2 : M);
    else
        half = (M - 1) / 2;
        Y(1 : half + 1) = L * X(1 : half + 1);
        Y(L * M - half + 1 : L * M) = L * X(half + 2 : M);
    end
    y = real(ifft(Y));
end

function hide_axes_toolbar(fig)
    axs = findall(fig, 'Type', 'axes');
    for i = 1:numel(axs)
        if isprop(axs(i), 'Toolbar') && ~isempty(axs(i).Toolbar)
            axs(i).Toolbar.Visible = 'off';
        end
    end
end

function d = adc_model(mc, OSR, aa, B, G)
    mc = mc(:);
    y  = mysosfilt(aa, mc);
    d  = y(1:OSR:end);
    if ~isinf(B)
        q = 2 / 2^B;
        d = round(G * d / q) * q;
        d = min(max(d, -1), 1 - q);
        d = d / G;
    end
end

function G = agc_gain(w, p)
    w = abs(w(:));
    K = length(w);
    k = ceil((1 - p) * K - 1e-9);
    k = min(max(k, 1), K);
    s = sort(w);
    G = 1 / s(k);
end

function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
    x = x(:);
    if isinf(B)
        xq = x;
    else
        q  = 2 / 2^B;
        xq = round(G * x / q) * q;
        xq = min(max(xq, -1), 1 - q);
        xq = xq / G;
    end
    xs = repelem(xq, OSR);
    xc = mysosfilt(rec, xs);
end

% design_lowpass: Q26 version (simplest duplicate)
function [sos, n] = design_lowpass(type, fp, fst, Fa)
    Rp = 1;
    Rs = 40;
    Wp = fp / (Fa / 2);
    Ws = fst / (Fa / 2);
    switch lower(type)
        case 'butter'
            [n, Wn]   = buttord(Wp, Ws, Rp, Rs);
            [z, p, k] = butter(n, Wn);
        case 'ellip'
            [n, ~]    = ellipord(Wp, Ws, Rp, Rs);
            [z, p, k] = ellip(n, Rp, Rs, Wp);
        otherwise
            error('Unsupported filter type "%s".', type);
    end
    sos = zp2sos(z, p, k);
end

function y = mysosfilt(sos, x)
    y = x;
    if isempty(sos), return; end
    for r = 1:size(sos, 1)
        y = filter(sos(r, 1:3), sos(r, 4:6), y);
    end
end

% chain from Q41.m, renamed (see header)
function d = chain_q41(x, hc, rec, aa, OSR)             % x -> DAC -> room -> ADC (no noise, no quantisers)
    xc = dac_model(x, OSR, rec, Inf, 1);
    mc = conv(xc, hc); mc = mc(1:numel(x)*OSR);
    d  = adc_model(mc, OSR, aa, Inf, 1);
end

function [tau, a] = make_room(dist, T60, Tmax, K)   % from the handout
    c = 343; t0 = dist/c;
    tau = t0 + [0 2.4 4.4 7.0]*1e-3; a = [1 0.55 -0.40 0.32];
    tl = t0 + 0.010 + (Tmax - t0 - 0.010)*rand(1,K);
    al = 0.18*randn(1,K).*exp(-(tl - t0)/(T60/(3*log(10))));
    tau = [tau tl]; a = [a al];
end

% chain from phase5_q42_q43.m, renamed (see header)
function [xq, d] = chain_q42(x, BA, BD, GD, GA, beta, sf, P)
    [xc, ~, xq] = dac_model(x, P.OSR, P.sosRec, BD, GD);   % quantiser, hold, filter
    if beta > 0, xc = tanh(beta*xc)/beta; end              % distorting loudspeaker
    mc = fftfilt(P.hcs, xc);                               % room (first numel(xc) samples)
    mc = mc + sf*randn(size(mc));                          % microphone noise
    d  = adc_model(mc, P.OSR, P.sosAA, BA, GA);
end

function e = erle_run(level, BA, BD, beta, sf, GD, GA, N, P, M, Mt)
    xt = level*0.25*randn(M,1);                            % training
    [xq, d] = chain_q42(xt, BA, BD, GD, GA, beta, sf, P);
    hh = ls_channel(xq, d, N, 0);                          % reference = quantised samples
    xn = level*0.25*randn(Mt,1);                           % new white noise
    [xqn, dn] = chain_q42(xn, BA, BD, GD, GA, beta, sf, P);
    ee = dn - filter(hh, 1, xqn);
    e  = 10*log10(mean(dn.^2)/mean(ee.^2));
end

% baseline_setup copied as-is from phase4/baseline_setup.m (used by Q42/Q43)
function S = baseline_setup()
% Baseline of Table 3: room_A scaled to ERL = 6 dB, AGC gains, sigma_v for ENR = 30 dB, true h[n].
    Fa = 192e3; fs = 16e3; fp = 7.2e3; OSR = Fa/fs; BD = 14; BA = 14; N = 1024;
    [aa,~] = design_lowpass('ellip', fp, fs-fp, Fa); rec = aa;
    R = load('room_A.txt'); hc0 = accumarray(round(R(:,1)*Fa)+1, R(:,2));

    rng(0); x = 0.25*randn(2*fs,1);                       % calibration noise (as in Q29)
    d0 = adc_model(fftfilt(hc0, dac_model(x,OSR,rec,Inf,1)), OSR, aa, Inf, 1);
    k  = sqrt(mean(x.^2)*10^(-0.6)/mean(d0.^2));  hc = k*hc0;
    GD = agc_gain(x,0);
    xcq = dac_model(x,OSR,rec,BD,GD);
    GA = agc_gain(adc_model(fftfilt(hc,xcq),OSR,aa,Inf,1), 0);

    ximp = [1; zeros(1199,1)];                            % true channel (no noise, no quantiser)
    xc = dac_model(ximp,OSR,rec,Inf,1);
    mc = conv(xc,hc); mc = mc(1:numel(ximp)*OSR);
    hfull = adc_model(mc,OSR,aa,Inf,1);

    Py = 0.25^2*norm(hfull)^2;                            % echo power at ADC, training noise
    Haa = freqz(aa, 2^18);  gn = mean(abs(Haa).^2);       % noise power gain of the AA filter
    sigv = sqrt(Py/1000/gn);                              % ENR = 30 dB

    S = struct('Fa',Fa,'fs',fs,'OSR',OSR,'BD',BD,'BA',BA,'N',N,'rec',rec,'aa',aa, ...
               'hc',hc,'GD',GD,'GA',GA,'sigv',sigv,'h',hfull(1:N),'hfull',hfull,'kroom',k);
end
