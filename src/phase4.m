%% phase4.m - Phase 4 (Q31-Q37)
% Merged from Q31.m, Q32.m, Q33.m, q34_q37.m, Q35_36.m,
% baseline_setup.m and ls_channel.m, in that order (so Q37 runs as part
% of q34_q37.m, before Q35/Q36).
% The original files are unchanged and the question code below is copied
% as-is. Only merging changes: the repeated 'close all; clc;' at the start
% of each question was removed (so earlier figures/output stay visible)
% and duplicate helper functions are included once at the end (the
% identical chain from Q32/Q33 once, simplest version; ls_channel from
% ls_channel.m, the best version for lambda > 0; to_fine_grid from
% phase2.m and design_lowpass from Q26.m, the simplest duplicates;
% the remaining helpers from Q35_36.m / Q38_39_40.m). For duplicated
% helpers the best version was used, or the simplest-written one when
% performance is the same.
clear; close all; clc;

figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% ===================== Q31 (Q31.m) =====================
%% phase4_q31.m - Q31: hand example check
clear;  % merged: 'clc;' removed so earlier output stays visible
x = [2; 1; -1; 2]; h = [0.5; 0.25]; N = 2; M = numel(x);
X = toeplitz(x, [x(1) zeros(1,N-1)]);

% ---- no noise ----
d = X*h;
fprintf('X =\n'); disp(X);
fprintf('X''X =\n'); disp(X'*X);
fprintf('X''d ='); disp((X'*d).');
hhat = (X'*X) \ (X'*d);
fprintf('hhat (hand route)  = [%.6f %.6f]\n', hhat);
fprintf('hhat (ls_channel)  = [%.6f %.6f]\n', ls_channel(x, d, N, 0));

% ---- with noise ----
v  = [0.1; -0.1; 0.1; -0.1];
dn = X*h + v;
fprintf('\nX''d (noisy) ='); disp((X'*dn).');
hn = (X'*X) \ (X'*dn);
e  = dn - X*hn;
fprintf('hhat (hand route)  = [%.6f %.6f]\n', hn);
fprintf('hhat (ls_channel)  = [%.6f %.6f]\n', ls_channel(x, dn, N, 0));
fprintf('e = '); disp(e.');
fprintf('X''e = [%.2e %.2e]  (should be 0)\n', X'*e);

%% ===================== Q32 (Q32.m) =====================
%% phase4_q32.m - Q32: LS estimate of the baseline channel
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
S = baseline_setup();  N = S.N; fs = S.fs; M = 32000;

rng(10);
x = 0.25*randn(M,1);                                 % training signal
[d, xq] = chain(x, S);                               % xq = samples really converted = canceller reference
hhat = ls_channel(xq, d, N, 0);
h = S.h;

mis = 10*log10(norm(h-hhat)^2/norm(h)^2);
ENR = 10*log10(mean(filter(h,1,xq).^2)/mean((d-filter(h,1,xq)).^2));
fprintf('sigma_v = %.5f,  ENR (training) = %.2f dB\n', S.sigv, ENR);
fprintf('Q32: misalignment = %.2f dB\n', mis);
fprintf('     prediction N/(M*ENR) = %.2f dB\n', 10*log10(N/(M*10^(ENR/10))));
fprintf('     energy of h beyond tap %d (truncation) = %.1f dB\n', N, ...
        10*log10(sum(S.hfull(N+1:end).^2)/sum(S.hfull.^2)+eps));

n = (0:N-1)'; t = n/fs*1e3;
figure('Position',[80 60 1000 650]);
subplot(2,1,1);
stem(t, h, 'b', 'MarkerSize',3); hold on; stem(t, hhat, 'r.', 'MarkerSize',4);
grid on; xlim([0 64]); xlabel('time (ms)'); ylabel('amplitude');
legend('h[n] (true)','\^h[n] (LS estimate)'); title(sprintf('Q32: M = %d, N = %d, misalignment = %.1f dB', M, N, mis));
subplot(2,1,2);
stem(t, h-hhat, 'k', 'MarkerSize',3); grid on; xlim([0 64]);
xlabel('time (ms)'); ylabel('h - \^h'); title('estimation error');
exportgraphics(gcf, fullfile(figDir, 'q32_ls_estimate.png'), 'Resolution', 150);

%% ===================== Q33 (Q33.m) =====================
%% phase4_q33.m - Q33: pinv, normal equations, backslash, cross-correlation
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
S = baseline_setup();  N = S.N; M = 32000;
rng(10); x = 0.25*randn(M,1);
[d, xq] = chain(x, S);  h = S.h;
X = toeplitz(xq, [xq(1) zeros(1,N-1)]);              % M x N (about 260 MB)
mis = @(hh) 10*log10(norm(h-hh)^2/norm(h)^2);

tic; h_pinv = pinv(X)*d;                    t_pinv = toc;   % SVD: slow, be patient
tic; h_ne   = (X'*X)\(X'*d);                t_ne   = toc;   % normal equations
tic; h_bs   = X\d;                          t_bs   = toc;   % QR least squares
tic; pk = (X'*d)/M;  h_cc = pk/(sum(xq.^2)/M); t_cc = toc;  % p[k]/sigma_x^2

names = {'pinv(X)*d','normal equations','X\d','cross-correlation'};
H = [h_pinv h_ne h_bs h_cc]; T = [t_pinv t_ne t_bs t_cc];
fprintf('%-20s %14s %12s\n','method','misalign (dB)','time (s)');
for i = 1:4, fprintf('%-20s %14.2f %12.3f\n', names{i}, mis(H(:,i)), T(i)); end
fprintf('cond(X''X) = %.3f  (white noise: close to 1)\n', cond(X'*X));
fprintf('Predicted cross-correlation self-noise N/M = %.2f dB\n', 10*log10(N/M));
fprintf('max|h_pinv - h_bs| = %.1e, max|h_ne - h_bs| = %.1e\n', ...
        max(abs(h_pinv-h_bs)), max(abs(h_ne-h_bs)));

t = (0:N-1)'/S.fs*1e3;
figure; plot(t, h, 'b'); hold on; plot(t, h_cc, 'r'); grid on; xlim([0 64]);
xlabel('time (ms)'); ylabel('amplitude'); legend('h[n]','cross-correlation estimate');
title('Q33: cross-correlation estimate');
exportgraphics(gcf, fullfile(figDir, 'q33_cross_correlation.png'), 'Resolution', 150);

%% ===================== Q34 and Q37 (q34_q37.m) =====================
%% phase4_q34_q37.m
clear; rng(1);  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192000;  fs = 16000;  fp = 7200;  OSR = Fa/fs;  N = 1024;

%% True channel h: impulse through the chain (Q25), scaled to ERL = 6 dB
R   = load('room_A.txt');  tau = R(:,1);  a = R(:,2);
hc  = accumarray(round(tau*Fa)+1, a);
if exist('design_lowpass','file')
    sosAA = design_lowpass('ellip', fp, fs-fp, Fa);
else
    [n, Wp] = ellipord(fp/(Fa/2), (fs-fp)/(Fa/2), 1, 40);
    [z, p, k] = ellip(n, 1, 40, Wp);  sosAA = zp2sos(z, p, k);
end
sosRec = sosAA;
Nh = 1200;
[xc,~,~] = dac_model([1; zeros(Nh-1,1)], OSR, sosRec, Inf, 1);
mc = conv(xc, hc);  mc = mc(1:Nh*OSR);
h  = adc_model(mc, OSR, sosAA, Inf, 1);  h = h(1:N);
h  = h*10^(-6/20)/norm(h);                       % ERL = -20 log10 ||h|| = 6 dB
fprintf('ERL = %.2f dB\n', -20*log10(norm(h)));

theo = @(M, enr_dB) -enr_dB + 10*log10(N./(M-N-1));   % Q34 expression (dB)

%% ---------------- Q34a: misalignment against M/N (ENR = 30 dB) ----------------
ratios = [1.02 1.05 1.1 1.25 1.5 2 3 4 8 16 32];
mean_dB = zeros(size(ratios));  med_dB = zeros(size(ratios));
for i = 1:numel(ratios)
    M  = round(ratios(i)*N);
    tr = 12*(ratios(i) <= 4) + 4*(ratios(i) > 4);
    m  = zeros(tr,1);
    for t = 1:tr, m(t) = run_one(M, 30, h, N, []); end
    mean_dB(i) = 10*log10(mean(10.^(m/10)));     % average of the linear values
    med_dB(i)  = median(m);
    fprintf('M/N = %5.2f   mean %7.2f dB   median %7.2f dB   theory %7.2f dB\n', ...
            ratios(i), mean_dB(i), med_dB(i), theo(M,30));
end
figure; Mg = round(ratios*N);
semilogx(ratios, med_dB, 'bo-', 'LineWidth', 1.2); hold on;
semilogx(ratios, mean_dB, 'gs--');
semilogx(ratios, theo(Mg,30), 'r-', 'LineWidth', 1.4);
xlabel('M / N'); ylabel('Misalignment (dB)'); grid on; ylim([-60 40]);
legend('measured (median)','measured (mean)','theory  -ENR - 10log_{10}(M/N-1)');
title('Q34: misalignment against M/N, ENR = 30 dB');
exportgraphics(gcf, fullfile(figDir, 'q34_misalignment_mn.png'), 'Resolution', 150);

%% ---------------- Q34b: misalignment against ENR (M = 32000) ----------------
enrs = 0:10:50;  M = 32000;  mis_enr = zeros(size(enrs));
for i = 1:numel(enrs)
    m = zeros(3,1);
    for t = 1:3, m(t) = run_one(M, enrs(i), h, N, []); end
    mis_enr(i) = 10*log10(mean(10.^(m/10)));
    fprintf('ENR = %2d dB   measured %7.2f dB   theory %7.2f dB\n', enrs(i), mis_enr(i), theo(M,enrs(i)));
end
figure; plot(enrs, mis_enr, 'bo-', 'LineWidth', 1.2); hold on;
plot(enrs, theo(M,enrs), 'r--', 'LineWidth', 1.4);
xlabel('ENR (dB)'); ylabel('Misalignment (dB)'); grid on;
legend('measured','theory'); title('Q34: misalignment against ENR, M = 32000');
exportgraphics(gcf, fullfile(figDir, 'q34_misalignment_enr.png'), 'Resolution', 150);

%% ---------------- Q37: near-end voice during training ----------------
[B, fr] = audioread('ResearcherB.wav');  B = B(:,1);
if exist('to_fine_grid','file'), bf = to_fine_grid(B, Fa/fr);
else,                            bf = upsample_own(B, Fa/fr); end
bf = bf*(0.2/max(abs(bf)));                      % s_c(t), peak 0.2
M = 32000;  t0s = [122 125 130];
enr_eff = -10*log10(1 + 10^(-30/10));            % ENR_eff = Py/(Ps+Pv), Ps = Py, ENR = 30 dB
for j = 1:numel(t0s)
    i1 = round(t0s(j)*Fa)+1;  i2 = i1 + M*OSR - 1;
    s  = adc_model(bf(i1:i2), OSR, sosAA, Inf, 1);          % near-end voice at the ADC output
    m  = zeros(6,1);
    for t = 1:6, m(t) = run_one(M, 30, h, N, s); end         % s scaled to the echo power inside
    fprintf('Q37  segment at %3d s: misalignment %.2f dB   (theory %.2f dB; without speech %.2f dB)\n', ...
            t0s(j), 10*log10(mean(10.^(m/10))), theo(M,enr_eff), theo(M,30));
end

%% ===================== Q35 and Q36 (Q35_36.m) =====================
%% phase4_q35_q36.m  -  Phase 4: Q35 (Overfitting) & Q36 (Speech vs White Noise + Regularisation)
% Self-contained script (only requires ResearcherA.wav and room_A.txt in the current folder).

clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible

reqFiles = {'ResearcherA.wav', 'room_A.txt'};
for k = 1:numel(reqFiles)
    if ~exist(reqFiles{k}, 'file')
        error('Missing required file in current folder: %s', reqFiles{k});
    end
end

figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% ===================== Baseline Setup (Phases 0-3, Table 3) =====================
Fa      = 192000;
fs      = 16000;
OSR     = Fa / fs;
fp      = 7200;
fst     = fs - fp;
BD      = 14;
BA      = 14;
N       = 1024;          % 64 ms echo channel model
M_base  = 2 * fs;        % 2 s training burst (32,000 samples)
enrTgt  = 30;            % Target ENR = 30 dB at ADC output

[rec, ~] = design_lowpass('ellip', fp, fst, Fa);
[aa,  ~] = design_lowpass('ellip', fp, fst, Fa);

R  = load('room_A.txt');
hc = room_grid(R(:, 1), R(:, 2), Fa);

% Phase 2 Prep step 1: scale room_A to ERL = 6 dB (no quantisers, no near-end speech)
rng(0);
x_cal = 0.25 * randn(M_base, 1);
P_noQ = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);
d0    = sound_system(x_cal, hc, [], 0, P_noQ);
kroom = sqrt(mean(x_cal.^2) * 10^(-0.6) / max(mean(d0.^2), eps));
hc    = kroom * hc;

% Phase 2 Prep step 2: static AGC calibration with training noise (p = 0)
GD  = agc_gain(x_cal, 0);
xcq = dac_model(x_cal, OSR, rec, BD, GD);
dq0 = adc_model(fftfilt(hc, xcq), OSR, aa, Inf, 1);
GA  = agc_gain(dq0, 0);

P = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', BD, 'BA', BA, 'GD', GD, 'GA', GA);

% Phase 3 true equivalent channel h[n] (no noise, no quantisers)
h_true = sound_system([1; zeros(N - 1, 1)], hc, [], 0, P_noQ);

% Phase 3 microphone noise std sigma_v for ENR = 30 dB at ADC output (baseline training noise)
y_cal     = sound_system(x_cal, hc, [], 0, P_noQ);
g_aa      = mysosfilt(aa, [1; zeros(4095, 1)]);
noiseGain = sum(g_aa.^2);
sigma_v   = sqrt(mean(y_cal.^2) * 10^(-enrTgt / 10) / noiseGain);

% Quick sanity check on baseline ERL and ENR
rng(1);
[d_chk, x_chk] = sound_system(x_cal, hc, [], sigma_v, P);
v_chk = d_chk - y_cal;
fprintf('=== Baseline Calibration Check ===\n');
fprintf('Room scale kroom = %.5f | GD = %.4f | GA = %.4f | sigma_v = %.5f\n', kroom, GD, GA, sigma_v);
fprintf('ERL (with AGC+Q) = %.2f dB | ENR (with AGC+Q+noise) = %.2f dB\n\n', ...
    10 * log10(mean(x_chk.^2) / max(mean(d_chk.^2), realmin)), ...
    10 * log10(mean(y_cal.^2) / max(mean(v_chk.^2), realmin)));

% Helper metric lambdas
erle_dB = @(d_sig, e_sig) 10 * log10(mean(d_sig.^2) / max(mean(e_sig.^2), realmin));
mis_dB  = @(h0, he)       10 * log10(sum((h0 - he).^2) / max(sum(h0.^2), realmin));

%% ===================== Q35: Training ERLE vs New-White-Noise ERLE =====================
fprintf('=========================================================================\n');
fprintf('Q35: ERLE on Training Data vs New White Noise (M = 1.5N and M = 32N)\n');
fprintf('=========================================================================\n');

M_list   = [round(1.5 * N), 32 * N];
M_labels = {'M = 1.5N', 'M = 32N'};

% Independent test white noise sequence (32*N = 32,768 samples)
rng(2025);
x_te_raw = 0.25 * randn(32 * N, 1);
[d_te_wn, x_te_wn] = sound_system(x_te_raw, hc, [], sigma_v, P);

erle_tr_meas = zeros(1, 2);
erle_te_meas = zeros(1, 2);
erle_tr_th   = zeros(1, 2);
erle_te_th   = zeros(1, 2);
mis_q35      = zeros(1, 2);
hhat_q35     = zeros(N, 2);
enrLin       = 10^(enrTgt / 10);

fprintf('%-10s | %-7s | %-10s | %-10s | %-10s | %-10s | %-12s\n', ...
    'Case', 'M', 'ERLE_tr', 'ERLE_new', 'Gap(dB)', 'Misalign', 'Th(tr/new)');
fprintf('%s\n', repmat('-', 1, 86));

for k = 1:2
    M_cur = M_list(k);
    rng(10 * k);
    x_tr_raw = 0.25 * randn(M_cur, 1);
    [d_tr, x_tr] = sound_system(x_tr_raw, hc, [], sigma_v, P);

    hhat = ls_channel(x_tr, d_tr, N, 0);
    hhat_q35(:, k) = hhat;

    e_tr = d_tr - filter(hhat, 1, x_tr);
    e_te = d_te_wn - filter(hhat, 1, x_te_wn);

    erle_tr_meas(k) = erle_dB(d_tr, e_tr);
    erle_te_meas(k) = erle_dB(d_te_wn, e_te);
    mis_q35(k)      = mis_dB(h_true, hhat);

    % Theoretical benchmarks (white-noise LS with ENR = 30 dB)
    erle_tr_th(k) = 10 * log10((1 + enrLin) / (1 - N / M_cur));
    erle_te_th(k) = 10 * log10((1 + enrLin) / (1 + N / (M_cur - N - 1)));

    fprintf('%-10s | %7d | %7.2f dB | %7.2f dB | %7.2f dB | %7.2f dB | %5.1f / %4.1f\n', ...
        M_labels{k}, M_cur, erle_tr_meas(k), erle_te_meas(k), ...
        erle_tr_meas(k) - erle_te_meas(k), mis_q35(k), erle_tr_th(k), erle_te_th(k));
end

fig35 = figure('Name', 'Q35: Overfitting in Channel Estimation', 'Position', [80 90 1120 460]);

subplot(1, 2, 1);
bar([erle_tr_meas; erle_te_meas].', 'grouped');
hold on;
yline(enrTgt, '--k', sprintf('ENR = %d dB', enrTgt), ...
    'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'top', 'LineWidth', 1.1);
set(gca, 'XTick', [1 2], ...
    'XTickLabel', {sprintf('M = 1.5N\\newline(%d samples)', M_list(1)), ...
                   sprintf('M = 32N\\newline(%d samples)',  M_list(2))}, ...
    'TickLabelInterpreter', 'tex');
ylabel('ERLE (dB)');
title('Q35: Training ERLE vs New White-Noise ERLE');
legend('Training Data (In-Sample)', 'New White Noise (Out-of-Sample)', 'Location', 'north');
ylim([0, max(erle_tr_meas) + 10]);
grid on;

subplot(1, 2, 2);
tapIdx = 0 : N - 1;
plot(tapIdx, 1e3 * (hhat_q35(:, 1) - h_true), 'Color', [0.85 0.25 0.10], 'LineWidth', 0.9); hold on;
plot(tapIdx, 1e3 * (hhat_q35(:, 2) - h_true), 'Color', [0.05 0.35 0.75], 'LineWidth', 1.1);
xlabel('Tap Index n');
ylabel('Estimation Error  ĥ[n] - h[n]  (\times 10^{-3})');
title('Q35: Tap Estimation Error (M = 1.5N vs M = 32N)');
legend(sprintf('M = 1.5N (Misalign = %.1f dB)', mis_q35(1)), ...
       sprintf('M = 32N (Misalign = %.1f dB)',  mis_q35(2)), 'Location', 'northwest');
xlim([0, N - 1]);
grid on;

hide_axes_toolbar(fig35);
exportgraphics(fig35, fullfile(figDir, 'q35_overfitting.png'), 'Resolution', 150);

%% ===================== Q36: Speech Training & Regularisation =====================
fprintf('\n=========================================================================\n');
fprintf('Q36: 2 s Speech Training vs White Noise & Regularisation (lambda = 1e-4*lmax)\n');
fprintf('=========================================================================\n');

% Load Researcher A onto the fine grid (peak = 0.9 per Phase 0) and sample via far-end ADC
[rawA, frA] = audioread('ResearcherA.wav');
L_up = Fa / frA;
ac   = to_fine_grid(rawA(:, 1), L_up);
ac   = (0.9 / max(abs(ac) + eps)) * ac;

if numel(ac) < 75 * Fa
    error('ResearcherA.wav length (%.2f s) is shorter than 75 s.', numel(ac) / Fa);
end

GF     = agc_gain(adc_model(ac, OSR, aa, Inf, 1), 0);
xA_all = adc_model(ac, OSR, aa, BA, GF);
clear rawA ac;

% Extract excerpt A (60 s to 75 s) and pick two disjoint, highest-energy 2 s blocks
xA_ex   = xA_all(round(60 * fs) + 1 : round(75 * fs));
blkLen  = M_base;                            % 2 s = 32,000 samples
nBlks   = floor(numel(xA_ex) / blkLen);
rmsBlks = zeros(nBlks, 1);
for b = 1:nBlks
    seg_b = xA_ex((b - 1) * blkLen + 1 : b * blkLen);
    rmsBlks(b) = sqrt(mean(seg_b.^2));
end
[~, ord] = sort(rmsBlks, 'descend');
bTr = ord(1);
bTe = ord(2);

x_sp_tr_raw = xA_ex((bTr - 1) * blkLen + 1 : bTr * blkLen);
x_sp_te_raw = xA_ex((bTe - 1) * blkLen + 1 : bTe * blkLen);
tTr_s = [60 + (bTr - 1) * 2, 60 + bTr * 2];
tTe_s = [60 + (bTe - 1) * 2, 60 + bTe * 2];
fprintf('Researcher A train block: %.0f-%.0f s (RMS = %.4f)\n', tTr_s(1), tTr_s(2), rmsBlks(bTr));
fprintf('Researcher A test  block: %.0f-%.0f s (RMS = %.4f) [disjoint]\n', tTe_s(1), tTe_s(2), rmsBlks(bTe));

% Pass training speech, test speech, and 2 s white noise through sound_system
rng(101);
[d_sp_tr, x_sp_tr] = sound_system(x_sp_tr_raw, hc, [], sigma_v, P);
rng(202);
[d_sp_te, x_sp_te] = sound_system(x_sp_te_raw, hc, [], sigma_v, P);
y_sp_te_true = sound_system(x_sp_te_raw, hc, [], 0, P_noQ);
y_sp_tr_true = sound_system(x_sp_tr_raw, hc, [], 0, P_noQ);

fprintf('Effective speech ENR: train = %.2f dB | test = %.2f dB\n', ...
    10 * log10(mean(y_sp_tr_true.^2) / max(mean((d_sp_tr - y_sp_tr_true).^2), realmin)), ...
    10 * log10(mean(y_sp_te_true.^2) / max(mean((d_sp_te - y_sp_te_true).^2), realmin)));

% 2 s white noise reference (same M = 32,000)
rng(303);
x_wn_raw = 0.25 * randn(M_base, 1);
[d_wn_tr, x_wn_tr] = sound_system(x_wn_raw, hc, [], sigma_v, P);

% Build Toeplitz matrices X and Gram matrices X^T X
X_wn   = toeplitz(x_wn_tr, [x_wn_tr(1), zeros(1, N - 1)]);
XtX_wn = X_wn.' * X_wn;
XtX_wn = 0.5 * (XtX_wn + XtX_wn.');
cond_wn = cond(XtX_wn);
eigs_wn = sort(max(real(eig(XtX_wn)), 0), 'descend');
clear X_wn;

X_sp   = toeplitz(x_sp_tr, [x_sp_tr(1), zeros(1, N - 1)]);
XtX_sp = X_sp.' * X_sp;
XtX_sp = 0.5 * (XtX_sp + XtX_sp.');
Xtd_sp = X_sp.' * d_sp_tr;
cond_sp = cond(XtX_sp);
eigs_sp = sort(max(real(eig(XtX_sp)), 0), 'descend');
lmax_sp = eigs_sp(1);
lam_reg = 1e-4 * lmax_sp;
cond_sp_reg = cond(XtX_sp + lam_reg * eye(N));
clear X_sp;

% Channel estimates
hhat_wn     = ls_channel(x_wn_tr, d_wn_tr, N, 0);
hhat_sp_0   = ls_channel(x_sp_tr, d_sp_tr, N, 0);
hhat_sp_reg = ls_channel(x_sp_tr, d_sp_tr, N, lam_reg);

% Metrics across all three estimators
namesQ36 = {'White Noise (lam=0)', 'Speech (lam=0)', 'Speech (lam=1e-4*lmax)'};
hhats    = {hhat_wn, hhat_sp_0, hhat_sp_reg};
conds    = [cond_wn, cond_sp, cond_sp_reg];

fprintf('\n%-24s | %-12s | %-10s | %-14s | %-14s | %-10s\n', ...
    'Training Case', 'cond(X''X)', 'Misalign', 'ERLE(new sp.)', 'ERLE(new wn)', 'A_echo(sp)');
fprintf('%s\n', repmat('-', 1, 98));

mis_q36     = zeros(1, 3);
erle_sp_q36 = zeros(1, 3);
erle_wn_q36 = zeros(1, 3);
aecho_q36   = zeros(1, 3);

for k = 1:3
    hh = hhats{k};
    e_sp = d_sp_te - filter(hh, 1, x_sp_te);
    e_wn = d_te_wn - filter(hh, 1, x_te_wn);
    yhat_sp = filter(hh, 1, x_sp_te);

    mis_q36(k)     = mis_dB(h_true, hh);
    erle_sp_q36(k) = erle_dB(d_sp_te, e_sp);
    erle_wn_q36(k) = erle_dB(d_te_wn, e_wn);
    aecho_q36(k)   = erle_dB(y_sp_te_true, y_sp_te_true - yhat_sp);

    fprintf('%-24s | %12.3e | %7.2f dB | %11.2f dB | %11.2f dB | %7.2f dB\n', ...
        namesQ36{k}, conds(k), mis_q36(k), erle_sp_q36(k), erle_wn_q36(k), aecho_q36(k));
end
fprintf('lambda = 1e-4 * %.4e = %.4e\n', lmax_sp, lam_reg);

% Diagnostic lambda sweep (Command Window only, for bias-variance discussion)
fprintf('\n--- Diagnostic: Speech Regularisation Sweep (lambda / lmax) ---\n');
fprintf('%-12s | %-10s | %-14s | %-14s\n', 'lam / lmax', '-Misalign', 'ERLE(new sp.)', 'ERLE(new wn)');
fprintf('%s\n', repmat('-', 1, 58));
sweepFracs = [0, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2];
for s = 1:numel(sweepFracs)
    lam_s = sweepFracs(s) * lmax_sp;
    if lam_s == 0
        hh_s = hhat_sp_0;
    else
        hh_s = (XtX_sp + lam_s * eye(N)) \ Xtd_sp;
    end
    fprintf('%-12.1e | %7.2f dB | %11.2f dB | %11.2f dB\n', ...
        sweepFracs(s), ...
        -mis_dB(h_true, hh_s), ...
        erle_dB(d_sp_te, d_sp_te - filter(hh_s, 1, x_sp_te)), ...
        erle_dB(d_te_wn, d_te_wn - filter(hh_s, 1, x_te_wn)));
end

% Frequency responses for Q36 visualization
Nfft = 4096;
[H_true_f, fHz] = freqz(h_true,      1, Nfft, fs);
[H_sp0_f,  ~]   = freqz(hhat_sp_0,   1, Nfft, fs);
[H_spR_f,  ~]   = freqz(hhat_sp_reg, 1, Nfft, fs);

fprintf('\nMax |H(f)| (dB): True = %.1f | Speech (lam=0) = %.1f | Speech (reg) = %.1f\n', ...
    20 * log10(max(abs(H_true_f))), ...
    20 * log10(max(abs(H_sp0_f))), ...
    20 * log10(max(abs(H_spR_f))));

[P_sp, fP] = pwelch(x_sp_tr, hann(1024), 512, 2048, fs, 'onesided');
[P_wn, ~]  = pwelch(x_wn_tr, hann(1024), 512, 2048, fs, 'onesided');

fig36 = figure('Name', 'Q36: Speech Training & Regularisation', 'Position', [60 50 1160 720]);

subplot(2, 2, 1);
plot(fHz / 1e3, 20 * log10(max(abs(H_true_f), 1e-6)), 'k', 'LineWidth', 1.4); hold on;
plot(fHz / 1e3, 20 * log10(max(abs(H_sp0_f),  1e-6)), 'Color', [0.85 0.15 0.15], 'LineWidth', 1.0);
plot(fHz / 1e3, 20 * log10(max(abs(H_spR_f),  1e-6)), 'Color', [0.05 0.45 0.78], 'LineWidth', 1.2);
xlabel('Frequency (kHz)'); ylabel('|H(f)| (dB)');
title('Q36(a): True vs Speech-Estimated Channel Response');
legend('True H(f)', 'Speech (\lambda = 0)', 'Speech (\lambda = 10^{-4}\lambda_{max})', 'Location', 'best');
xlim([0, fs / 2e3]); ylim([-45, 35]); grid on;

subplot(2, 2, 2);
plot(fP / 1e3, 10 * log10(max(P_wn, 1e-18)), 'b', 'LineWidth', 1.2); hold on;
plot(fP / 1e3, 10 * log10(max(P_sp, 1e-18)), 'r', 'LineWidth', 1.2);
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('Q36(b): Training Signal PSD (White Noise vs 2 s Speech)');
legend('White Noise (flat)', 'Researcher A Speech (2 s)', 'Location', 'best');
xlim([0, fs / 2e3]); grid on;

subplot(2, 2, 3);
plot(1:N, 10 * log10(max(eigs_wn / eigs_wn(1), 1e-16)), 'b', 'LineWidth', 1.5); hold on;
plot(1:N, 10 * log10(max(eigs_sp / eigs_sp(1), 1e-16)), 'r', 'LineWidth', 1.5);
yline(-40, '--', '\lambda = 10^{-4}\lambda_{max} (-40 dB)', ...
    'Color', [0.05 0.55 0.25], 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'left');
xlabel('Eigenvalue Index i (sorted)'); ylabel('\lambda_i / \lambda_{max} (dB)');
title('Q36(c): Eigenvalue Spectrum of X^TX');
legend(sprintf('White Noise (cond = %.1f)', cond_wn), ...
       sprintf('Speech (cond = %.1e)', cond_sp), 'Location', 'southwest');
xlim([1, N]); ylim([-110, 5]); grid on;

subplot(2, 2, 4);
bar([-mis_q36; erle_sp_q36; erle_wn_q36].', 'grouped');
set(gca, 'XTick', [1 2 3], ...
    'XTickLabel', {'White (\lambda=0)', 'Speech (\lambda=0)', 'Speech (reg)'}, ...
    'TickLabelInterpreter', 'tex');
ylabel('dB  (higher = better)');
title('Q36(d): -Misalignment vs ERLE');
legend('-Misalignment (-M)', 'ERLE (new speech)', 'ERLE (new white noise)', 'Location', 'best');
grid on;

hide_axes_toolbar(fig36);
exportgraphics(fig36, fullfile(figDir, 'q36_speech_regularisation.png'), 'Resolution', 150);

fprintf('\nSaved figures in: %s\n', figDir);

%% ===================== Local Helper Functions =====================
% Duplicate helper functions from the original files are included once.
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

function [d, xq] = chain(x, S)
    [xc,~,xq] = dac_model(x, S.OSR, S.rec, S.BD, S.GD);
    mc = fftfilt(S.hc, xc) + S.sigv*randn(size(xc));
    d  = adc_model(mc, S.OSR, S.aa, S.BA, S.GA);
end

function m = run_one(M, enr_dB, h, N, s)
    x  = 0.25*randn(M,1);                         % white training noise, r.m.s. 0.25
    y  = filter(h, 1, x);   Py = mean(y.^2);      % echo (equivalent FIR channel, Q24-Q26)
    v  = sqrt(Py/10^(enr_dB/10))*randn(M,1);      % noise with the requested ENR
    d  = y + v;
    if ~isempty(s), d = d + s*sqrt(Py/mean(s.^2)); end   % near-end voice as strong as the echo
    hh = ls_channel(x, d, N, 0);
    m  = 10*log10(sum((h-hh).^2)/sum(h.^2));
end

% sound_system: Q38 version (simplest duplicate)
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

function y = mysosfilt(sos, x)
    y = x;
    if isempty(sos), return; end
    for r = 1:size(sos, 1)
        y = filter(sos(r, 1:3), sos(r, 4:6), y);
    end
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

function hide_axes_toolbar(fig)
    axs = findall(fig, 'Type', 'axes');
    for i = 1:numel(axs)
        if isprop(axs(i), 'Toolbar') && ~isempty(axs(i).Toolbar)
            axs(i).Toolbar.Visible = 'off';
        end
    end
end
