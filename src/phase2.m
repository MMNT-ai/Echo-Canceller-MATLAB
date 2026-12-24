clear; close all; clc;

figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

reqFiles = {'ResearcherA.wav', 'ResearcherB.wav', 'room_A.txt'}; % helpers are local functions at the end of this file
for k = 1:numel(reqFiles)
    if ~exist(reqFiles{k}, 'file')
        error('Missing required file in current folder: %s', reqFiles{k});
    end
end

Fa = 192000;
fs_base = 16000;

%% ===================== Q17: Load room_A.txt & Direct Path =====================
R = load('room_A.txt');
tau = R(:, 1);
a   = R(:, 2);

hc = room_grid(tau, a, Fa);

t0_s       = tau(1);
t0_ms      = t0_s * 1e3;
t0_samp_16 = t0_s * fs_base;
t0_grid_Fa = t0_s * Fa;

fprintf('=== Q17: Baseline Room (room_A.txt) ===\n');
fprintf('Total number of paths: %d\n', numel(tau));
fprintf('Direct-path delay: %.4f ms | %.4f samples (at fs = 16 kHz) | %.2f grid points (at Fa = 192 kHz)\n\n', ...
    t0_ms, t0_samp_16, t0_grid_Fa);

figure('Name', 'Q17: room_A Paths vs Delay', 'Position', [100 100 950 420]);
stem(tau * 1e3, a, 'filled', 'MarkerSize', 4, 'LineWidth', 1.1);
xlabel('Delay (ms)');
ylabel('Path Gain a_i');
title('Q17: Baseline Room (room\_A.txt) Acoustic Paths');
grid on;
exportgraphics(gcf, fullfile(figDir, 'q17_roomA_paths.png'), 'Resolution', 150);

%% ===================== Q18: Convolution & Two-Path Rooms =====================
[rawB, fr] = audioread('ResearcherB.wav');
B_mono = double(rawB(:, 1));
Lup = Fa / fr;

sc_full = to_fine_grid(B_mono, Lup);
sc_full = (0.2 / max(abs(sc_full))) * sc_full;

i1 = round(122 * Fa) + 1;
i2 = round(137 * Fa);
sc_exc = sc_full(i1:i2);

y_roomA = conv(sc_exc, hc);

delays_ms = [1, 30, 300];
y_two_path = cell(numel(delays_ms), 1);
H_two_path = cell(numel(delays_ms), 1);

f_axis = linspace(0, 4000, 4096);
[H_roomA, ~] = freqz(hc, 1, f_axis, Fa);

figure('Name', 'Q18: Magnitude Responses (0-4 kHz)', 'Position', [120 80 1050 520]);
subplot(2, 2, 1);
plot(f_axis/1e3, 20*log10(abs(H_roomA) + eps), 'b', 'LineWidth', 1.1);
xlabel('Frequency (kHz)'); ylabel('|H_c(f)| (dB)');
title('room\_A Magnitude Response'); grid on;

for k = 1:numel(delays_ms)
    tau_2p = [t0_s; t0_s + delays_ms(k)*1e-3];
    a_2p   = [1; 0.7];
    hc_2p  = room_grid(tau_2p, a_2p, Fa);

    y_two_path{k} = conv(sc_exc, hc_2p);
    [H2, ~] = freqz(hc_2p, 1, f_axis, Fa);
    H_two_path{k} = H2;

    subplot(2, 2, k + 1);
    plot(f_axis/1e3, 20*log10(abs(H2) + eps), 'r', 'LineWidth', 1.1);
    xlabel('Frequency (kHz)'); ylabel('|H_{2p}(f)| (dB)');
    title(sprintf('Two-Path [1, 0.7], \\Delta\\tau = %g ms', delays_ms(k)));
    grid on;
end
exportgraphics(gcf, fullfile(figDir, 'q18_frequency_responses.png'), 'Resolution', 150);

fprintf('=== Q18: Convolution Summary ===\n');
fprintf('Excerpt length: %d samples (%.2f s)\n', numel(sc_exc), numel(sc_exc)/Fa);
fprintf('y_roomA length: %d samples\n', numel(y_roomA));
for k = 1:numel(delays_ms)
    fprintf('Two-path +%g ms output length: %d samples\n', delays_ms(k), numel(y_two_path{k}));
end


%% ===================== Q19: Frequency Response of the Room =====================
fprintf('\n=== Q19: Frequency Response of the Room ===\n');
fs = 16000;  fp = 7200;
tau = R(:,1)';  a = R(:,2)';

f     = (0:1:fs/2)';
Hform = exp(-2j*pi*f*tau) * a.';

Hfft  = fft(hc, Fa);
Hgrid = Hfft(1:fs/2+1);

err = max(abs(Hform - Hgrid));
fprintf('Max |formula - grid| up to fs/2 = %.4f  (%.2f %% of max |Hc|)\n', err, 100*err/max(abs(Hform)));

figure;
plot(f, 20*log10(abs(Hform)), 'b'); hold on;
plot(f, 20*log10(abs(Hgrid)), 'r--');
xlabel('Frequency (Hz)'); ylabel('|H_c(f)| (dB)'); grid on; xlim([0 fs/2]);
legend('formula (exact delays)','FFT of h_c on the fine grid');
title('Q19: baseline room, frequency response');
exportgraphics(gcf, fullfile(figDir, 'q19_baseline_room_response.png'), 'Resolution', 150);

ff = (0:0.5:fp)';
Hf = exp(-2j*pi*ff*tau) * a.';
[pk, i] = max(abs(Hf));
fprintf('Highest peak below fp = %.0f Hz: |Hc| = %.3f (%.2f dB)\n', ff(i), pk, 20*log10(pk));
fprintf('|Hc(0)| = |sum a_i| = %.3f\n', abs(sum(a)));
plot(ff(i), 20*log10(pk), 'ko', 'MarkerFaceColor','y');

tau2 = [0 1e-3];  a2 = [1 0.7];
f2 = (0:1:4000)';
H2 = exp(-2j*pi*f2*tau2) * a2.';
hc2 = zeros(193,1);  hc2(1) = 1;  hc2(193) = 0.7;
H2g = fft(hc2, Fa);  H2g = H2g(1:4001);

A2 = abs(H2);
im = find(A2(2:end-1) < A2(1:end-2) & A2(2:end-1) < A2(3:end)) + 1;
fprintf('\nNotches (formula):  f = %s Hz\n', mat2str(f2(im)'));
fprintf('|Hc| at notches   : %s   (predicted 1-0.7 = 0.3)\n', mat2str(round(A2(im)',4)));
fprintf('Predicted notches : (2k+1)/(2*tau) = 500, 1500, 2500, 3500 Hz\n');
fprintf('Max |Hc| = %.3f (predicted 1.7);  min |Hc| = %.3f (never 0)\n', max(A2), min(A2));
fprintf('Grid check: max |formula - grid| = %.2g\n', max(abs(H2 - H2g)));

figure;
plot(f2, A2, 'b'); hold on; plot(f2, abs(H2g), 'r--');
plot(500:1000:3500, 0.3*ones(1,4), 'ko', 'MarkerFaceColor','y');
yline(0.3,':k'); yline(1.7,':k');
xlabel('Frequency (Hz)'); ylabel('|H_c(f)|'); grid on;
legend('formula','grid FFT','predicted notches (0.3)');
title('Q19: two-path room (gains 1, 0.7, spacing 1 ms): comb filter');
exportgraphics(gcf, fullfile(figDir, 'q19_two_path_comb.png'), 'Resolution', 150);

%% ===================== Q20: 1 kHz Cosine Through the Room =====================
fprintf('\n=== Q20: 1 kHz Cosine Through the Room ===\n');
f0 = 1000;

T = 0.3;  n = round(T*Fa);
t = (0:n-1)'/Fa;
x = cos(2*pi*f0*t);
y = conv(x, hc);  y = y(1:n);

seg = (round(0.2*Fa)+1) : n;
Y   = 2*mean(y(seg) .* exp(-2j*pi*f0*t(seg)));
Amp = abs(Y);   Ph = angle(Y);
res = max(abs(y(seg) - Amp*cos(2*pi*f0*t(seg) + Ph)));

Hex = sum(a .* exp(-2j*pi*f0*tau));
Hgr = sum(a .* exp(-2j*pi*f0*round(tau*Fa)/Fa));

fprintf('                 |H| or amplitude   phase (rad)   phase (deg)\n');
fprintf('measured        %12.5f      %10.4f   %10.2f\n', Amp, Ph, rad2deg(Ph));
fprintf('Hc(f0) grid     %12.5f      %10.4f   %10.2f\n', abs(Hgr), angle(Hgr), rad2deg(angle(Hgr)));
fprintf('Hc(f0) exact    %12.5f      %10.4f   %10.2f\n', abs(Hex), angle(Hex), rad2deg(angle(Hex)));
fprintf('Residual of the sinusoidal fit (steady state): %.2e\n', res);

figure;
plot(t*1e3, x, 'Color', [0.75 0.75 0.75]); hold on;
plot(t*1e3, y, 'b');
xline(max(tau)*1e3, '--k', 'last path arrives');
xlabel('Time (ms)'); ylabel('Amplitude'); grid on; xlim([0 200]);
legend('input cos(2\pi \cdot 1000 t)', 'room output');
title('Q20: 1 kHz cosine through the room');
exportgraphics(gcf, fullfile(figDir, 'q20_cosine_room.png'), 'Resolution', 150);

k  = (round(0.25*Fa)+1) : (round(0.25*Fa)+round(0.005*Fa));
figure;
plot((t(k)-0.25)*1e3, x(k), 'Color', [0.6 0.6 0.6]); hold on;
plot((t(k)-0.25)*1e3, y(k), 'b', 'LineWidth', 1.3);
plot((t(k)-0.25)*1e3, abs(Hex)*cos(2*pi*f0*t(k)+angle(Hex)), 'r--');
xlabel('Time since 250 ms (ms)'); ylabel('Amplitude'); grid on;
legend('input', 'room output', '|H_c(f_0)| cos(2\pi f_0 t + \angle H_c(f_0))');
title('Q20: steady state (5 ms)');
exportgraphics(gcf, fullfile(figDir, 'q20_steady_state.png'), 'Resolution', 150);

%% ===================== Q21: 500 Hz Square Wave Through Two-Path Room =====================
fprintf('\n=== Q21: 500 Hz Square Wave Through Two-Path Room ===\n');
f0 = 500;
tau2 = 1e-3;  a2 = [1 0.7];

hc = zeros(193,1);  hc(1) = 1;  hc(193) = 0.7;

n   = round(0.2*Fa);
idx = (0:n-1)';
t   = idx/Fa;
x   = ones(n,1);  x(mod(idx,384) >= 192) = -1;
y   = conv(x, hc);  y = y(1:n);

seg = (round(0.1*Fa)+1) : n;

k  = [1 3 5 7 9];   fk = k*f0;
Xin = zeros(1,5);  Yout = zeros(1,5);  Hk = zeros(1,5);  dPh = zeros(1,5);
for i = 1:5
    X = 2*mean(x(seg) .* exp(-2j*pi*fk(i)*t(seg)));
    Y = 2*mean(y(seg) .* exp(-2j*pi*fk(i)*t(seg)));
    Xin(i)  = abs(X);   Yout(i) = abs(Y);
    Hk(i)   = abs(a2(1) + a2(2)*exp(-2j*pi*fk(i)*tau2));
    dPh(i)  = rad2deg(angle(Y/X));
end
pred_in  = 4./(pi*k);
pred_out = Hk .* pred_in;

fprintf('  k   f (Hz)   in pred   in meas   |Hc|    out pred  out meas  phase change (deg)\n');
for i = 1:5
    fprintf('  %d  %6d   %7.4f   %7.4f   %5.3f   %7.4f   %7.4f   %8.3f\n', ...
        k(i), fk(i), pred_in(i), Xin(i), Hk(i), pred_out(i), Yout(i), dPh(i));
end
fprintf('max |y - 0.3 x| in steady state = %.2e\n', max(abs(y(seg) - 0.3*x(seg))));

kk = (round(0.1*Fa)+1) : (round(0.1*Fa)+round(0.006*Fa));
figure;
plot((t(kk)-0.1)*1e3, x(kk), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2); hold on;
plot((t(kk)-0.1)*1e3, y(kk), 'b', 'LineWidth', 1.5);
plot((t(kk)-0.1)*1e3, 0.3*x(kk), 'r--');
xlabel('Time since 100 ms (ms)'); ylabel('Amplitude'); grid on; ylim([-1.3 1.3]);
legend('input square wave', 'room output', '0.3 \times input');
title('Q21: 500 Hz square wave through the two-path room');
exportgraphics(gcf, fullfile(figDir, 'q21_square_wave.png'), 'Resolution', 150);

figure;
bar(k, [Xin; Yout]', 'grouped');
xlabel('Harmonic number k (frequency = 500 k Hz)'); ylabel('Amplitude'); grid on;
legend('input','output'); title('Q21: amplitudes of the first five odd harmonics');
exportgraphics(gcf, fullfile(figDir, 'q21_harmonics.png'), 'Resolution', 150);

%% ===================== Prep for Q22 & Q23: Room Scaling & AGC Calibration =====================
fprintf('\n=== Prep for Q22 & Q23 ===\n');
OSR = Fa/fs; fst = fs - fp;
BD = 14; BA = 14; D = 1600;

[rec, ~] = design_lowpass('ellip', fp, fst, Fa);
[aa,  ~] = design_lowpass('ellip', fp, fst, Fa);

[rawA, frA] = audioread('ResearcherA.wav');
ac = to_fine_grid(rawA(:, 1), Fa / frA);
ac = (0.9 / max(abs(ac) + eps)) * ac;
sc = sc_full;

if numel(ac) < 75*Fa
    error('ResearcherA.wav fine-grid length (%.2f s) is shorter than 75 s.', numel(ac)/Fa);
end
if numel(sc) < 137*Fa
    error('ResearcherB.wav fine-grid length (%.2f s) is shorter than 137 s.', numel(sc)/Fa);
end

hc = room_grid(R(:,1), R(:,2), Fa);

rng(0);
x = 0.25 * randn(2*fs, 1);
xc0 = dac_model(x, OSR, rec, Inf, 1);
mc0 = fftfilt(hc, xc0);
d0  = adc_model(mc0, OSR, aa, Inf, 1);
Px  = mean(x.^2); Pd0 = mean(d0.^2);
kroom = sqrt(Px * 10^(-0.6) / max(Pd0, eps));
hc = kroom * hc;
fprintf('Room scaling factor = %.5f\n', kroom);

GD = agc_gain(x, 0);
[xcq, ~, ~] = dac_model(x, OSR, rec, BD, GD);
mcq = fftfilt(hc, xcq);
dq0 = adc_model(mcq, OSR, aa, Inf, 1);
GA = agc_gain(dq0, 0);
fprintf('GD = %.4f, GA = %.4f\n', GD, GA);

dchk = adc_model(mcq, OSR, aa, BA, GA);
fprintf('ERL with AGC + quantisers = %.2f dB (should be ~6)\n', ...
        10*log10(mean(x.^2) / max(mean(dchk.^2), eps)));

P = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', BD, 'BA', BA, 'GD', GD, 'GA', GA);

%% ===================== Q22: Talker Echo =====================
fprintf('\n=== Q22: Talker Echo ===\n');
GF   = agc_gain(adc_model(ac, OSR, aa, Inf, 1), 0);
acEx = ac(60*Fa+1 : 75*Fa);
xA   = adc_model(acEx, OSR, aa, BA, GF);
dA   = near_chain(xA, zeros(numel(xA)*OSR, 1), hc, P);
ERL22 = 10*log10(mean(xA.^2) / max(mean(dA.^2), eps));
fprintf('Q22: ERL = %.2f dB\n', ERL22);

Tms = [20 100 300];
cases = {}; names = {};
for T = Tms
    Tn = round(T * 1e-3 * fs);
    cases{end+1} = xA + [zeros(Tn, 1); dA(1:end-Tn)];
    names{end+1} = sprintf('T = %d ms (unattenuated)', T);
end
Tn = round(0.3 * fs);
for att = [10 20 30 40]
    cases{end+1} = xA + 10^(-att/20) * [zeros(Tn, 1); dA(1:end-Tn)];
    names{end+1} = sprintf('T = 300 ms, att = %d dB', att);
end
Tn = round(0.1 * fs);
for att = [10 20 30 40]
    cases{end+1} = xA + 10^(-att/20) * [zeros(Tn, 1); dA(1:end-Tn)];
    names{end+1} = sprintf('T = 100 ms, att = %d dB', att);
end

maxPeak = max(cellfun(@(z) max(abs(z)), cases));
scale = 0.5 / max(maxPeak, eps);

fprintf('\n--- Q22 Echo-to-Talker Ratios ---\n');
fprintf('%-26s | %s\n', 'Case', 'Echo/Talker (dB)');
fprintf('%s\n', repmat('-', 1, 45));
for i = 1:numel(cases)
    echo_only = cases{i} - xA;
    ratio_dB  = 10 * log10(mean(echo_only.^2) / max(mean(xA.^2), eps));
    fprintf('%-26s | %6.2f dB\n', names{i}, ratio_dB);
end
fprintf('\n');

playEcho = false;
if playEcho
    clipDur = numel(xA) / fs + 1;
    for i = 1:numel(cases)
        fprintf('Playing Q22 [%d/%d]: %s...\n', i, numel(cases), names{i});
        sound(scale * cases{i}, fs);
        pause(clipDur);
    end
end

%% ===================== Q23: Howling =====================
fprintf('=== Q23: Howling ===\n');
sigv = 0.0152; nSec = 10; nBlk = nSec * fs / D;
scEx = sc(122*Fa+1 : 137*Fa);
sfine = zeros(nSec*Fa, 1); sfine(1:2*Fa) = scEx(1:2*Fa);
rng(1); extra = sfine + sigv * randn(nSec*Fa, 1);

ximp = zeros(2048, 1); ximp(1) = 1;
Pn = P; Pn.BD = Inf; Pn.BA = Inf; Pn.GD = 1; Pn.GA = 1;
h  = near_chain(ximp, zeros(numel(ximp)*OSR, 1), hc, Pn);
Nf = 2^16; Hm = abs(fft(h, Nf)); f = (0:Nf-1)' * fs / Nf;
msk = f <= fp;
[Hpk, ipk] = max(Hm(msk));
f_sub = f(msk);
fpk = f_sub(ipk);
gpred_dB = -20 * log10(max(Hpk, eps));
fprintf('Q23: highest peak of |H| = %.2f dB at %.1f Hz -> predicted gcrit = %.2f dB\n', ...
        20*log10(max(Hpk, eps)), fpk, gpred_dB);

grows = @(gdB) loop_grows(10^(gdB/20), hc, P, extra, D, nBlk);
lo = gpred_dB - 15; hi = gpred_dB + 15;
if grows(lo), lo = lo - 15; end
if ~grows(hi), hi = hi + 15; end
assert(~grows(lo) && grows(hi), 'Widen the bracket');
while hi - lo > 0.25
    mid = (lo + hi) / 2;
    if grows(mid), hi = mid; else, lo = mid; end
end
gcrit_dB = (lo + hi) / 2; gcrit = 10^(gcrit_dB / 20);
fprintf('Q23: gcrit = %.2f dB (%.4f linear)\n', gcrit_dB, gcrit);

offs = [-6 -1 1 3]; t = (0:nBlk-1)' * D / fs + D / fs / 2;
figure; hold on; grid on;
dAll = cell(1, 4);
for i = 1:4
    g = gcrit * 10^(offs(i) / 20);
    [d, ~] = loop_sim(g, hc, P, extra, D, nBlk);
    dAll{i} = d;
    lev = 10*log10(mean(reshape(d.^2, D, nBlk), 1)' + eps);
    plot(t, lev, 'LineWidth', 1.2);
end
xlabel('time (s)'); ylabel('level of d[n] (dB, 100 ms frames)');
legend(arrayfun(@(o) sprintf('g_{crit}%+d dB', o), offs, 'uni', 0), 'Location', 'best');
title('Q23: level of d[n]');
exportgraphics(gcf, fullfile(figDir, 'q23_howling_level.png'), 'Resolution', 150);

playHowl = true;
if playHowl
    for i = 1:4
        fprintf('Playing Q23 run: g_crit %+d dB...\n', offs(i));
        y_h = 0.3 * dAll{i} / max(abs(dAll{i}) + eps);
        sound(y_h, fs);
        pause(nSec + 0.5);
    end
end

[d, clipped] = loop_sim(gcrit * 10^(3/20), hc, P, extra, D, nBlk);
lev = 10*log10(mean(reshape(d.^2, D, nBlk), 1)' + eps);
iclip = find(clipped, 1); if isempty(iclip), iclip = nBlk; end

idx = find(t >= 1.2 & lev > -25 & lev < -11);
if numel(idx) < 2
    idx = find(lev < max(lev) - 2, 5, 'last');
end
idx = idx(idx <= max(2, iclip));
if numel(idx) < 2
    idx = 1:min(nBlk, max(2, iclip));
end

p = polyfit(t(idx), lev(idx), 1);
fprintf('Q23: growth rate = %.1f dB/s (theory %.1f dB/s for +3 dB)\n', p(1), 3/(D/fs));

seg = d(24*D + 1 : 40*D);
Ns = 2^16;
win = hann(numel(seg));
Sp = abs(fft(seg .* win, Ns));
[~, im] = max(Sp(1 : Ns/2));
fhowl = (im - 1) * fs / Ns;
fprintf('Q23: howling frequency = %.1f Hz (peak of |H|: %.1f Hz)\n', fhowl, fpk);

%% ===================== Local Helper Functions =====================
function hc = room_grid(tau, a, Fa)
    idx = round(tau(:) * Fa) + 1;
    hc = accumarray(idx, a(:));
end

function d = near_chain(x, extra, hc, P)
    [xc, ~, ~] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    mc = fftfilt(hc, xc) + extra;
    d  = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
end

function [d, clipped] = loop_sim(g, hc, P, extra, D, nBlk)
    OSR = P.OSR; d = zeros(D*nBlk, 1); clipped = false(nBlk, 1);
    xprev = zeros(D, 1); dprev = zeros(D, 1);
    for k = 1:nBlk
        xcur = g * dprev;
        clipped(k) = any(abs(xcur) >= 1);
        xcur = max(min(xcur, 1), -1);
        ex = [zeros(D*OSR, 1); extra((k-1)*D*OSR+1 : k*D*OSR)];
        out = near_chain([xprev; xcur], ex, hc, P);
        dk = out(D+1 : 2*D);
        d((k-1)*D+1 : k*D) = dk;
        xprev = xcur; dprev = dk;
    end
end

function tf = loop_grows(g, hc, P, extra, D, nBlk)
    d = loop_sim(g, hc, P, extra, D, nBlk);
    lev = 10*log10(mean(reshape(d.^2, D, nBlk), 1)' + eps);
    endLev = mean(lev(end-9:end)); midLev = mean(lev(31:40));
    tf = (endLev - midLev > 3) || (endLev > -20);
end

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

function play_fine_at_fr(x_fine, Fa_rate, fr_play)
    step = Fa_rate / fr_play;
    if abs(step - round(step)) < 1e-9
        y = x_fine(1 : round(step) : end);
    else
        error('Fa/fr must be an integer for direct decimation.');
    end
    pk = max(abs(y));
    if pk > 1
        y = y / pk;
    end
    sound(0.5 * y, fr_play);
end

%% ===================== Local Helper Functions =====================
% Copied as-is from adc_model.m, agc_gain.m, dac_model.m,
% design_lowpass.m and mysosfilt.m so this file is self-contained.

function d = adc_model(mc, OSR, aa, B, G)
% mc: fine-grid signal (column). d: samples at fs.
    mc = mc(:);
    y  = mysosfilt(aa, mc);                % anti-aliasing filter
    d  = y(1:OSR:end);                     % sampler: points 1, OSR+1, 2*OSR+1, ...
    if ~isinf(B)
        q = 2/2^B;
        d = round(G*d/q)*q;                % round
        d = min(max(d, -1), 1-q);          % clip
        d = d/G;                           % gainless
    end
end

function G = agc_gain(w, p)
% Static AGC gain: G = 1/a, a = ceil((1-p)K)-th smallest value of |w|
    w = abs(w(:));
    K = length(w);
    k = ceil((1-p)*K - 1e-9);          % small tolerance against rounding error
    k = min(max(k,1),K);
    s = sort(w);
    G = 1/s(k);
end

function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
% x: samples at fs (column). xc: output on the fine grid.
    x = x(:);
    if isinf(B)
        xq = x;
    else
        q  = 2/2^B;
        xq = round(G*x/q)*q;               % round to nearest multiple of q
        xq = min(max(xq, -1), 1-q);        % clip to [-1, 1-q]
        xq = xq/G;                         % gainless
    end
    xs = repelem(xq, OSR);                 % zero-order hold (staircase)
    xc = mysosfilt(rec, xs);               % reconstruction filter, from rest
end

function [sos, n] = design_lowpass(type, fp, fst, Fa)
% DESIGN_LOWPASS Minimum-order Butterworth or elliptic low-pass filter in SOS form.
%   [sos, n] = design_lowpass(type, fp, fst, Fa) designs the minimum-order
%   IIR low-pass filter on the fine grid Fa satisfying:
%     - passband ripple <= 1 dB for f <= fp
%     - stopband attenuation >= 40 dB for f >= fst
%   All filters are designed in zero-pole-gain form and converted directly
%   via zp2sos (never forming direct-form [b, a] polynomials).

    Rp = 1;  % Maximum passband attenuation (dB)
    Rs = 40; % Minimum stopband attenuation (dB)

    Wp = fp / (Fa / 2);
    Ws = fst / (Fa / 2);

    switch lower(type)
        case 'butter'
            [n, Wn] = buttord(Wp, Ws, Rp, Rs);
            [z, p, k] = butter(n, Wn);
        case 'ellip'
            [n, ~] = ellipord(Wp, Ws, Rp, Rs);
            [z, p, k] = ellip(n, Rp, Rs, Wp);
        otherwise
            error('Unsupported filter type "%s". Use ''butter'' or ''ellip''.', type);
    end

    sos = zp2sos(z, p, k);
end

function y = mysosfilt(sos, x)
% Cascade of second-order sections; each row = [b0 b1 b2 1 a1 a2]
    y = x;
    if isempty(sos), return; end
    for r = 1:size(sos,1)
        y = filter(sos(r,1:3), sos(r,4:6), y);
    end
end
