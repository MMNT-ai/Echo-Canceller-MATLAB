clear; close all; clc;

figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% ===================== Q1: Read Files =====================
files = {'ResearcherA.wav','ResearcherB.wav'};
sig = cell(1,2);
for i = 1:2
    info = audioinfo(files{i});
    [y, fr] = audioread(files{i});
    fprintf('%s: fr = %d Hz | samples = %d | channels = %d | duration = %.3f s\n', ...
        files{i}, fr, size(y,1), size(y,2), size(y,1)/fr);
    if size(y,2) > 1
        q = 2/2^info.BitsPerSample;
        md = max(abs(y(:,1) - y(:,2)));
        fprintf('   max|ch1-ch2| = %.4g, one step q = %.4g, ratio = %.3f\n', md, q, md/q);
        if md <= q*(1+1e-9)
            disp('   channels identical (within one step) -> keep channel 1');
            y = y(:,1);
        else

            error('channels differ by more than one step');
        end
    end
    sig{i} = y;
end
A = sig{1};  B = sig{2};
N = length(A);
t = (0:N-1)'/fr;

%% ===================== Q2: Time-Domain Plot & Speaking Intervals =====================
Lf  = round(0.020*fr);
nF  = floor(N/Lf);
eA  = mean(reshape(A(1:nF*Lf).^2, Lf, nF), 1)';
eB  = mean(reshape(B(1:nF*Lf).^2, Lf, nF), 1)';
actA = eA > 0.01*max(eA);
actB = eB > 0.01*max(eB);
actA = fillgaps(actA, 15);
actB = fillgaps(actB, 15);
IA = intervals(actA, Lf/fr);
IB = intervals(actB, Lf/fr);
disp('A speaks (start end, s):'); disp(round(IA,2));
disp('B speaks (start end, s):'); disp(round(IB,2));
fprintf('Frames where both speak: %d  (0 = no overlap)\n', sum(actA & actB));
fprintf('Total speaking time: A = %.1f s, B = %.1f s\n', sum(actA)*0.02, sum(actB)*0.02);

figure('Position',[100 100 1100 380]);
s = 20;
plot(t(1:s:end), A(1:s:end), 'b'); hold on;
plot(t(1:s:end), B(1:s:end), 'r');
yl = ylim;
for k = 1:size(IA,1)
    patch([IA(k,1) IA(k,2) IA(k,2) IA(k,1)], [yl(1) yl(1) yl(2) yl(2)], 'b', 'FaceAlpha',0.08, 'EdgeColor','none');
end
for k = 1:size(IB,1)
    patch([IB(k,1) IB(k,2) IB(k,2) IB(k,1)], [yl(1) yl(1) yl(2) yl(2)], 'r', 'FaceAlpha',0.08, 'EdgeColor','none');
end
xlabel('Time (s)'); ylabel('Amplitude (full scale = 1)');
legend('Researcher A','Researcher B'); title('Q2: both voices, shaded = speaking'); grid on;
exportgraphics(gcf, fullfile(figDir, 'figure1Q2.png'), 'Resolution', 150);

%% ===================== Q3: Spectra =====================
XA = fft(A);  XB = fft(B);
df = fr/N;
fprintf('Frequency resolution df = fr/N = %d/%d = %.5f Hz = 1/T\n', fr, N, df);
kk = 1:floor(N/2)+1;
f  = (kk-1)'*df;
MA = 20*log10(abs(XA(kk))/N + eps);
MB = 20*log10(abs(XB(kk))/N + eps);

figure; p = 10;
plot(f(1:p:end), MA(1:p:end), 'b'); hold on; plot(f(1:p:end), MB(1:p:end), 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB, |X|/N)'); xlim([0 fr/2]);
legend('A','B'); title('Q3: one-sided spectrum, 0 to fr/2'); grid on;
exportgraphics(gcf, fullfile(figDir, 'FIGURE2Q3.png'), 'Resolution', 150);

figure; m = f <= 1000;
plot(f(m), MA(m), 'b'); hold on; plot(f(m), MB(m), 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB, |X|/N)'); xlim([0 1000]);
legend('A','B'); title('Q3: zoom 0 to 1 kHz'); grid on;
exportgraphics(gcf, fullfile(figDir, 'Q3.png'), 'Resolution', 150);

%% ===================== Q4: Pitch Estimation =====================
segs = {A, 66.600, 70, 200,  'Researcher A';
        B, 173.075, 150, 300, 'Researcher B'};
for i = 1:2
    x = segs{i,1}; t0 = segs{i,2}; fLo = segs{i,3}; fHi = segs{i,4};
    i0 = round(t0*fr) + 1;  n = round(0.050*fr);
    s  = x(i0:i0+n-1);  s0 = s - mean(s);
    tm = (0:n-1)'/fr*1e3;

    r = xcorr(s0, 'coeff');  r = r(n:end);
    lmin = round(fr/fHi);  lmax = round(fr/fLo);
    [rmax, j] = max(r(lmin+1:lmax+1));  lag = lmin + j - 1;
    T0 = lag/fr;
    fprintf('%s: (a) period = %.3f ms -> F0 = %.1f Hz (autocorr peak %.2f)\n', segs{i,5}, T0*1e3, 1/T0, rmax);

    Nfft = 2^20;  w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
    X  = abs(fft(s0.*w, Nfft));  X = X(1:Nfft/2+1);
    fq = (0:Nfft/2)'*fr/Nfft;
    mm = fq <= 1500;  Xm = X(mm);  fm = fq(mm);
    [~, loc] = findpeaks(Xm, 'MinPeakProminence', 0.05*max(Xm), ...
                         'MinPeakDistance', round(40/(fr/Nfft)));
    pf = fm(loc);
    fprintf('   harmonic peaks (Hz): %s\n', num2str(round(pf(1:min(10,end))',1)));
    nh = min(8, numel(pf));
    F0b = polyfit(1:nh, pf(1:nh)', 1);  F0b = F0b(1);
    fprintf('   (b) harmonic spacing -> F0 = %.1f Hz\n', F0b);

    figure('Position',[100 100 1000 350]);
    subplot(1,2,1); plot(tm, s); xlabel('Time (ms)'); ylabel('Amplitude'); grid on;
    title([segs{i,5} ': 50 ms waveform']);
    subplot(1,2,2); plot(fm, 20*log10(Xm/max(Xm)+eps)); xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB re peak)'); xlim([0 1500]); grid on;
    title('Magnitude spectrum, 0-1.5 kHz');
    exportgraphics(gcf, fullfile(figDir, sprintf('Q4-%s.png', char(64+i))), 'Resolution', 150);
end

%% ===================== Q5: Cumulative Energy =====================
figure; hold on; cols = 'br'; names = {'A','B'}; XX = {XA, XB};
fk = (0:N-1)'*fr/N;  fk(fk > fr/2) = fk(fk > fr/2) - fr;
fa = abs(fk);
[fsort, idx] = sort(fa);

for i = 1:2

    P = abs(XX{i}).^2;
    E = cumsum(P(idx)) / sum(P);
    f99  = fsort(find(E >= 0.99, 1));
    i34  = find(fsort <= 3400, 1, 'last');  i4 = find(fsort <= 4000, 1, 'last');
    fprintf('%s: 99%% of the energy below %.0f Hz | E(3.4k) = %.2f %% -> above 3.4k = %.2f %% | above 4k = %.2f %%\n', ...
        names{i}, f99, 100*E(i34), 100*(1-E(i34)), 100*(1-E(i4)));
    
    m = fsort >= 50;
    f_plot = fsort(m);
    E_plot = 100*E(m);
    plot(f_plot(1:20:end), E_plot(1:20:end), cols(i), 'LineWidth', 1.3);
end

set(gca, 'XScale', 'log');
xline(3400,'k--','3.4 kHz'); xline(4000,'k:','4 kHz');
xlim([50 fr/2]); ylim([0 100]); grid on;
xticks([50 100 200 500 1000 2000 3400 4000 10000 24000]);
xticklabels({'50','100','200','500','1k','2k','3.4k','4k','10k','24k'});
xlabel('Frequency f (Hz) [log scale]'); ylabel('E(f) (% of total energy)');
legend('Researcher A','Researcher B','Location','southeast');
title('Q5: cumulative energy');
exportgraphics(gcf, fullfile(figDir, 'q5-energy_log.png'), 'Resolution', 150);

%% ===================== Q6: Fine-Grid Interpolation & Verification =====================
figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

[aRaw, fr] = audioread('ResearcherA.wav');
[bRaw, ~]  = audioread('ResearcherB.wav');
a = aRaw(:, 1);
b = bRaw(:, 1);

Fa = 192000;
L  = Fa / fr;

acRaw = to_fine_grid(a, L);
scRaw = to_fine_grid(b, L);

ac = (0.9 / max(abs(acRaw))) * acRaw;
scaleB = 0.2 / max(abs(scRaw));
sc = scaleB * scRaw;
bScaled = scaleB * b;

%% Q6 - Check 1: Time-Domain Overlay
t0 = 173.075;
m0 = round(t0 * Fa) + 1;
n0 = round(t0 * fr) + 1;
m20 = m0 : m0 + round(0.020 * Fa) - 1;
n20 = n0 : n0 + round(0.020 * fr) - 1;

tFine_ms = ((m20 - m0) / Fa) * 1000;
tRec_ms  = ((n20 - n0) / fr) * 1000;

figure('Name', 'Q6: Time-Domain Check');
subplot(2, 1, 1);
plot(tFine_ms, sc(m20), 'b', 'LineWidth', 1.1); hold on;
stem(tRec_ms, bScaled(n20), 'r', 'MarkerSize', 3);
xlabel('Time from 173.075 s (ms)'); ylabel('Amplitude');
title('s_c(t) on Fine Grid vs Scaled Recorded Samples (20 ms)');
xlim([0, 20]); grid on;
legend('s_c(t) (192 kHz, plot)', 'Recorded B (48 kHz, stem)');

subplot(2, 1, 2);
plot(tFine_ms(tFine_ms <= 1), sc(m20(tFine_ms <= 1)), 'b', 'LineWidth', 1.4); hold on;
stem(tRec_ms(tRec_ms <= 1), bScaled(n20(tRec_ms <= 1)), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 4);
xlabel('Time from 173.075 s (ms)'); ylabel('Amplitude');
title('First 1 ms Zoom');
xlim([0, 1]); grid on;
legend('s_c(t) (192 kHz)', 'Recorded B (48 kHz)');
exportgraphics(gcf, fullfile(figDir, 'q6_time_interpolation.png'), 'Resolution', 150);

%% Q6 - Check 2: Spectral Comparison (0 to Fa/2)
N  = length(bScaled);
Na = length(sc);
f_kHz = (0:Na/2).' * (Fa / Na) / 1000;

Xsc = fft(sc);
Xb  = fft(bScaled);

S_sc = abs(Xsc(1:Na/2+1)) / Fa;
Xb_rep = repmat(Xb, L, 1);
S_rec = abs(Xb_rep(1:Na/2+1)) / fr;

figure('Name', 'Q6: Spectral Comparison (0 to 96 kHz)');
plot(f_kHz, max(20*log10(max(S_rec, 1e-18)), -220), 'r', 'LineWidth', 0.6); hold on;
plot(f_kHz, max(20*log10(max(S_sc,  1e-18)), -220), 'b', 'LineWidth', 0.7);
xline(fr / 2000, '--k', 'f_r/2 = 24 kHz', 'LabelVerticalAlignment', 'bottom');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB re 1/Hz)');
title('Magnitude Spectra of Scaled Recording vs s_c(t) (0 to F_a/2)');
xlim([0, Fa / 2000]); grid on;
legend('|DFT(b_{scaled}) / f_r|', '|DFT(s_c) / F_a|', 'Location', 'northeast');
exportgraphics(gcf, fullfile(figDir, 'q6_spectra_96kHz.png'), 'Resolution', 150);

%% Q6 - Check 3: Energy Comparison & Out-of-Band Energy
E_fine = sum(sc.^2) / Fa;
E_rec  = sum(bScaled.^2) / fr;

E_tot   = sum(abs(Xsc).^2);
E_above = sum(abs(Xsc(N/2 + 2 : Na - N/2)).^2);
fracAbove_dB = 10 * log10(max(E_above / E_tot, realmin));

fprintf('Max sample mismatch |sc(n*Tr) - bScaled[n]|: %.3e\n', max(abs(sc(1:L:end) - bScaled)));
fprintf('Energy (fine grid): %.8f | Energy (samples): %.8f\n', E_fine, E_rec);
fprintf('Energy fraction of sc(t) above fr/2: %.2f dB\n', fracAbove_dB);

%% ===================== Helper Functions =====================
function y = to_fine_grid(x, L)
    arguments
        x {mustBeNumeric, mustBeVector}
        L (1,1) {mustBeInteger, mustBePositive}
    end

    if L == 1
        y = x;
        return;
    end

    wasRow = isrow(x);
    xCol = double(x(:));
    N = length(xCol);

    X = fft(xCol);
    Y = zeros(L * N, 1);

    if mod(N, 2) == 0
        half = N / 2;
        Y(1:half) = L * X(1:half);
        Y(half + 1) = 0.5 * L * X(half + 1);
        Y(L * N - half + 1) = 0.5 * L * X(half + 1);
        Y(L * N - half + 2 : L * N) = L * X(half + 2 : N);
    else
        half = (N - 1) / 2;
        Y(1 : half + 1) = L * X(1 : half + 1);
        Y(L * N - half + 1 : L * N) = L * X(half + 2 : N);
    end

    y = real(ifft(Y));

    if wasRow
        y = y.';
    end
end

function a = fillgaps(a, maxgap)
    a = a(:);  idx = find(a);
    for k = 1:numel(idx)-1
        g = idx(k+1) - idx(k) - 1;
        if g > 0 && g < maxgap, a(idx(k)+1:idx(k+1)-1) = 1; end
    end
end

function I = intervals(a, dt)
    d = diff([0; a(:); 0]);
    I = [find(d==1)-1, find(d==-1)-1] * dt;
end