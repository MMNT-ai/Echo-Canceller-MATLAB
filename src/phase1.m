clear; close all; clc;

reqFiles = {'ResearcherA.wav', 'ResearcherB.wav'};
for k = 1:numel(reqFiles)
    if ~exist(reqFiles{k}, 'file')
        error('Missing required file in current folder: %s', reqFiles{k});
    end
end

figDir   = fullfile(pwd, 'figures');
audioDir = fullfile(pwd, 'audio_phase1');
if ~exist(figDir, 'dir'),   mkdir(figDir);   end
if ~exist(audioDir, 'dir'), mkdir(audioDir); end

%% ===================== Q7: Converter & AGC Unit Tests =====================
fprintf('=============================================================\n');
fprintf('Q7: DAC, ADC & AGC Unit Tests\n');
fprintf('=============================================================\n');

sos = [0.5 0.5 0 1 0 0];
mc  = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
w   = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';
tol = 1e-3;
chk = @(name, got, expd) fprintf('%-45s %s\n', name, ...
        string(numel(got)==numel(expd) && all(abs(got(:)-expd(:)) < tol)));

[xc,xs] = dac_model([1;-0.5;0.25],3,[],Inf,1);
e1 = [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25];
chk('dac xc (no filter)', xc, e1);
chk('dac xs (no filter)', xs, e1);

xc = dac_model([1;-0.5;0.25],3,sos,Inf,1);
chk('dac with sos', xc, [0.5 1 1 0.25 -0.5 -0.5 -0.125 0.25 0.25]);

[~,~,xq] = dac_model([0.3;-0.71;1.2],1,[],3,1.5);
chk('dac xq (B=3, G=1.5)', xq, [0.3333 -0.6667 0.5]);

chk('adc no filter, B=Inf', adc_model(mc,2,[],Inf,1),  [0.30 -0.42 -1.30 0.90]);
chk('adc no filter, B=3',   adc_model(mc,2,[],3,1),    [0.25 -0.50 -1.00 0.75]);
chk('adc sos, B=Inf',       adc_model(mc,2,sos,Inf,1), [0.15 0.145 -0.175 0.48]);
chk('adc sos, B=4',         adc_model(mc,2,sos,4,1),   [0.125 0.125 -0.125 0.5]);
chk('adc B=3, G=2',         adc_model(mc,2,[],3,2),    [0.25 -0.375 -0.5 0.375]);
chk('agc_gain p=0.1, 0.3, 0', [agc_gain(w,0.1) agc_gain(w,0.3) agc_gain(w,0)], [2.2222 2.8571 2]);

%% ===================== Q8: Aliasing with Pure Tones =====================
fprintf('\n=============================================================\n');
fprintf('Q8: Aliasing with Pure Tones\n');
fprintf('=============================================================\n');

Fa  = 192000;
fs  = 8000;
OSR = Fa/fs;
f0s = [1000 3000 5000 7000 9000];
T   = 0.5;
t   = (0:round(T*Fa)-1)'/Fa;

x = zeros(length(t), 5);  d = zeros(T*fs, 5);
for k = 1:5
    x(:,k) = 0.5*cos(2*pi*f0s(k)*t);
    d(:,k) = adc_model(x(:,k), OSR, [], Inf, 1);
end
ts = (0:size(d,1)-1)'/fs;

nF = round(0.002*Fa);   nS = round(0.002*fs);
figQ8 = figure('Position',[100 50 800 900]);
for k = 1:5
    subplot(5,1,k);
    plot(t(1:nF)*1e3, x(1:nF,k), 'b'); hold on;
    stem(ts(1:nS)*1e3, d(1:nS,k), 'r', 'filled');
    ylabel('Amplitude'); grid on; ylim([-0.6 0.6]);
    title(sprintf('f_0 = %d kHz', f0s(k)/1000));
    if k == 5, xlabel('Time (ms)'); end
end
legend('tone (fine grid)','samples at 8 kHz');
exportgraphics(figQ8, fullfile(figDir, 'q8_aliasing_tones.png'), 'Resolution', 150);

fprintf('\nMax difference between the sampled tones (0 = identical):\n');
D = zeros(5);
for aIdx = 1:5
    for bIdx = 1:5
        D(aIdx,bIdx) = max(abs(d(:,aIdx) - d(:,bIdx)));
    end
end
disp(array2table(D, 'VariableNames', {'f1k','f3k','f5k','f7k','f9k'}, ...
                    'RowNames',     {'f1k','f3k','f5k','f7k','f9k'}));

N = size(d,1);
fprintf('\n f0 (Hz)   rule |f0 - fs*round(f0/fs)|   measured from FFT\n');
for k = 1:5
    f_rule = abs(f0s(k) - fs*round(f0s(k)/fs));
    X = abs(fft(d(:,k)));  [~, i] = max(X(1:N/2+1));
    f_meas = (i-1)*fs/N;
    fprintf('%8d   %20d   %18.1f\n', f0s(k), f_rule, f_meas);
end

phi = pi/4;
dp = zeros(T*fs, 5);
for k = 1:5
    dp(:,k) = adc_model(0.5*cos(2*pi*f0s(k)*t + phi), OSR, [], Inf, 1);
end
fprintf('\nWith phase 45 deg, max difference between sampled tones:\n');
fprintf('  1k vs 9k: %.3g   (0 = still identical)\n', max(abs(dp(:,1)-dp(:,5))));
fprintf('  1k vs 7k: %.3g\n', max(abs(dp(:,1)-dp(:,4))));
fprintf('  3k vs 5k: %.3g\n', max(abs(dp(:,2)-dp(:,3))));

disp('Playing the five sampled tones: 1, 3, 5, 7, 9 kHz ...');
for k = 1:5
    fprintf('  tone %d kHz\n', f0s(k)/1000);
    sound(d(:,k), fs);  pause(T + 0.4);
end

for f0 = [1000 1100]
    [num, den] = rat(f0/fs);
    fprintf('f0 = %d Hz: f0/fs = %d/%d -> periodic, period = %d samples = %.2f ms\n', ...
            f0, num, den, den, den/fs*1e3);
end

%% ===================== Shared Voices on Fine Grid (Fa = 192 kHz) =====================
[aRaw, fr] = audioread('ResearcherA.wav');
[bRaw, ~]  = audioread('ResearcherB.wav');
a = aRaw(:, 1);
b = bRaw(:, 1);
L = Fa / fr;

acRaw = to_fine_grid(a, L);
scRaw = to_fine_grid(b, L);
ac = (0.9 / max(abs(acRaw))) * acRaw;
sc = (0.2 / max(abs(scRaw))) * scRaw;

acEx = ac(round(60 * Fa) + 1  : round(75 * Fa));
scEx = sc(round(122 * Fa) + 1 : round(137 * Fa));

%% ===================== Q9: Ideal Brick-Wall Filtering & Finding fp =====================
fprintf('\n=============================================================\n');
fprintf('Q9: Ideal Brick-Wall Filter & Finding fp\n');
fprintf('=============================================================\n');

N = length(a); halfN = floor(N/2);
fRec = (0:halfN).' * (fr / N);
XA = fft(a); XB = fft(b);
EA = cumsum([abs(XA(1))^2; abs(XA(2:halfN)).^2 + abs(XA(N:-1:halfN+2)).^2; abs(XA(halfN+1))^2]);
EB = cumsum([abs(XB(1))^2; abs(XB(2:halfN)).^2 + abs(XB(N:-1:halfN+2)).^2; abs(XB(halfN+1))^2]);
EA = EA / EA(end); EB = EB / EB(end);
f99_A = fRec(find(EA >= 0.99, 1));
f99_B = fRec(find(EB >= 0.99, 1));
fp = ceil(max(f99_A, f99_B) / 100) * 100;
fprintf('99%% energy cutoff: A = %.1f Hz, B = %.1f Hz -> fp = %d Hz (7.2 kHz)\n', f99_A, f99_B, fp);

save_wav_safe(fullfile(audioDir, 'q9_B_original.wav'), scEx(1:L:end), fr);

cutoffs = [3400, 5000, fp];
labelsQ9 = {'3k4', '5k0', '7k2'};
Nex = length(scEx);
Xex = fft(scEx);
fex = (0:Nex-1).' * (Fa / Nex); fex(fex > Fa/2) = fex(fex > Fa/2) - Fa;

fig1 = figure('Name', 'Q9: Ideal Brick-Wall Low-Pass Filtering', 'Position', [90 80 1050 480]);
[P0, fP] = pwelch(scEx, hann(4096), 2048, 4096, Fa, 'onesided');
plot(fP/1000, 10*log10(max(P0, 1e-18)), 'k', 'LineWidth', 1.3); hold on;
cols = {[0.85 0.25 0.10], [0.15 0.55 0.25], [0.05 0.35 0.75]};
for k = 1:3
    Xf = Xex; Xf(abs(fex) > cutoffs(k)) = 0;
    yf = real(ifft(Xf));
    save_wav_safe(fullfile(audioDir, sprintf('q9_B_cutoff_%s.wav', labelsQ9{k})), yf(1:L:end), fr);
    [Pf, ~] = pwelch(yf, hann(4096), 2048, 4096, Fa, 'onesided');
    plot(fP/1000, 10*log10(max(Pf, 1e-18)), 'Color', cols{k}, 'LineWidth', 1.2);
end
xlim([0, 12]); ylim([-140, -25]); grid on;
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('Q9: Ideal Brick-Wall Low-Pass Filtering of Researcher B Excerpt');
legend('Original', '3.4 kHz cutoff', '5.0 kHz cutoff', '7.2 kHz cutoff (f_p)', 'Location', 'northeast');
exportgraphics(fig1, fullfile(figDir, 'q9_ideal_brickwall.png'), 'Resolution', 150);

%% ===================== Q10: Alias-to-Signal Ratio Without Anti-Aliasing Filter =====================
fprintf('\n=============================================================\n');
fprintf('Q10: Alias-to-Signal Ratio Without Anti-Aliasing Filter\n');
fprintf('=============================================================\n');

fsList = [8000 12000 16000 24000];
sigs   = {ac, sc};   names = {'ac(t) (A)','sc(t) (B)'};
R = zeros(4,2);  E = zeros(4,2);

for s = 1:2
    x  = sigs{s};  M = length(x);
    P  = abs(fft(x)).^2;
    nh = floor(M/2) + 1;  P = P(1:nh);
    for i = 1:4
        kc     = floor((fsList(i)/2) / (Fa/M));
        Ebelow = sum(P(1:kc+1));
        Eabove = sum(P(kc+2:end));
        R(i,s) = 10*log10(Eabove/Ebelow);
        E(i,s) = Ebelow/(Ebelow+Eabove);
    end
    clear P;
end

fprintf('\n  fs (kHz) | ratio ac (dB) | ratio sc (dB) | E(fs/2) ac (%%) | E(fs/2) sc (%%)\n');
for i = 1:4
    fprintf('  %6.0f   | %10.1f    | %10.1f    | %10.2f      | %10.2f\n', ...
        fsList(i)/1e3, R(i,1), R(i,2), 100*E(i,1), 100*E(i,2));
end
fprintf('\nCheck: 10*log10((1-E)/E) = ratio\n');
disp(round(10*log10((1-E)./E),1));

d8    = adc_model(sc, Fa/8000, [], Inf, 1);
Econt = sum(sc.^2)/Fa;
Esamp = sum(d8.^2)/8000;
fprintf('\nEnergy of sc(t), fine grid     = %.6g\n', Econt);
fprintf('Energy from 8 kHz samples      = %.6g  (relative difference %.3g)\n', Esamp, (Esamp-Econt)/Econt);

figQ10 = figure('Name', 'Q10: Unfiltered Alias-to-Signal Ratio', 'Position', [90 80 1100 450]);
subplot(1, 2, 1);
bar(fsList/1000, R);
set(gca, 'XTickLabel', {'8 kHz', '12 kHz', '16 kHz', '24 kHz'});
xlabel('Sampling Rate f_s'); ylabel('Alias-to-Signal Ratio (dB)');
title('Q10(a): Unfiltered Alias-to-Signal Ratio');
legend('a_c(t) (A)', 's_c(t) (B)', 'Location', 'southwest'); grid on;
subplot(1, 2, 2);
[Pa10, f10] = pwelch(ac, hann(8192), 4096, 8192, Fa, 'onesided');
[Pb10, ~]   = pwelch(sc, hann(8192), 4096, 8192, Fa, 'onesided');
plot(f10/1000, 10*log10(max(Pa10, 1e-18)), 'b', 'LineWidth', 1.2); hold on;
plot(f10/1000, 10*log10(max(Pb10, 1e-18)), 'r', 'LineWidth', 1.2);
for fEdge = [4, 6, 8, 12]
    xline(fEdge, '--k', sprintf('%d kHz', fEdge), 'LabelOrientation', 'horizontal');
end
xlim([0, 16]); ylim([-150, -20]); grid on;
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('Q10(b): Signal PSD vs Nyquist Edges f_s/2');
legend('a_c(t) (A)', 's_c(t) (B)', 'Location', 'northeast');
exportgraphics(figQ10, fullfile(figDir, 'q10_unfiltered_asr.png'), 'Resolution', 150);

i1 = round(122*Fa)+1;  i2 = round(137*Fa);
ex = adc_model(sc(i1:i2), Fa/8000, [], Inf, 1);
disp('Playing Researcher B sampled at 8 kHz (no anti-aliasing filter)...');
sound(0.5*ex/max(abs(ex)), 8000);

%% ===================== Q11: Filter Design (Butterworth vs Elliptic in SOS) =====================
fprintf('\n=============================================================\n');
fprintf('Q11: Pole-Zero Geometry & Why fst = fs - fp\n');
fprintf('=============================================================\n');

fs = 16000; fst = fs - fp;
[sosB, nB] = design_lowpass('butter', fp, fst, Fa);
[sosE, nE] = design_lowpass('ellip',  fp, fst, Fa);
fprintf('At fs = 16 kHz, fp = 7.2 kHz -> fst = %d Hz: Butter n=%d (L=%d), Ellip n=%d (L=%d)\n', ...
    fst, nB, size(sosB,1), nE, size(sosE,1));

fig2 = figure('Name', 'Q11: Butterworth vs Elliptic', 'Position', [90 60 1050 640]);
fAxis = linspace(0, 24000, 6000);
HB = freqz(sosB, fAxis, Fa);
HE = freqz(sosE, fAxis, Fa);
subplot(2, 1, 1);
plot(fAxis/1000, 20*log10(max(abs(HB), 1e-12)), 'b', 'LineWidth', 1.4); hold on;
plot(fAxis/1000, 20*log10(max(abs(HE), 1e-12)), 'r', 'LineWidth', 1.4);
xline(fp/1000, '--k'); xline(fst/1000, '--k');
yline(-1, '--k'); yline(-40, '--k');
xlim([0, 24]); ylim([-80, 5]); grid on;
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title(sprintf('Q11: Magnitude Response (f_s = 16 kHz, f_p = 7.2 kHz, f_{st} = 8.8 kHz)'));
legend(sprintf('Butterworth (n = %d, L = %d)', nB, size(sosB,1)), ...
       sprintf('Elliptic (n = %d, L = %d)', nE, size(sosE,1)), ...
       'Specification (R_p=1 dB, R_s=40 dB)', 'Location', 'northeast');
subplot(2, 1, 2);
fZoom = linspace(0, fp, 3000);
plot(fZoom/1000, 20*log10(max(abs(freqz(sosB, fZoom, Fa)), 1e-12)), 'b', 'LineWidth', 1.4); hold on;
plot(fZoom/1000, 20*log10(max(abs(freqz(sosE, fZoom, Fa)), 1e-12)), 'r', 'LineWidth', 1.4);
yline(-1, '--k', '-R_p = -1 dB', 'LabelHorizontalAlignment', 'left');
xlim([0, fp/1000]); ylim([-1.6, 0.2]); grid on;
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q11: Passband Zoom (0 to f_p = 7.2 kHz) — Maximally Flat vs Equiripple');
legend('Butterworth (maximally flat)', 'Elliptic (equiripple)', 'Location', 'southwest');
exportgraphics(fig2, fullfile(figDir, 'q11_butter_vs_ellip.png'), 'Resolution', 150);

%% ===================== Q12: Anti-Aliasing Effect Before Sampling =====================
fprintf('\n=============================================================\n');
fprintf('Q12: Anti-Aliasing Effect Before Sampling & Listening WAVs\n');
fprintf('=============================================================\n');

[sosE8, ~]  = design_lowpass('ellip', 3400, 8000-3400, Fa);
[sosE16, ~] = design_lowpass('ellip', fp, 16000-fp, Fa);
[sosE24, ~] = design_lowpass('ellip', fp, 24000-fp, Fa);

save_wav_safe(fullfile(audioDir, 'q12_B_finegrid_48k.wav'), scEx(1:L:end), fr);
b8  = sosfilt(sosE8, scEx);  b8  = b8(1 : Fa/8000 : end);
b16 = sosfilt(sosE16, scEx); b16 = b16(1 : Fa/16000 : end);
b24 = sosfilt(sosE24, scEx); b24 = b24(1 : Fa/24000 : end);
save_wav_safe(fullfile(audioDir, 'q12_B_sampled_8k_fp3k4.wav'), b8, 8000);
save_wav_safe(fullfile(audioDir, 'q12_B_sampled_16k_fp7k2.wav'), b16, 16000);
save_wav_safe(fullfile(audioDir, 'q12_B_sampled_24k_fp7k2.wav'), b24, 24000);

% Alias-to-signal ratio before/after the elliptic AA filter (report Figure 1.6)
cfgFs  = [8000, 16000, 24000];
cfgSos = {sosE8, sosE16, sosE24};
asrVals = zeros(3, 4);
for cIdx = 1:3
    for sIdx = 1:2
        if sIdx == 1, xSig = ac; else, xSig = sc; end
        for fIdx = 1:2
            if fIdx == 1, ySig = xSig; else, ySig = sosfilt(cfgSos{cIdx}, xSig); end
            P = abs(fft(ySig)).^2;
            nh = floor(length(ySig)/2) + 1; P = P(1:nh);
            kc = floor((cfgFs(cIdx)/2) / (Fa/length(ySig)));
            asrVals(cIdx, (sIdx-1)*2 + fIdx) = 10*log10(sum(P(kc+2:end)) / sum(P(1:kc+1)));
        end
    end
end
fig3 = figure('Name', 'Q12: ASR Before vs After Elliptic AA Filter', 'Position', [90 80 1050 480]);
bQ12 = bar(asrVals);
bQ12(1).FaceColor = [0.55 0.75 0.95]; bQ12(2).FaceColor = [0.05 0.30 0.75];
bQ12(3).FaceColor = [0.95 0.70 0.60]; bQ12(4).FaceColor = [0.80 0.15 0.10];
set(gca, 'XTickLabel', {'8 kHz (fp=3.4 kHz)', '16 kHz (fp=7.2 kHz)', '24 kHz (fp=7.2 kHz)'});
ylabel('Alias-to-Signal Ratio (dB)'); ylim([-120, 0]); grid on;
title('Q12: Alias-to-Signal Ratio Before vs After Elliptic Anti-Aliasing Filter');
legend('a_c(t) no filter', 'a_c(t) elliptic AA', 's_c(t) no filter', 's_c(t) elliptic AA', ...
    'Location', 'southwest');
exportgraphics(fig3, fullfile(figDir, 'q12_filtered_asr.png'), 'Resolution', 150);

%% ===================== Q13: ZOH Staircase vs Reconstructed Smooth Wave =====================
fprintf('\n=============================================================\n');
fprintf('Q13: DAC Staircase vs Reconstructed Signal\n');
fprintf('=============================================================\n');

OSR16 = Fa / 16000;
ac16_aa = sosfilt(sosE16, ac); x16 = ac16_aa(1:OSR16:end);
xs16 = repelem(x16, OSR16); xc16 = sosfilt(sosE16, xs16);

[fltListen, ~] = design_lowpass('ellip', 20000, fr - 20000, Fa);
for fs_l = [16000, 24000]
    OSR_l = Fa / fs_l;
    [sos_l, ~] = design_lowpass('ellip', fp, fs_l - fp, Fa);
    ex_aa = sosfilt(sos_l, acEx);
    x_l   = ex_aa(1:OSR_l:end);
    xs_l  = repelem(x_l, OSR_l);
    xc_l  = sosfilt(sos_l, xs_l);
    y_hold = sosfilt(fltListen, xs_l); y_hold = y_hold(1:L:end);
    y_rec  = sosfilt(fltListen, xc_l); y_rec  = y_rec(1:L:end);
    save_wav_safe(fullfile(audioDir, sprintf('q13_A_%dk_hold_only.wav', fs_l/1000)), y_hold, fr);
    save_wav_safe(fullfile(audioDir, sprintf('q13_A_%dk_filtered.wav', fs_l/1000)), y_rec, fr);
end

tStart = 66.610;
mStart = round(tStart * Fa) + 1;
mLen = round(0.002 * Fa);
mIdx = mStart : mStart + mLen - 1;
nStart = floor((mStart - 1) / OSR16) + 1;
nEnd   = floor((mIdx(end) - 1) / OSR16) + 1;
nIdx   = nStart : nEnd;

fig4 = figure('Name', 'Q13: DAC Output PSD', 'Position', [90 60 1050 640]);
for rowIdx = 1:2
    fsQ13 = [16000, 24000]; fsQ13 = fsQ13(rowIdx);
    [sosQ13, ~] = design_lowpass('ellip', fp, fsQ13 - fp, Fa);
    xQ13  = sosfilt(sosQ13, ac); xQ13 = xQ13(1:Fa/fsQ13:end);
    xsQ13 = repelem(xQ13, Fa/fsQ13);
    xcQ13 = sosfilt(sosQ13, xsQ13);
    subplot(2, 1, rowIdx);
    [Phold, fQ13] = pwelch(xsQ13, hann(16384), 8192, 16384, Fa, 'onesided');
    [Prec, ~]     = pwelch(xcQ13, hann(16384), 8192, 16384, Fa, 'onesided');
    plot(fQ13/1000, 10*log10(max(Phold, 1e-18)), 'r', 'LineWidth', 1.1); hold on;
    plot(fQ13/1000, 10*log10(max(Prec, 1e-18)), 'b', 'LineWidth', 1.1);
    fEnv = linspace(100, Fa/2, 4000);
    plot(fEnv/1000, 10*log10(max((sin(pi*fEnv/fsQ13)./(pi*fEnv/fsQ13)).^2, 1e-12)) - 35, ...
        'k--', 'LineWidth', 1.0);
    xline(fsQ13/1000 - fp/1000, '--k');
    xlim([0, 96]); ylim([-160, 0]); grid on;
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('Q13: DAC Output PSD at f_s = %d kHz (Hold vs Elliptic Reconstruction)', fsQ13/1000));
    legend('Hold output (ZOH)', 'DAC output (Hold + Elliptic)', ...
           '|sinc(f/f_s)|^2 envelope', 'First image band', 'Location', 'northeast');
end
exportgraphics(fig4, fullfile(figDir, 'q13_dac_psd_images.png'), 'Resolution', 150);

%% ===================== Q14: Converter Chain Group Delay (1 kHz Burst) =====================
fprintf('\n=============================================================\n');
fprintf('Q14: Converter Chain Delay in Time (1 kHz Burst)\n');
fprintf('=============================================================\n');

tPulse = (0 : round(0.005*Fa) - 1).' / Fa;
env = hann(length(tPulse));
sigIn = env .* sin(2*pi*1000*tPulse);
sigIn = [sigIn; zeros(round(0.003*Fa), 1)];
tBurst = (0 : length(sigIn)-1).' / Fa * 1000;

yAA_E = sosfilt(sosE16, sigIn);
xE = yAA_E(1:OSR16:end);
outE = sosfilt(sosE16, repelem(xE, OSR16));

yAA_B = sosfilt(sosB, sigIn);
xB = yAA_B(1:OSR16:end);
outB = sosfilt(sosB, repelem(xB, OSR16));

% Total chain delay at 1 kHz for the three configurations (report Figure 1.8a)
delayMs = zeros(3, 2);
cfgFs14 = [8000, 16000, 24000]; cfgFp14 = [3400, fp, fp];
for cIdx = 1:3
    [sosB14, ~] = design_lowpass('butter', cfgFp14(cIdx), cfgFs14(cIdx) - cfgFp14(cIdx), Fa);
    [sosE14, ~] = design_lowpass('ellip',  cfgFp14(cIdx), cfgFs14(cIdx) - cfgFp14(cIdx), Fa);
    fGd = [999, 1001];
    gdB = -diff(unwrap(angle(freqz(sosB14, fGd, Fa)))) / (2*pi*diff(fGd)/Fa);
    gdE = -diff(unwrap(angle(freqz(sosE14, fGd, Fa)))) / (2*pi*diff(fGd)/Fa);
    delayMs(cIdx, 1) = (2*gdB + Fa/(2*cfgFs14(cIdx))) / Fa * 1000;
    delayMs(cIdx, 2) = (2*gdE + Fa/(2*cfgFs14(cIdx))) / Fa * 1000;
end
figQ14a = figure('Name', 'Q14: Total Converter Chain Delay', 'Position', [90 80 900 480]);
bar(delayMs);
set(gca, 'XTickLabel', {'8 kHz (fp=3.4 kHz)', '16 kHz (fp=7.2 kHz)', '24 kHz (fp=7.2 kHz)'});
ylabel('Total Delay at 1 kHz (ms)'); ylim([0, 1.25]); grid on;
title('Q14: Total Converter Chain Delay (Rec + Hold + AA) at 1 kHz');
legend('Butterworth SOS', 'Elliptic SOS', 'Location', 'northeast');
exportgraphics(figQ14a, fullfile(figDir, 'q14_chain_delay.png'), 'Resolution', 150);

fig5 = figure('Name', 'Q14: Chain Delay of 1 kHz Burst', 'Position', [100 90 1000 450]);
ax5 = gca; ax5.Toolbar.Visible = 'off';
plot(tBurst, sigIn, 'k--', 'LineWidth', 1.2); hold on;
plot(tBurst, outE, 'r', 'LineWidth', 1.5);
plot(tBurst, outB, 'b', 'LineWidth', 1.5);
xlim([0, 7]); grid on;
xlabel('Time (ms)'); ylabel('Amplitude');
title('Step 5 (Q14): 1 kHz Wave Packet Delayed by (AA + Hold + Rec) at f_s = 16 kHz');
legend('Original input a_c(t)', 'Elliptic chain (~0.17 ms delay)', 'Butterworth chain (~0.77 ms delay)');
exportgraphics(fig5, fullfile(figDir, 'q14_wave_packet.png'), 'Resolution', 150);

%% ===================== Q15: AGC & Quantisation SNR =====================
fprintf('\n=============================================================\n');
fprintf('Q15: AGC Clipping vs Quantisation SNR (fs = 16 kHz, fp = 7.2 kHz)\n');
fprintf('=============================================================\n');

fs16 = 16000;
x = adc_model(ac, OSR16, sosE16, Inf, 1);

pVals  = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 0];
BAList = [8, 10, 12, 14, 16];
snrMat = zeros(numel(BAList), numel(pVals));

for bIdx = 1:numel(BAList)
    BA = BAList(bIdx);
    for pIdx = 1:numel(pVals)
        G = agc_gain(x, pVals(pIdx));
        [~, ~, xq] = dac_model(x, 1, [], BA, G);
        snrMat(bIdx, pIdx) = 10 * log10(sum(x.^2) / sum((xq - x).^2));
    end
end

figure('Name', 'Q15: AGC & Quantisation SNR', 'Position', [90 80 1100 450]);
subplot(1, 2, 1);
plot(1:numel(pVals), snrMat', '-o', 'LineWidth', 1.3);
xticks(1:numel(pVals));
xticklabels({'10^{-1}', '10^{-2}', '10^{-3}', '10^{-4}', '10^{-5}', '10^{-6}', '0'});
xlabel('Clipping fraction p'); ylabel('SNR (dB)');
title('Q15(a): SNR vs Clipping Fraction p');
legend(arrayfun(@(b) sprintf('B_A = %d bits', b), BAList, 'UniformOutput', false), ...
    'Location', 'southeast');
grid on;

pChosen  = 0;
GChosen  = agc_gain(x, pChosen);
BASweep  = 4:16;
snrSweep = zeros(size(BASweep));

for k = 1:numel(BASweep)
    [~, ~, xq_k] = dac_model(x, 1, [], BASweep(k), GChosen);
    snrSweep(k) = 10 * log10(sum(x.^2) / sum((xq_k - x).^2));
end

minBA = BASweep(find(snrSweep >= 60, 1, 'first'));
if isempty(minBA)
    warning('SNR did not reach 60 dB for p = %.0e; defaulting minBA = 14.', pChosen);
    minBA = 14;
end
fprintf('Chosen p = %.0e (G = %.4f) -> Minimum B_A for SNR >= 60 dB: %d bits (SNR = %.2f dB)\n', ...
    pChosen, GChosen, minBA, snrSweep(BASweep == minBA));
fprintf('Chosen DAC resolution B_D = %d bits (same speech dynamic range)\n', minBA);

subplot(1, 2, 2);
plot(BASweep, snrSweep, '-s', 'LineWidth', 1.4); hold on;
plot(BASweep, 6.02 * BASweep + 1.76, '--k', 'LineWidth', 1.2);
yline(60, ':r', '60 dB target', 'LabelHorizontalAlignment', 'left');
xlabel('Resolution B_A (bits)'); ylabel('SNR (dB)');
title(sprintf('Q15(b): SNR vs B_A (chosen p = %.0e)', pChosen));
legend('Speech SNR (with AGC)', '6.02 B_A + 1.76 dB (full-scale sine)', 'Location', 'northwest');
grid on;
exportgraphics(gcf, fullfile(figDir, 'q15_agc_quant_snr.png'), 'Resolution', 150);

idxEx = round(60 * fs16) + 1 : round(75 * fs16);
xEx   = x(idxEx);

G_1pct = agc_gain(x, 0.01);
[~, ~, xClip1] = dac_model(xEx, 1, [], minBA, G_1pct);
[~, ~, xq4]    = dac_model(xEx, 1, [], 4,     GChosen);
[~, ~, xq8]    = dac_model(xEx, 1, [], 8,     GChosen);
[~, ~, xqOpt]  = dac_model(xEx, 1, [], minBA, GChosen);
err4 = xq4 - xEx;

%% ===================== Q16: Configuration Summary Table =====================
fprintf('\n=============================================================\n');
fprintf('Q16: Summary Comparison Across Candidate Configurations\n');
fprintf('=============================================================\n');

configs = [8000,  3400;
           16000, fp;
           24000, fp];

Na = length(ac);
fFine = (0:Na-1).' * (Fa / Na);
fFine(fFine > Fa/2) = fFine(fFine > Fa/2) - Fa;
absFf = abs(fFine);
PA_tot = abs(fft(ac)).^2;
PB_tot = abs(fft(sc)).^2;

fprintf('%-15s | %-7s | %-7s | %-5s | %-9s | %-9s | %-10s | %-6s | %-10s\n', ...
    'Config (fs,fp)', 'E_A(%)', 'E_B(%)', 'Order', 'Delay(ms)', 'ASR_A(dB)', 'Rate(kbps)', 'Taps N', 'MACs/sec');
fprintf('%s\n', repmat('-', 1, 98));

for c = 1:3
    fs_c = configs(c, 1);
    fp_c = configs(c, 2);
    [sosE_c, nE_c] = design_lowpass('ellip', fp_c, fs_c - fp_c, Fa);

    inBand = absFf <= fp_c;
    eA_pct = 100 * sum(PA_tot(inBand)) / sum(PA_tot);
    eB_pct = 100 * sum(PB_tot(inBand)) / sum(PB_tot);

    gd = grpdelay(sosE_c, [1000, 1000], Fa);
    delay_ms = (2 * (gd(1) / Fa) + 1 / (2 * fs_c)) * 1000;

    acFilt = sosfilt(sosE_c, ac);
    PA_f = abs(fft(acFilt)).^2;
    aboveNyq = absFf > (fs_c / 2);
    asr_dB = 10 * log10(sum(PA_f(aboveNyq)) / sum(PA_f(~aboveNyq)));

    rate_kbps = fs_c * minBA / 1000;
    N_taps    = round(0.064 * fs_c);
    macs_sec  = N_taps * fs_c;

    fprintf('(%2d k, %.1f k)  | %6.2f%% | %6.2f%% | %5d | %9.3f | %9.2f | %10.1f | %6d | %10d\n', ...
        fs_c/1000, fp_c/1000, eA_pct, eB_pct, nE_c, delay_ms, asr_dB, rate_kbps, N_taps, macs_sec);
end

fprintf('\nPhase 1 complete!\n');
fprintf('Figures saved in: %s\n', figDir);
fprintf('Audio clips saved in: %s\n', audioDir);

%% ===================== Local Helper Functions =====================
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

function G = agc_gain(w, p)
    w = abs(w(:));
    K = length(w);
    k = ceil((1-p)*K - 1e-9);
    k = min(max(k,1),K);
    s = sort(w);
    G = 1/s(k);
end

function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
    x = x(:);
    if isinf(B)
        xq = x;
    else
        q  = 2/2^B;
        xq = round(G*x/q)*q;
        xq = min(max(xq, -1), 1-q);
        xq = xq/G;
    end
    xs = repelem(xq, OSR);
    xc = mysosfilt(rec, xs);
end

function d = adc_model(mc, OSR, aa, B, G)
    mc = mc(:);
    y  = mysosfilt(aa, mc);
    d  = y(1:OSR:end);
    if ~isinf(B)
        q = 2/2^B;
        d = round(G*d/q)*q;
        d = min(max(d, -1), 1-q);
        d = d/G;
    end
end

function y = mysosfilt(sos, x)
    y = x;
    if isempty(sos), return; end
    for r = 1:size(sos,1)
        y = filter(sos(r,1:3), sos(r,4:6), y);
    end
end

function [sos, n] = design_lowpass(type, fp, fst, Fa)
    Rp = 1;
    Rs = 40;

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

function save_wav_safe(filepath, y, fs)
    pk = max(abs(y));
    if pk > 0.99
        y = 0.99 * y / pk;
    end
    audiowrite(filepath, y, fs);
end