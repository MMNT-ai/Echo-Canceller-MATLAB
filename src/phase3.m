%% phase3.m - Phase 3 (Q25-Q30)
% Merged from q25_code.m, Q26.m, Q27.m, Q28.m, Q29.m and Q30.m.
% The original files are unchanged and the question code below is copied
% as-is. Only merging changes: the repeated 'close all; clc;' at the start
% of each question was removed (so earlier figures/output stay visible),
% duplicate helper functions are included once at the end, and the two
% different chain_h functions were renamed chain_h_q28 / chain_h_q29
% (with their call sites) so MATLAB can tell them apart. agc_gain, used
% by Q29 but not present in the phase3 folder, is copied as-is from
% phase4/Q35_36.m at the end of this file. For duplicated helpers the
% best version was used, or the simplest-written one when performance
% is the same.
clear; close all; clc;

figDir = fullfile(pwd, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% ===================== Q25 (q25_code.m) =====================
%% phase3_q25.m  -  Q25: measure h[n] with a digital impulse
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192000;  fs = 16000;  fp = 7200;  OSR = Fa/fs;
R   = load('room_A.txt');  tau = R(:,1);  a = R(:,2);

%% Converter filters: 5th-order elliptic, Rp = 1 dB, Rs = 40 dB
if exist('design_lowpass','file')
    sosAA  = design_lowpass('ellip', fp, fs-fp, Fa);
else                                              % fallback
    [n, Wp] = ellipord(fp/(Fa/2), (fs-fp)/(Fa/2), 1, 40);
    [z, p, k] = ellip(n, 1, 40, Wp);
    sosAA = zp2sos(z, p, k);
end
sosRec = sosAA;

%% Room on the fine grid (already = Delta*hc): gain a_i at index round(tau_i*Fa)
hc = accumarray(round(tau*Fa)+1, a);

%% Measure h[n]: digital impulse, no noise, no quantiser
N  = 1200;                                        % 75 ms > longest path (59.7 ms)
x  = [1; zeros(N-1,1)];
[xc,~,~] = dac_model(x, OSR, sosRec, Inf, 1);     % hold + reconstruction filter
mc = conv(xc, hc);  mc = mc(1:N*OSR);             % room
h  = adc_model(mc, OSR, sosAA, Inf, 1);           % anti-alias filter + sampler
n  = (0:N-1)';

%% Largest tap
[~, i] = max(abs(h));
n_max  = i - 1;
fprintf('Largest tap: n = %d (%.3f ms), h = %.4f\n', n_max, n_max/fs*1e3, h(i));
fprintf('Direct path: %.3f ms = %.2f samples\n', tau(1)*1e3, tau(1)*fs);
fprintf('Difference : %.3f ms = %.2f samples\n', n_max/fs*1e3 - tau(1)*1e3, n_max - tau(1)*fs);
fprintf('First tap with |h| > 0.01: n = %d\n', find(abs(h) > 0.01, 1) - 1);
fprintf('Energy of taps beyond n = 1024: %.2e of the total\n', sum(h(1026:end).^2)/sum(h.^2));

%% Expected delay of the chain at 1 kHz: Ts/2 (hold) + 2 x group delay of one filter
fz = [999 1001];  zi = exp(-2j*pi*fz/Fa);
Hs = ones(size(zi));
for r = 1:size(sosAA,1)
    Hs = Hs .* (sosAA(r,1) + sosAA(r,2)*zi + sosAA(r,3)*zi.^2) ./ ...
               (1        + sosAA(r,5)*zi + sosAA(r,6)*zi.^2);
end
gd1 = -angle(Hs(2)/Hs(1)) / (2*pi*(fz(2)-fz(1))/Fa) / Fa;      % seconds
d_chain = 2*gd1 + 0.5/fs;
fprintf('Chain delay at 1 kHz (hold + 2 filters) = %.3f ms = %.2f samples\n', d_chain*1e3, d_chain*fs);
fprintf('Predicted peak position = %.2f samples\n', (tau(1)+d_chain)*fs);

%% Figure: h[n] with the analog paths
figure('Position',[100 80 1000 700]);
subplot(2,1,1);
stem(tau*1e3, a, 'r', 'Marker','none'); hold on;
stem(n/fs*1e3, h, 'b.', 'MarkerSize', 6);
xlabel('Time (ms)'); ylabel('Amplitude'); grid on; xlim([0 70]);
legend('analog paths a_i at \tau_i','h[n] (digital impulse response)');
title('Q25: h[n] and the analog paths, 0 to 70 ms');

subplot(2,1,2);
stem(tau*1e3, a, 'r', 'Marker','none'); hold on;
stem(n/fs*1e3, h, 'b', 'filled', 'MarkerSize', 4);
xline(tau(1)*1e3, '--k', 'direct path 1.458 ms');
plot(n_max/fs*1e3, h(i), 'ko', 'MarkerSize', 10);
xlabel('Time (ms)'); ylabel('Amplitude'); grid on; xlim([1 4.5]);
legend('analog paths','h[n]','','largest tap');
title('Zoom: direct path and the first early reflection');
exportgraphics(gcf, fullfile(figDir, 'q25_hn_paths.png'), 'Resolution', 150);

%% ===================== Q26 (Q26.m) =====================
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible

if ~exist('room_A.txt', 'file')
    error('Missing required file in current folder: room_A.txt');
end

Fa  = 192000;
fs  = 16000;
OSR = Fa / fs;
fp  = 7200;
fst = fs - fp;

[rec, ~] = design_lowpass('ellip', fp, fst, Fa);
[aa,  ~] = design_lowpass('ellip', fp, fst, Fa);

R  = load('room_A.txt');
hc = room_grid(R(:, 1), R(:, 2), Fa);

rng(0);
x = 0.25 * randn(2 * fs, 1);

P_withAA = struct('OSR', OSR, 'rec', rec, 'aa', aa, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);
P_noAA   = struct('OSR', OSR, 'rec', rec, 'aa', [], 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);

d_tmp = sound_system(x, hc, [], 0, P_withAA);
kroom = sqrt(mean(x.^2) * 10^(-0.6) / max(mean(d_tmp.^2), eps));
hc    = kroom * hc;

lengths = [1024, 2048];

fprintf('=== Q26: sound_system vs filter(h, 1, x) (White Noise) ===\n');
for idx = 1:numel(lengths)
    Nh  = lengths(idx);
    imp = [1; zeros(Nh - 1, 1)];

    h_withAA   = sound_system(imp, hc, [], 0, P_withAA);
    d_sys_with = sound_system(x, hc, [], 0, P_withAA);
    d_fir_with = filter(h_withAA, 1, x);
    diff_with  = 10 * log10(max(sum((d_sys_with - d_fir_with).^2) / sum(d_sys_with.^2), realmin));

    h_noAA   = sound_system(imp, hc, [], 0, P_noAA);
    d_sys_no = sound_system(x, hc, [], 0, P_noAA);
    d_fir_no = filter(h_noAA, 1, x);
    diff_no  = 10 * log10(max(sum((d_sys_no - d_fir_no).^2) / sum(d_sys_no.^2), realmin));

    fprintf('\nImpulse length N = %d taps:\n', Nh);
    fprintf('  With AA filter    : diff = %.2f dB (max |err| = %.2e)\n', diff_with, max(abs(d_sys_with - d_fir_with)));
    fprintf('  Without AA filter : diff = %.2f dB (max |err| = %.2e)\n', diff_no,   max(abs(d_sys_no - d_fir_no)));
end

figure('Name', 'Q26: Equivalent Channel Check', 'Position', [100 100 1000 420]);
subplot(1, 2, 1);
plot((0:299)/fs*1e3, d_sys_with(1:300), 'b', 'LineWidth', 1.2); hold on;
plot((0:299)/fs*1e3, d_fir_with(1:300), 'r--', 'LineWidth', 1.2);
xlabel('Time (ms)'); ylabel('Amplitude'); grid on;
legend('sound\_system', 'filter(h, 1, x)');
title('Q26: With AA Filter (First 300 Samples)');

subplot(1, 2, 2);
plot((0:299)/fs*1e3, d_sys_no(1:300), 'b', 'LineWidth', 1.2); hold on;
plot((0:299)/fs*1e3, d_fir_no(1:300), 'r--', 'LineWidth', 1.2);
xlabel('Time (ms)'); ylabel('Amplitude'); grid on;
legend('sound\_system', 'filter(h, 1, x)');
title('Q26: Without AA Filter (First 300 Samples)');
exportgraphics(gcf, fullfile(figDir, 'q26_channel_equivalence.png'), 'Resolution', 150);

%% ===================== Q27 (Q27.m) =====================
%% phase3_q27.m - Q27: DTFT of h[n] vs product of analog responses
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192e3; fs = 16e3; fp = 7.2e3; OSR = Fa/fs; Ts = 1/fs;
R = load('room_A.txt'); tau = R(:,1); a = R(:,2);
tauq = round(tau*Fa)/Fa;                         % delays as actually used on the grid

[sosAA,~] = design_lowpass('ellip', fp, fs-fp, Fa);  sosRec = sosAA;

%% Measured h[n] (digital impulse, no noise, no quantiser)
hc = accumarray(round(tau*Fa)+1, a);
N  = 1200;                                       % 75 ms
x  = [1; zeros(N-1,1)];
[xc,~,~] = dac_model(x, OSR, sosRec, Inf, 1);
mc = conv(xc, hc); mc = mc(1:N*OSR);
h  = adc_model(mc, OSR, sosAA, Inf, 1);

Nfft = 2^15;
f = (0:Nfft/2)'*fs/Nfft;                         % 0 ... fs/2
Hm = fft(h, Nfft); Hm = Hm(1:Nfft/2+1);

%% Analytical product, as asked: sinc(f Ts) e^{-j pi f Ts} Hrec Hc Haa
Hc  = @(f) Hc_eval(f, tauq, a);
Gc  = @(f) sincf(f*Ts).*exp(-1j*pi*f*Ts).*eval_sos(sosRec,f,Fa).*Hc(f).*eval_sos(sosAA,f,Fa);
Hana = Gc(f);

%% Refinement: fine-grid hold (exact for the simulation) + aliases of the sampler
Hz  = @(f) hold_grid(f, OSR, Fa);
Gg  = @(f) Hz(f).*eval_sos(sosRec,f,Fa).*Hc(f).*eval_sos(sosAA,f,Fa);
Hgrid = Gg(f);                                   % k = 0 term only, grid hold
Hfull = zeros(size(f));
for k = -3:3, Hfull = Hfull + Gg(f - k*fs); end  % DTFT = sum_k G(f - k fs)

%% Numbers
pb = f <= fp; hb = f > fp;
rel = @(H) max(abs(Hm-H)) ;
fprintf('Passband 0..fp : max|Hmeas-Hana| = %.4f (continuous hold), %.4f (grid hold), %.2e (grid hold + aliases)\n', ...
    max(abs(Hm(pb)-Hana(pb))), max(abs(Hm(pb)-Hgrid(pb))), max(abs(Hm(pb)-Hfull(pb))));
fprintf('fp..fs/2       : max|Hmeas-Hana| = %.4f (continuous hold), %.4f (grid hold), %.2e (grid hold + aliases)\n', ...
    max(abs(Hm(hb)-Hana(hb))), max(abs(Hm(hb)-Hgrid(hb))), max(abs(Hm(hb)-Hfull(hb))));

%% Plots
figure('Position',[100 60 1000 800]);
subplot(3,1,1);
plot(f/1e3, 20*log10(abs(Hm)+eps),'b','LineWidth',1.3); hold on;
plot(f/1e3, 20*log10(abs(Hana)+eps),'r--','LineWidth',1.2);
plot(f/1e3, 20*log10(abs(Hfull)+eps),'g:','LineWidth',1.5);
yl = ylim; plot([fp fp]/1e3, yl, ':k'); grid on; xlim([0 fs/2/1e3]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
legend('DTFT of h[n]','sinc e^{-j\pi f T_s} H_{rec}H_cH_{aa}','grid hold + aliases','Location','best');
title('Q27: magnitude');

subplot(3,1,2);
plot(f/1e3, angle(Hm.*conj(Hana)),'r','LineWidth',1.2); hold on;
plot(f/1e3, angle(Hm.*conj(Hfull)),'g','LineWidth',1.2); grid on; xlim([0 fs/2/1e3]);
xlabel('Frequency (kHz)'); ylabel('Phase difference (rad)');
legend('meas vs product','meas vs full model'); title('Q27: phase error (wrapped, no unwrap needed)');

subplot(3,1,3);
plot(f/1e3, 20*log10(abs(Hm-Hana)+eps),'r','LineWidth',1.2); hold on;
plot(f/1e3, 20*log10(abs(Hm-Hfull)+eps),'g','LineWidth',1.2); grid on; xlim([0 fs/2/1e3]);
xlabel('Frequency (kHz)'); ylabel('|error| (dB)');
legend('product (k=0, continuous hold)','full model (aliases + grid hold)'); title('Q27: absolute error');
exportgraphics(gcf, fullfile(figDir, 'q27_dtft_model.png'), 'Resolution', 150);

%% ===================== Q28 (Q28.m) =====================
%% phase3_q28.m - Q28: zeros of a 40-tap h[n], two-path room (1 ms)
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192e3; fs = 16e3; fp = 7.2e3; OSR = Fa/fs;
[sosAA,~] = design_lowpass('ellip', fp, fs-fp, Fa);  sosRec = sosAA;

%% Two paths, gains [1 0.7], 1 ms = 192 grid points = 16 samples
hc2 = zeros(193,1); hc2(1) = 1; hc2(193) = 0.7;

Nlong = 200; N = 40;
h = chain_h_q28(Nlong, hc2, sosRec, sosAA, OSR);     % long response (for the check)
h40 = h(1:N);                                    % the 40-tap channel

% Check: h[n] = g[n] + 0.7 g[n-16], g = single-path response
g = chain_h_q28(Nlong, [1; zeros(192,1)], sosRec, sosAA, OSR);
hchk = g + 0.7*[zeros(16,1); g(1:end-16)];
fprintf('Check h = g + 0.7 g[n-16]: max error = %.2e\n', max(abs(h-hchk)));

%% Zeros of the 40-tap FIR and comparison with the comb prediction
rz  = roots(h40);
r0  = 0.7^(1/16);                                % radius of the comb zeros
k   = 0:7;  zpred = r0*exp(1j*pi*(2*k+1)/16);    % z^16 = -0.7, upper half
fn  = (2*k+1)*500;                               % predicted notch frequencies (Hz)
fprintf('Predicted comb zeros: radius %.4f, f = %s Hz\n', r0, mat2str(fn));
fprintf('  f_pred(Hz)  nearest zero: f(Hz)   |z|     distance\n');
for i = 1:numel(k)
    [dmin, j] = min(abs(rz - zpred(i)));
    fprintf('  %8.0f     %12.1f   %8.4f   %.4f\n', fn(i), angle(rz(j))*fs/(2*pi), abs(rz(j)), dmin);
end

%% Notch depth in |H40|
Nfft = 8192; H40 = fft(h40, Nfft); f = (0:Nfft/2)'*fs/Nfft; Hm = abs(H40(1:Nfft/2+1));
fprintf('\nNotch depth: ideal |Hc| = 1-0.7 = 0.3 (%.1f dB); peak/notch ratio ideal = %.1f dB\n', ...
    20*log10(0.3), 20*log10(1.7/0.3));
for i = 1:numel(fn)
    w = abs(f-fn(i)) < 100; [mn,~] = min(Hm(w));
    fprintf('  notch near %5.0f Hz: min|H40| = %.3f\n', fn(i), mn);
end

%% Plots
figure('Position',[60 60 1250 420]);
th = linspace(0,2*pi,512);
subplot(1,3,1);
plot(cos(th),sin(th),'k--'); hold on;
plot(real(rz),imag(rz),'bo','LineWidth',1.2);
plot(real([zpred conj(zpred)]),imag([zpred conj(zpred)]),'rx','MarkerSize',9,'LineWidth',1.5);
axis equal; grid on; xlabel('Re(z)'); ylabel('Im(z)');
legend('unit circle','zeros of h_{40}','comb zeros 0.7^{1/16}e^{j(2k+1)\pi/16}','Location','best');
title('Q28: all zeros');

subplot(1,3,2);
plot(cos(th),sin(th),'k--'); hold on;
plot(real(rz),imag(rz),'bo','LineWidth',1.2);
plot(real([zpred conj(zpred)]),imag([zpred conj(zpred)]),'rx','MarkerSize',9,'LineWidth',1.5);
axis equal; grid on; xlim([-1.3 1.3]); ylim([-1.3 1.3]);
xlabel('Re(z)'); ylabel('Im(z)'); title('zoom around the unit circle');

subplot(1,3,3);
plot(f, 20*log10(Hm+eps),'b','LineWidth',1.2); hold on;
yl = ylim; for i = 1:numel(fn), plot([fn(i) fn(i)], yl, ':r'); end
grid on; xlim([0 fs/2]); xlabel('Frequency (Hz)'); ylabel('|H_{40}| (dB)');
title('|H_{40}| and predicted notches');
exportgraphics(gcf, fullfile(figDir, 'q28_zeros_notches.png'), 'Resolution', 150);

%% ===================== Q29 (Q29.m) =====================
%% phase3_q29.m - Q29: ERL = -20log10||h||, AGC invariance, sigma_v for ENR = 30 dB
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible
Fa = 192e3; fs = 16e3; fp = 7.2e3; OSR = Fa/fs; BD = 14; BA = 14;
[sosAA,~] = design_lowpass('ellip', fp, fs-fp, Fa); sosRec = sosAA;
R = load('room_A.txt'); tau = R(:,1); a = R(:,2);
hc0 = accumarray(round(tau*Fa)+1, a);

%% Phase 2 calibration
rng(0); M = 2*fs; x = 0.25*randn(M,1);
d0 = adc_model(fftfilt(hc0, dac_model(x,OSR,sosRec,Inf,1)), OSR, sosAA, Inf, 1);
kroom = sqrt(mean(x.^2)*10^(-0.6)/mean(d0.^2));  hc = kroom*hc0;
GD = agc_gain(x,0);
xcq = dac_model(x,OSR,sosRec,BD,GD);
GA = agc_gain(adc_model(fftfilt(hc,xcq),OSR,sosAA,Inf,1), 0);
fprintf('kroom = %.5f, GD = %.4f, GA = %.4f\n', kroom, GD, GA);

%% (a) h[n] and ERL = -20 log10 ||h||
N = 1200; ximp = [1; zeros(N-1,1)];
h = chain_h_q29(ximp, hc, sosRec, sosAA, OSR, 1, 1);
ERL_h = -20*log10(norm(h));
ERL_t = 10*log10(mean(x.^2)/mean(adc_model(fftfilt(hc,dac_model(x,OSR,sosRec,Inf,1)),OSR,sosAA,Inf,1).^2));
fprintf('ERL from ||h||: %.3f dB;  ERL from time-domain powers (white noise): %.3f dB\n', ERL_h, ERL_t);

%% (b) h unchanged by the AGC gains (gainless converters)
hG = chain_h_q29(ximp, hc, sosRec, sosAA, OSR, GD, GA);
fprintf('max|h(GD,GA) - h(1,1)| = %.2e  (should be ~0)\n', max(abs(hG-h)));

%% (c) sigma_v for ENR = 30 dB at the ADC output (training signal, rms 0.25)
Py  = 0.25^2 * norm(h)^2;                         % echo power at ADC output
Pv  = Py / 10^(30/10);                            % target noise power at ADC output
[Haa,~] = freqz(sosAA, 2^18);                     % w in [0,pi) on the fine grid
gn  = mean(abs(Haa).^2);                          % power gain of white fine-grid noise through AA
sigv = sqrt(Pv/gn);
fprintf('Py = %.5f, target Pv = %.3e, noise power gain of AA = %.4f\n', Py, Pv, gn);
fprintf('sigma_v (fine grid) = %.5f\n', sigv);

%% (d) Verify both levels on fresh white noise
rng(5); x2 = 0.25*randn(M,1); vf = sigv*randn(M*OSR,1);
% without quantisers
yc  = fftfilt(hc, dac_model(x2,OSR,sosRec,Inf,1));
y   = adc_model(yc,        OSR, sosAA, Inf, 1);
dn  = adc_model(yc + vf,   OSR, sosAA, Inf, 1);
fprintf('No quantisers : ERL = %.2f dB, ENR = %.2f dB\n', ...
        10*log10(mean(x2.^2)/mean(y.^2)), 10*log10(mean(y.^2)/mean((dn-y).^2)));
% full chain: AGC + 14-bit quantisers (noise + quantisation error = v[n])
[xc2,~,xq2] = dac_model(x2,OSR,sosRec,BD,GD);
dq  = adc_model(fftfilt(hc,xc2) + vf, OSR, sosAA, BA, GA);
yq  = filter(h,1,xq2);                            % echo of the samples really converted
fprintf('AGC+quantisers: ERL = %.2f dB, ENR = %.2f dB\n', ...
        10*log10(mean(x2.^2)/mean(yq.^2)), 10*log10(mean(yq.^2)/mean((dq-yq).^2)));

%% ===================== Q30 (Q30.m) =====================
clear;  % merged: 'close all; clc;' removed so earlier figures/output stay visible

if ~exist('room_A.txt', 'file')
    error('Missing required file in current folder: room_A.txt');
end

fs  = 16000;
fp  = 7200;
fst = fs - fp;
N   = 1024;
imp = [1; zeros(N - 1, 1)];

R   = load('room_A.txt');
tau = R(:, 1);
a   = R(:, 2);

Fa_ref  = 768000;
OSR_ref = Fa_ref / fs;
[sos_ref, ~] = design_lowpass('ellip', fp, fst, Fa_ref);
hc_ref = room_grid(tau, a, Fa_ref);
P_ref  = struct('OSR', OSR_ref, 'rec', sos_ref, 'aa', sos_ref, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);
h_ref  = sound_system(imp, hc_ref, [], 0, P_ref);

Fa_list = [64000, 96000, 192000, 384000];
err_dB  = zeros(size(Fa_list));
max_err = zeros(size(Fa_list));
h_all   = zeros(N, numel(Fa_list));

fprintf('=== Q30: Channel h[n] Convergence vs Analog Grid Rate Fa (ref: 768 kHz) ===\n');
fprintf('  Fa (kHz) |  OSR |  Delta (us) | Rel. Error (dB) | Max |h - h_ref|\n');
fprintf('  ---------|------|-------------|-----------------|----------------\n');

for k = 1:numel(Fa_list)
    Fa_k  = Fa_list(k);
    OSR_k = Fa_k / fs;
    [sos_k, ~] = design_lowpass('ellip', fp, fst, Fa_k);
    hc_k = room_grid(tau, a, Fa_k);
    P_k  = struct('OSR', OSR_k, 'rec', sos_k, 'aa', sos_k, 'BD', Inf, 'BA', Inf, 'GD', 1, 'GA', 1);

    h_k = sound_system(imp, hc_k, [], 0, P_k);
    h_all(:, k) = h_k;

    err_dB(k)  = 10 * log10(max(sum((h_k - h_ref).^2) / sum(h_ref.^2), realmin));
    max_err(k) = max(abs(h_k - h_ref));

    fprintf('  %8.0f | %4d | %11.2f | %15.2f | %14.3e\n', ...
        Fa_k / 1e3, OSR_k, 1e6 / Fa_k, err_dB(k), max_err(k));
end

figure('Name', 'Q30: Fine-Grid Convergence (OSR Justification)', 'Position', [100 90 1050 430]);
subplot(1, 2, 1);
plot(Fa_list / 1e3, err_dB, '-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
hold on;
xline(192, '--r', 'Baseline (192 kHz, OSR = 12)', 'LabelVerticalAlignment', 'bottom');
xlabel('Analog Grid Rate F_a (kHz)');
ylabel('Relative Error vs 768 kHz (dB)');
title('Q30: Relative Error of h[n] vs F_a');
xticks(Fa_list / 1e3);
grid on;

subplot(1, 2, 2);
nZoom = 20:55;
stem(nZoom - 1, h_ref(nZoom), 'k', 'LineWidth', 1.2, 'MarkerSize', 5); hold on;
plot(nZoom - 1, h_all(nZoom, 1), 'r--o', 'MarkerSize', 4);
plot(nZoom - 1, h_all(nZoom, 3), 'b-x', 'MarkerSize', 5, 'LineWidth', 1.1);
xlabel('Sample Index n (at f_s = 16 kHz)');
ylabel('h[n]');
title('Q30: Zoom Around Direct Path (n = 19..54)');
exportgraphics(gcf, fullfile(figDir, 'q30_grid_convergence.png'), 'Resolution', 150);
legend('Reference (768 kHz)', 'F_a = 64 kHz (OSR = 4)', 'Baseline 192 kHz (OSR = 12)', 'Location', 'best');
grid on;

%% ===================== Local Helper Functions =====================
% Duplicate helper functions from the original files are included once.
% sound_system: Q38 version (also returns xq; simplest of the duplicates)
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

% room_grid: one-line version from Q38_39_40.m (simplest duplicate)
function hc = room_grid(tau, a, Fa)
    hc = accumarray(round(tau(:) * Fa) + 1, a(:));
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

function s = sincf(x), s = ones(size(x)); m = x~=0; s(m) = sin(pi*x(m))./(pi*x(m)); end

function H = hold_grid(f, OSR, Fa)           % DTFT of OSR ones on the fine grid, DC gain 1
    H = ones(size(f)); d = sin(pi*f/Fa); m = abs(d) > 1e-12;
    H(m) = sin(pi*f(m)*OSR/Fa)./(OSR*d(m)).*exp(-1j*pi*f(m)*(OSR-1)/Fa);
end

function H = Hc_eval(f, tauq, a)             % chunked: avoids a 200 MB matrix
    H = zeros(size(f));
    for i = 1:2000:numel(f)
        idx = i:min(i+1999, numel(f));
        H(idx) = exp(-2j*pi*f(idx(:))*tauq(:).')*a(:);
    end
end

function H = eval_sos(sos, f, Fs)
    z = exp(-2j*pi*f/Fs); H = ones(size(f));
    for r = 1:size(sos,1)
        H = H.*(sos(r,1)+sos(r,2)*z+sos(r,3)*z.^2)./(1+sos(r,5)*z+sos(r,6)*z.^2);
    end
end

% chain_h from Q28.m, renamed (see header)
function h = chain_h_q28(N, hc, sosRec, sosAA, OSR)  % digital impulse through DAC-room-ADC
    x = [1; zeros(N-1,1)];
    [xc,~,~] = dac_model(x, OSR, sosRec, Inf, 1);
    mc = conv(xc, hc); mc = mc(1:N*OSR);
    h = adc_model(mc, OSR, sosAA, Inf, 1);
end

% chain_h from Q29.m, renamed (see header)
function h = chain_h_q29(x, hc, sosRec, sosAA, OSR, GD, GA)
    xc = dac_model(x, OSR, sosRec, Inf, GD);
    mc = conv(xc, hc); mc = mc(1:numel(x)*OSR);
    h  = adc_model(mc, OSR, sosAA, Inf, GA);
end

% agc_gain copied as-is from phase4/Q35_36.m (used by Q29; simplest duplicate)
function G = agc_gain(w, p)
    w = abs(w(:));
    K = length(w);
    k = ceil((1 - p) * K - 1e-9);
    k = min(max(k, 1), K);
    s = sort(w);
    G = 1 / s(k);
end
