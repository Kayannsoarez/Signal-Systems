clear; clc; close all

%% Pares de transformadas
dt = 0.002;
t = ((0:9999) - 5000 + 0.5)*dt;
f = linspace(-6, 6, 601);
E = exp(-2j*pi*f'*t);
sinc_ = @(x) (sin(pi*x) + (x == 0))./(pi*x + (x == 0));
pulso = @(t) double(abs(t) < 0.5);
expo = @(t) exp(-2*max(t, 0)).*(t >= 0);
gauss = @(t) exp(-pi*t.^2);
x = {pulso(t), expo(t), gauss(t)};
X = {sinc_(f), 1./(2 + 2j*pi*f), exp(-pi*f.^2)};
nome = {'pulso', 'exponencial', 'gaussiana'};
figure
for i = 1:3
    Xn = (E*x{i}.'*dt).';
    fprintf('%-12s erro = %.1e\n', nome{i}, max(abs(Xn - X{i})));
    subplot(2,3,i); plot(t, x{i}); grid on; xlim([-3 3]); title(nome{i}); xlabel('t (s)')
    subplot(2,3,i+3); plot(f, abs(Xn), f, abs(X{i}), 'k--'); grid on; xlabel('f (Hz)')
end

%% Propriedades
G = @(f) exp(-pi*f.^2);
TF = @(x) (E*x.'*dt).';
fprintf('atraso    %.1e\n', max(abs(TF(gauss(t-1)) - G(f).*exp(-2j*pi*f))));
fprintf('escala    %.1e\n', max(abs(TF(gauss(2*t)) - G(f/2)/2)));
fprintf('modulacao %.1e\n', max(abs(TF(gauss(t).*cos(6*pi*t)) - (G(f-3) + G(f+3))/2)));
fprintf('derivada  %.1e\n', max(abs(TF(-2*pi*t.*gauss(t)) - 2j*pi*f.*G(f))));

%% Audio com ruido
fs = 8000;
notas = [329.63 329.63 349.23 392 392 349.23 329.63 329.63];
tn = (0:0.4*fs-1)/fs;
env = min(tn/0.02, 1).*exp(-4*tn).*min((0.4 - tn)/0.02, 1);
limpo = [];
for f0 = notas
    s = 0;
    for h = 1:4
        s = s + sin(2*pi*h*f0*tn)/h;
    end
    limpo = [limpo, 0.3*env.*s];
end
N = length(limpo);
ta = (0:N-1)/fs;
sujo = limpo + 0.2*sin(2*pi*60*ta) + 0.2*sin(2*pi*3000*ta);
snr_ = @(y) 10*log10(sum(limpo.^2)/sum((y - limpo).^2));

%% Filtros
F = (0:N-1)*fs/N;
F = min(F, fs - F);
ideal = real(ifft(fft(sujo).*(F >= 200 & F <= 2000)));
[b, a] = butter(4, [200 2000]/(fs/2));
bw = filtfilt(b, a, sujo);
fprintf('SNR: sem filtro = %.1f dB   ideal = %.1f dB   Butterworth = %.1f dB\n', snr_(sujo), snr_(ideal), snr_(bw));
figure
subplot(2,2,1); semilogy(F, 2*abs(fft(limpo))/N); grid on; ylim([1e-6 1]); title('limpo'); xlabel('f (Hz)')
subplot(2,2,2); semilogy(F, 2*abs(fft(sujo))/N); grid on; ylim([1e-6 1]); title('com ruido'); xlabel('f (Hz)')
subplot(2,2,3); semilogy(F, 2*abs(fft(bw))/N); grid on; ylim([1e-6 1]); title('filtrado'); xlabel('f (Hz)')
subplot(2,2,4); plot(ta, sujo, 'k', ta, limpo, ta, bw, '--'); grid on; xlim([0.44 0.46])
legend('com ruido', 'limpo', 'filtrado'); xlabel('t (s)')
sound(limpo, fs); pause(4)
sound(sujo, fs);  pause(4)
sound(bw, fs);    pause(4)

%% Resposta ao impulso dos filtros
N = fs;
d = zeros(1, N); d(N/2+1) = 1;
F = (0:N-1)*fs/N; F = min(F, fs - F);
hi = real(ifft(fft(d).*(F >= 200 & F <= 2000)));
hb = filter(b, a, d);
fprintf('energia antes do impulso: ideal = %.1f%%   Butterworth = %.1f%%\n', 100*sum(hi(1:N/2).^2)/sum(hi.^2), 100*sum(hb(1:N/2).^2)/sum(hb.^2));
tm = ((0:N-1) - N/2)/fs*1000;
figure
subplot(1,2,1); plot(tm, hi); grid on; xlim([-20 20]); title('ideal'); xlabel('t (ms)')
subplot(1,2,2); plot(tm, hb); grid on; xlim([-20 20]); title('Butterworth'); xlabel('t (ms)')
