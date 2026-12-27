clear; clc; close all
sinc_ = @(x) (sin(pi*x) + (x == 0))./(pi*x + (x == 0));

%% Aliasing
fs = 10;
ta = (0:999)/fs;
for f = [3 4.5 7 9 13 21]
    A = abs(fft(cos(2*pi*f*ta)));
    [~, k] = max(A(1:501));
    fprintf('%4.1f Hz   formula = %.1f Hz   medido = %.1f Hz\n', f, abs(f - fs*round(f/fs)), (k-1)*fs/1000);
end
t = 0:0.001:1;
figure
plot(t, cos(2*pi*3*t), t, cos(2*pi*7*t), ta(1:11), cos(2*pi*3*ta(1:11)), 'ko'); grid on
legend('3 Hz', '7 Hz', 'amostras a 10 Hz'); xlabel('t (s)')

%% Copias do espectro
B = 5;
x = @(t) sinc_(B*t).^2;
X = @(f) max(1 - abs(f)/B, 0)/B;
f = linspace(-15, 15, 1201);
n = -2000:2000;
taxas = [15 8];
figure
for i = 1:2
    fs = taxas(i);
    Xs = real(exp(-2j*pi*f'*n/fs)*x(n/fs)')'/fs;
    dentro = abs(f) <= B;
    fprintf('fs = %2d Hz   erro entre 0 e 5 Hz = %.1f%% do pico\n', fs, 100*B*max(abs(Xs(dentro) - X(f(dentro)))));
    subplot(1,2,i); plot(f, Xs, f, X(f), 'k--'); grid on
    title(sprintf('fs = %d Hz', fs)); xlabel('f (Hz)')
end

%% Reconstrucao
t = linspace(-0.6, 0.6, 1201);
for fs = [8 12 15 30 60]
    n = -20*fs:20*fs;
    xa = x(n/fs);
    zoh = interp1(n/fs, xa, t + 1e-9, 'previous');
    reta = interp1(n/fs, xa, t);
    rec = zeros(size(t));
    for k = 1:length(n)
        rec = rec + xa(k)*sinc_(t*fs - n(k));
    end
    fprintf('fs = %2d Hz   erro: retentor = %.5f   reta = %.5f   sinc = %.5f\n', fs, max(abs(zoh - x(t))), max(abs(reta - x(t))), max(abs(rec - x(t))));
    if fs == 15
        figure
        subplot(1,3,1); plot(t, x(t), 'k', t, zoh); grid on; title('retentor')
        subplot(1,3,2); plot(t, x(t), 'k', t, reta); grid on; title('reta')
        subplot(1,3,3); plot(t, x(t), 'k', t, rec, '--'); grid on; title('sinc')
    end
end

%% Filtro anti-aliasing
fs = 16000; fator = 4;
t = (0:2*fs-1)/fs;
s = 0.4*sin(2*pi*500*t) + 0.4*sin(2*pi*3300*t);
sem = s(1:fator:end);
[b, a] = butter(8, 1600/(fs/2));
y = filtfilt(b, a, s);
com = y(1:fator:end);
N = length(sem);
F = (0:N-1)*(fs/fator)/N;
As = 2*abs(fft(sem))/N; Ac = 2*abs(fft(com))/N;
fprintf('sem filtro: 500 Hz = %.3f   700 Hz = %.3f\n', As(F == 500), As(F == 700));
fprintf('com filtro: 500 Hz = %.3f   700 Hz = %.3f\n', Ac(F == 500), Ac(F == 700));
figure
subplot(1,2,1); plot(F, As); grid on; xlim([0 2000]); title('sem filtro'); xlabel('f (Hz)')
subplot(1,2,2); plot(F, Ac); grid on; xlim([0 2000]); title('com filtro'); xlabel('f (Hz)')
sound(s, fs);         pause(2.5)
sound(sem, fs/fator); pause(2.5)
sound(com, fs/fator); pause(2.5)
