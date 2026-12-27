clear; clc; close all

%% Sinal continuo
z = @(t) sin(0.5*pi*t) + cos(2*pi*t) + 1;
t = -1:0.001:1;
T0 = lcm(4, 1);
fprintf('T0 = %d s   z entre %.3f e %.3f\n', T0, min(z(t)), max(z(t)));

figure
subplot(1,2,1); plot(t, z(t)); grid on
title('z(t)'); xlabel('t (s)')
tl = -4:0.001:8;
subplot(1,2,2); plot(tl, z(tl)); grid on
title('z(t), tres periodos'); xlabel('t (s)')

%% Sinal discreto
Ts = 0.01;
n = -100:100;
W = [0.5*pi 2*pi]*Ts;
fprintf('seno:    %.5f rad/amostra   %.4f ciclos/amostra\n', W(1), W(1)/(2*pi));
fprintf('cosseno: %.5f rad/amostra   %.4f ciclos/amostra\n', W(2), W(2)/(2*pi));
fprintf('N0 = %d amostras\n', round(T0/Ts));

figure
stem(n, z(n*Ts)); grid on
title('z[n]'); xlabel('n')

%% Partes par e impar
zp = (z(t) + z(-t))/2;
zi = (z(t) - z(-t))/2;
fprintf('erro da soma = %.1e\n', max(abs(zp + zi - z(t))));
fprintf('energia: total = %.3f  par = %.3f  impar = %.3f\n', trapz(t, z(t).^2), trapz(t, zp.^2), trapz(t, zi.^2));

figure
plot(t, zp, t, zi, t, zp + zi, 'k--'); grid on
legend('par', 'impar', 'soma'); xlabel('t (s)')

%% Audio
[y, fs] = audioread('01_MULHERES.wav');
x = mean(y, 2);
N = length(x);
fprintf('fs = %d Hz   amostras = %d   canais = %d   duracao = %.1f s\n', fs, N, size(y, 2), N/fs);

figure
subplot(3,1,1); plot((0:N-1)/(fs/2), x); grid on; title('Lento'); xlim([0 60])
subplot(3,1,2); plot((0:N-1)/fs, x); grid on; title('Original'); xlim([0 60])
subplot(3,1,3); plot((0:N-1)/(2*fs), x); grid on; title('Rapido'); xlim([0 60]); xlabel('t (s)')

trecho = x(1:4*fs);
sound(trecho, fs);     pause(5)
sound(trecho, fs/2);   pause(9)
sound(trecho, 2*fs);   pause(3)

%% y[n] = x[an + b]
casos = [1.5 0; 0.5 0; -1 N-1; 1 -2*fs];
figure
for i = 1:4
    a = casos(i,1); b = casos(i,2);
    lim = sort([-b/a, (N-1-b)/a]);
    m = ceil(lim(1)):floor(lim(2));
    w = interp1(0:N-1, x, a*m + b);
    fprintf('a = %4.1f   b = %8d   inicio = %4.1f s   duracao = %4.1f s\n', a, b, abs(m(1))/fs, length(w)/fs);
    subplot(4,1,i); plot(m/fs, w); grid on
    xlim([0 60]); title(sprintf('a = %.1f, b = %d', a, b))
end
xlabel('t (s)')
