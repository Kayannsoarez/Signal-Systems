clear; clc; close all
fs = 8000;
t = (0:2*fs-1)/fs;
tom = @(f, A, fase, t) A*sin(2*pi*f*t + fase*pi/180);

%% Senoide de 1000 Hz
tf = linspace(0, 0.005, 2000);
figure
subplot(1,2,1); ta = 0:1/8000:0.005;
plot(1000*tf, tom(1000, 0.2, 15, tf), 1000*ta, tom(1000, 0.2, 15, ta), 'o'); grid on
title('amostras a 8000 Hz'); xlabel('t (ms)')
subplot(1,2,2); ta = 0:1/2000:0.005;
plot(1000*tf, tom(1000, 0.2, 15, tf), 1000*ta, tom(1000, 0.2, 15, ta), 'o'); grid on
title('amostras a 2000 Hz'); xlabel('t (ms)')
sound(tom(1000, 0.2, 15, t), fs); pause(2.5)

%% Cancelamento
for fase = [0 90 170 179 180 181]
    s = (tom(440, 0.3, 0, t) + tom(440, 0.3, fase, t))/2;
    fprintf('fase %3d: amplitude = %.4f   formula = %.4f\n', fase, max(abs(s)), 0.3*abs(cosd(fase/2)));
end
sound((tom(440, 0.3, 0, t) + tom(440, 0.3, 90, t))/2, fs);  pause(2.5)
sound((tom(440, 0.3, 0, t) + tom(440, 0.3, 179, t))/2, fs); pause(2.5)

s = (tom(440, 0.3, 0, t) + tom(441, 0.3, 180, t))/2;
figure
subplot(1,2,1); plot(t, (tom(440, 0.3, 0, t) + tom(440, 0.3, 180, t))/2); grid on; ylim([-0.4 0.4]); title('440 + 440 Hz')
subplot(1,2,2); plot(t, s); grid on; ylim([-0.4 0.4]); title('440 + 441 Hz'); xlabel('t (s)')
sound(s, fs); pause(2.5)

%% Batimento
delta = [2 5 10];
figure
for i = 1:3
    s = 0.5*(tom(300, 1, 0, t) + tom(300 + delta(i), 1, 0, t))/2;
    subplot(1,3,i)
    plot(t, s, t, 0.5*abs(cos(pi*delta(i)*t)), 'k--'); grid on
    title(sprintf('300 + %d Hz', 300 + delta(i))); xlabel('t (s)')
end
sound(0.5*(tom(300, 1, 0, t) + tom(302, 1, 0, t))/2, fs); pause(2.5)
sound(0.5*(tom(300, 1, 0, t) + tom(330, 1, 0, t))/2, fs); pause(2.5)
sound([tom(1000, 0.4, 0, t)' tom(1010, 0.4, 0, t)'], fs); pause(2.5)

%% Harmonicos do violoncelo
f = [130.813 195.998 261.626 329.628 391.995];
cello = zeros(size(t));
for i = 1:5
    cello = cello + tom(f(i), 0.3/i, 0, t);
    fprintf('%.2f Hz   harmonico de C2 = %.2f Hz\n', f(i), (i+1)*65.406);
end
N = length(t);
F = 2*abs(fft(cello))/N;
figure
subplot(1,2,1); plot(1000*t, cello); grid on; xlim([0 60]); xlabel('t (ms)')
subplot(1,2,2); plot((0:N-1)*fs/N, F); grid on; xlim([0 500]); xlabel('f (Hz)')
sound(cello, fs); pause(2.5)

%% Sinais discretos elementares
d = @(n) double(n == 0);
u = @(n) double(n >= 0);
n = -5:5;
sinais = {d(n), d(n-2), u(n), u(n-2), n.*u(n), (n-2).*u(n-2)};
nome = {'d[n]', 'd[n-2]', 'u[n]', 'u[n-2]', 'n u[n]', '(n-2) u[n-2]'};
figure
for i = 1:6
    subplot(2,3,i); stem(n, sinais{i}); grid on; title(nome{i}); xlabel('n')
end

%% Exponenciais
n1 = -5:30; n2 = -5:40;
c = exp(12j*n2).*u(n2);
figure
subplot(2,2,1); stem(n1, 0.9.^n1.*u(n1)); grid on; title('0.9^n u[n]')
subplot(2,2,2); stem(n1, 0.9.^(n1-3).*u(n1-3)); grid on; title('0.9^{n-3} u[n-3]')
subplot(2,2,3); stem(n2, real(c)); grid on; title('Re e^{j12n} u[n]')
subplot(2,2,4); stem(n2, imag(c)); grid on; title('Im e^{j12n} u[n]')

%% Soma de senoides
x = @(n) 4*cos(0.1*pi*n + pi/3) + 3*sin(0.3*pi*n + pi);
n = -20:20;
N0 = 1;
while max(abs(x(n + N0) - x(n))) > 1e-9
    N0 = N0 + 1;
end
fprintf('periodo = %d amostras\n', N0);
figure
stem(n, x(n)); grid on; xlabel('n'); title('x[n]')
