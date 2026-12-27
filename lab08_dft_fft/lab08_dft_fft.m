clear; clc; close all

%% DFT pela definicao
N = 256;
x = randn(N, 1);
n = 0:N-1;
X = exp(-2j*pi*(n'*n)/N)*x;
fprintf('DFT x fft: %.1e\n', max(abs(X - fft(x))));

%% Senoide de 1 Hz
t = 0:0.001:1;
npts = [100 15 3];
figure
for i = 1:3
    ta = (0:npts(i)-1)/npts(i);
    subplot(1,3,i); plot(t, sin(2*pi*t), 'k', ta, sin(2*pi*ta), 'o'); grid on
    title(sprintf('%d pontos', npts(i))); xlabel('t (s)')
end

%% Soma de cinco senoides
freqs = [1 3 5 10 20];
taxas = [300 150 30];
figure
for i = 1:3
    fs = taxas(i);
    N = 6*fs;
    ta = (0:N-1)/fs;
    x = sum(sin(2*pi*freqs'*ta), 1);
    A = 2*abs(fft(x))/N;
    F = (0:N-1)*fs/N;
    subplot(2,3,i); plot(ta, x, '.-'); grid on; xlim([0 1]); title(sprintf('dt = 1/%d s', fs)); xlabel('t (s)')
    m = F <= fs/2;
    subplot(2,3,i+3); stem(F(m), A(m)); grid on; xlim([0 25]); xlabel('f (Hz)')
    k = find(A > 0.01 & m);
    fprintf('fs = %3d Hz   picos em: %s Hz\n', fs, num2str(F(k)));
end

%% Pulso retangular
N = 128;
t = ((0:N-1) - N/2)*2*pi/N;
pulso = double(abs(t) < pi/2 - 1e-9);
pulso(abs(abs(t) - pi/2) < 1e-9) = 0.5;
c = fft(ifftshift(pulso))/N;
k = 0:15;
exato = [0.5, abs(sin(k(2:end)*pi/2)./(k(2:end)*pi))];
fprintf('pulso: diferenca para a serie = %.4f\n', max(abs(abs(c(k+1)) - exato)));
c(abs(c) < 1e-6) = 0;
figure
subplot(1,2,1); stem(k, abs(c(k+1))); hold on; plot(k, exato, 'kx'); grid on; title('amplitude'); xlabel('k')
subplot(1,2,2); plot(k, abs(angle(c(k+1)))*180/pi, 'o'); grid on; title('fase (graus)'); xlabel('k')

%% Cossenos ponderados
t = linspace(-pi, pi, 1001);
soma = 0.5*ones(size(t));
figure
for k = 1:5
    termo = 2/(k*pi)*sin(k*pi/2)*cos(k*t);
    soma = soma + termo;
    subplot(1,3,1); plot(t, termo); hold on
    subplot(1,3,2); plot(t, soma); hold on
end
subplot(1,3,1); grid on; title('termos do pulso'); xlabel('t (s)')
subplot(1,3,2); grid on; title('soma acumulada'); xlabel('t (s)')
t4 = -4*pi:0.01:4*pi;
c = diag(10:15)*cos((0:5)'*t4);
subplot(1,3,3); plot(t4, c, 'k:', t4, sum(c, 1), 'r'); grid on; title('cossenos do roteiro'); xlabel('t (s)')
fprintf('pico da soma dos cossenos = %.0f\n', max(sum(c, 1)));

%% Dois tons com ruido
fs = 8000;
N = 2*fs;
t = (0:N-1)/fs;
F = (0:N-1)*fs/N;
tons = 3*sin(2*pi*1500*t) + sin(2*pi*2500*t);
r = randn(1, N);
r = r*sqrt(sum(tons.^2)/sum(r.^2));
A = 2*abs(fft(tons))/N;
Ar = 2*abs(fft(tons + r))/N;
fprintf('sem ruido: %.3f e %.3f   com ruido: %.3f e %.3f\n', A(F == 1500), A(F == 2500), Ar(F == 1500), Ar(F == 2500));
figure
subplot(2,2,1); plot(1000*t(1:64), tons(1:64), '.-'); grid on; title('sem ruido'); xlabel('t (ms)')
subplot(2,2,2); plot(F, A); grid on; xlim([0 4000]); xlabel('f (Hz)')
subplot(2,2,3); plot(1000*t(1:64), tons(1:64) + r(1:64), '.-'); grid on; title('SNR = 0 dB'); xlabel('t (ms)')
subplot(2,2,4); plot(F, Ar); grid on; xlim([0 4000]); xlabel('f (Hz)')

%% Resolucao: 440 Hz e 523.25 Hz
notas = @(N) 3*sin(2*pi*440*(0:N-1)/fs) + 3*sin(2*pi*523.25*(0:N-1)/fs);
tam = [32 256 4096];
Nz = 65536;
figure
for i = 1:3
    N = tam(i);
    subplot(1,3,i)
    plot((0:Nz-1)*fs/Nz, 2*abs(fft(notas(N), Nz))/N, 'k', (0:N-1)*fs/N, 2*abs(fft(notas(N)))/N, 'o'); grid on
    xlim([200 800]); title(sprintf('N = %d', N)); xlabel('f (Hz)')
end

%% Janela de Hann
N = 4096;
F = (0:N-1)*fs/N;
w = 0.5 - 0.5*cos(2*pi*(0:N-1)/N);
A1 = 20*log10(2*abs(fft(notas(N)))/N/3);
A2 = 20*log10(2*abs(fft(notas(N).*w))/sum(w)/3 + 1e-12);
longe = F > 1000 & F < 3000;
fprintf('vazamento: sem janela = %.1f dB   Hann = %.1f dB\n', max(A1(longe)), max(A2(longe)));
figure
plot(F, A1, F, A2); grid on; axis([0 1500 -140 5])
legend('sem janela', 'Hann'); xlabel('f (Hz)'); ylabel('dB')
