clear; clc; close all
M = 20000;
t = -pi + ((0:M-1) + 0.5)*2*pi/M;
pulso = double(abs(t) < pi/2);

%% Coeficientes
a0 = mean(pulso);
fprintf('a0 = %.4f\n', a0);
for n = 1:5
    an = 2*mean(pulso.*cos(n*t));
    bn = 2*mean(pulso.*sin(n*t));
    fprintf('n = %d   an = %7.4f (exato %7.4f)   bn = %7.4f\n', n, an, 2/(n*pi)*sin(n*pi/2), bn);
end

%% Sintese e efeito Gibbs
N = [1 5 21 41 101 161];
figure
for i = 1:6
    s = a0*ones(size(t));
    for n = 1:N(i)
        s = s + 2*mean(pulso.*cos(n*t))*cos(n*t);
    end
    fprintf('N = %3d   erro eficaz = %.4f   maximo = %.4f\n', N(i), sqrt(mean((s - pulso).^2)), max(s));
    subplot(2,3,i); plot(t, pulso, 'k', t, s); grid on
    title(sprintf('N = %d', N(i))); xlabel('t (s)')
end

%% Espectro
k = -9:9;
atrasado = double(t > -pi/4 & t < 3*pi/4);
c1 = zeros(size(k)); c2 = c1;
for i = 1:length(k)
    c1(i) = mean(pulso.*exp(-1j*k(i)*t));
    c2(i) = mean(atrasado.*exp(-1j*k(i)*t));
end
fprintf('atraso: diferenca maxima = %.1e\n', max(abs(c2 - c1.*exp(-1j*k*pi/4))));
figure
subplot(1,2,1); stem(k, abs(c1)); grid on; title('|ck|'); xlabel('k')
c1(abs(c1) < 1e-3) = 0; c2(abs(c2) < 1e-3) = 0;
subplot(1,2,2); plot(k, angle(c1)*180/pi, 'o', k, angle(c2)*180/pi, 's'); grid on
title('fase (graus)'); xlabel('k'); legend('centrado', 'atrasado')

%% Potencia
ondas = [2*pulso - 1; 1 - 2*abs(t)/pi; t/pi];
nome = {'quadrada', 'triangular', 'dente de serra'};
for i = 1:3
    P = mean(ondas(i,:).^2);
    pot = 0; k = 0;
    while pot < 0.99*P
        k = k + 1;
        pot = pot + 2*abs(mean(ondas(i,:).*exp(-1j*k*t)))^2;
    end
    fprintf('%-15s P = %.4f   harmonicos para 99%% = %d\n', nome{i}, P, k);
end

%% Pulso em um filtro RC
tau = 0.5;
y = zeros(size(t));
for k = -200:200
    y = y + mean(pulso.*exp(-1j*k*t))/(1 + 1j*k*tau)*exp(1j*k*t);
end
y = real(y);
tl = linspace(-pi, 11*pi, 30001);
ys = lsim(tf(1, [tau 1]), double(cos(tl) > 0), tl - tl(1));
fim = tl >= 9*pi;
fprintf('diferenca entre serie e lsim = %.4f\n', max(abs(interp1(t, y, tl(fim) - 10*pi, 'linear', 'extrap') - ys(fim)')));
figure
plot(t, pulso, 'k', t, y, tl(fim) - 10*pi, ys(fim), '--'); grid on
legend('entrada', 'serie', 'lsim'); xlabel('t (s)')
