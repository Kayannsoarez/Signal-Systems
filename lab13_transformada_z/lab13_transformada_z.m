clear; clc; close all
n = 0:24;
d = double(n == 0);
th = linspace(0, 2*pi, 200);

%% Regiao de convergencia
a = 0.8;
for z = [1 0.6]
    fprintf('z = %.1f   z/(z-a) = %g\n', z, z/(z-a));
    for N = [10 50 200]
        fprintf('   N = %3d   direita = %10.4g   esquerda = %10.4g\n', N, sum((a/z).^(0:N-1)), -sum((a/z).^(-N:-1)));
    end
end

%% Polos e resposta ao impulso
polos = {0.8, -0.8, 1.1, 0.9*exp([1j -1j]*pi/4), exp([1j -1j]*pi/4)};
nome = {'0.8', '-0.8', '1.1', '0.9 e 45 graus', '1 e 45 graus'};
figure
subplot(2,3,1); plot(cos(th), sin(th), 'k'); hold on; grid on; axis equal; title('plano z')
for i = 1:5
    subplot(2,3,1); plot(real(polos{i}), imag(polos{i}), 'x')
    subplot(2,3,i+1); stem(n, filter(1, real(poly(polos{i})), d)); grid on
    title(nome{i}); xlabel('n')
end

%% Transformada inversa
b = [1 0.5]; a = [1 -1.1 0.24];
p = roots(a);
r = [(1 + 0.5/p(1))/(1 - p(2)/p(1)); (1 + 0.5/p(2))/(1 - p(1)/p(2))];
h1 = r(1)*p(1).^n + r(2)*p(2).^n;
h2 = filter(b, a, d);
h3 = deconv([b zeros(1, length(n))], a);
fprintf('h[n] = %.2f (%.1f)^n + %.2f (%.1f)^n\n', r(1), p(1), r(2), p(2));
fprintf('fracoes x filter = %.1e   divisao x filter = %.1e\n', max(abs(h1 - h2)), max(abs(h3(1:length(n)) - h2)));
figure
stem(n, h2); grid on; title('h[n]'); xlabel('n')

%% Condicao inicial: y[n] = 0.5y[n-1] + u[n], y[-1] = 4
y = zeros(1, 12);
ant = 4;
for k = 1:12
    y(k) = 0.5*ant + 1;
    ant = y(k);
end
fprintf('erro para 2 + 0.5^n = %.1e\n', max(abs(y - 2 - 0.5.^(0:11))));

%% Filtro de 60 Hz
fs = 500; rho = 0.97;
z0 = exp([1j -1j]*2*pi*60/fs);
b = real(poly(z0)); a = real(poly(rho*z0));
b = b*sum(a)/sum(b);
f = linspace(0, fs/2, 25001);
z = exp(2j*pi*f/fs);
H = abs(polyval(b, z)./polyval(a, z));
fprintf('ganho em 2, 9, 50, 60 e 70 Hz: %s\n', sprintf('%.4f  ', interp1(f, H, [2 9 50 60 70])));
corte = f(H < 1/sqrt(2));
fprintf('faixa rejeitada: %.1f a %.1f Hz\n', corte(1), corte(end));
t = (0:fs-1)/fs;
limpo = sin(2*pi*2*t) + 0.4*sin(2*pi*9*t);
sujo = limpo + 0.8*sin(2*pi*60*t);
y = filter(b, a, sujo);
fprintf('erro eficaz depois de 0.5 s: antes = %.3f   depois = %.3f\n', sqrt(mean((sujo(t > 0.5) - limpo(t > 0.5)).^2)), sqrt(mean((y(t > 0.5) - limpo(t > 0.5)).^2)));
figure
subplot(1,3,1); plot(cos(th), sin(th), 'k', real(z0), imag(z0), 'o', rho*real(z0), rho*imag(z0), 'x'); grid on; axis equal; title('plano z')
subplot(1,3,2); plot(f, H); grid on; title('ganho'); xlabel('f (Hz)')
subplot(1,3,3); plot(t, sujo, 'k', t, y, t, limpo, '--'); grid on; legend('com 60 Hz', 'filtrado', 'original'); xlabel('t (s)')

%% Polos em s e em z
Ts = 0.01;
ps = roots([1 2 100]);
sz = c2d(tf(1, [1 2 100]), Ts, 'zoh');
disp([exp(ps*Ts) pole(sz)])
