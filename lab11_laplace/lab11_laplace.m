clear; clc; close all

%% Pares de transformadas em s = 3
a = 1; w = 2; s = 3;
t = 0:0.0001:30;
f = {t, (1-exp(-a*t))/a, sinh(a*t), t.^2, cos(w*t), exp(-a*t).*sin(w*t), exp(-a*t), t.*exp(-a*t), exp(-a*t).*cos(w*t)};
F = [1/s^2, 1/(s*(s+a)), a/(s^2-a^2), 2/s^3, s/(s^2+w^2), w/((s+a)^2+w^2), 1/(s+a), 1/(s+a)^2, (s+a)/((s+a)^2+w^2)];
for i = 1:9
    fprintf('par %d: tabela = %.4f   integral = %.4f\n', i, F(i), trapz(t, f{i}.*exp(-s*t)));
end

nome = {'t', '(1-e^{-at})/a', 'senh(at)', 't^2', 'cos(wt)', 'e^{-at}sen(wt)', 'e^{-at}', 't e^{-at}', 'e^{-at}cos(wt)'};
k = 1:100:80001;
figure
for i = 1:9
    subplot(3,3,i); plot(t(k), f{i}(k)); grid on; title(nome{i}); xlabel('t (s)')
end
subplot(3,3,3); xlim([0 3]); ylim([0 10])

%% H(s) = 1/((s+1)(s+2))
t = (0:0.01:12)';
h = impulse(tf(1, [1 3 2]), t);
fprintf('erro da resposta ao impulso = %.1e\n', max(abs(h - exp(-t) + exp(-2*t))));
figure
plot(t, h, t, exp(-t) - exp(-2*t), 'k--'); grid on
legend('impulse', 'formula'); xlabel('t (s)')

%% G(s) = (s+1)/(s^2+5s+6)
num = [1 1]; den = [1 5 6];
[r, p] = residue(num, den)
[r, p] = residue(num, [den 0])
G = tf(num, den);
t = (0:0.005:10)';
yi = impulse(G, t); yd = step(G, t); ys = lsim(G, sin(2*t), t);
fprintf('amplitude em regime = %.4f   |G(j2)| = %.4f\n', max(abs(ys(t > 6))), abs(polyval(num, 2j)/polyval(den, 2j)));
figure
subplot(1,3,1); plot(t, yi); grid on; title('impulso'); xlabel('t (s)')
subplot(1,3,2); plot(t, yd); grid on; title('degrau'); xlabel('t (s)')
subplot(1,3,3); plot(t, ys); grid on; title('sen(2t)'); xlabel('t (s)')

%% Sistema de 8a ordem
num = [2 0 1 -3 1 4];
den = [5 2 -1 -3 5 2 -4 2 -1];
z = roots(num);
[r, p] = residue(num, den)
fprintf('polos no semiplano direito: %d\n', sum(real(p) > 0));
t = 0:0.005:20;
g = zeros(size(t));
for i = 1:length(p)
    g = g + r(i)*exp(p(i)*t);
end
g = real(g);
fprintf('g(20) = %.4g\n', g(end));
figure
subplot(1,2,1); plot(real(p), imag(p), 'x', real(z), imag(z), 'o'); grid on
legend('polos', 'zeros'); xlabel('Re'); ylabel('Im')
subplot(1,2,2); plot(t, g); grid on; title('g(t)'); xlabel('t (s)')

%% Resposta de estado zero
H = tf(1, [1 5 5]);
t = (0:0.001:8)';
u = (1-t).*(t < 1) + (t-2).*(t >= 1 & t < 2) - (t >= 2 & t < 3);
y = lsim(H, u, t);
[ymax, i] = max(y); [ymin, j] = min(y);
fprintf('maximo = %.4f em %.2f s   minimo = %.4f em %.2f s\n', ymax, t(i), ymin, t(j));
figure
plot(t, u, 'k', t, 5*y); grid on
legend('u(t)', '5 y(t)'); xlabel('t (s)')
