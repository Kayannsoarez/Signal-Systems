clear; clc; close all

%% Filtro RC
tau = 0.1;
sis = tf(1, [tau 1]);
w_t = [1 3 10 30 100];
g = zeros(1,5); fi = zeros(1,5);
for i = 1:5
    w = w_t(i);
    t = linspace(0, 1.5 + 8*pi/w, 20001)';
    y = lsim(sis, sin(w*t), t);
    r = t >= 1.5;
    c = [sin(w*t(r)) cos(w*t(r))]\y(r);
    g(i) = norm(c); fi(i) = atan2(c(2), c(1))*180/pi;
    fprintf('w = %3d   ganho = %.4f (%.4f)   fase = %.2f (%.2f)\n', w, g(i), 1/sqrt(1 + (w*tau)^2), fi(i), -atan(w*tau)*180/pi);
end
w = logspace(-0.3, 2.5, 400);
H = 1./(1j*w*tau + 1);
figure
subplot(2,1,1); semilogx(w, 20*log10(abs(H)), w_t, 20*log10(g), 'o'); grid on; ylabel('dB')
subplot(2,1,2); semilogx(w, angle(H)*180/pi, w_t, fi, 'o'); grid on; ylabel('graus'); xlabel('\omega (rad/s)')

%% Segunda ordem
wn = 10;
w = logspace(0, 2, 20001);
xis = [0.1 0.3 0.5 0.707 1];
figure
for i = 1:5
    xi = xis(i);
    H = wn^2./((1j*w).^2 + 2*xi*wn*1j*w + wn^2);
    [Mr, k] = max(abs(H));
    corte = w(find(abs(H) >= 1/sqrt(2), 1, 'last'));
    if xi < 0.7
        fprintf('xi = %.3f   wr = %5.2f   Mr = %.3f   corte = %.2f rad/s\n', xi, w(k), Mr, corte);
    else
        fprintf('xi = %.3f   sem pico   corte = %.2f rad/s\n', xi, corte);
    end
    subplot(2,1,1); semilogx(w, 20*log10(abs(H))); hold on
    subplot(2,1,2); semilogx(w, unwrap(angle(H))*180/pi); hold on
end
subplot(2,1,1); grid on; ylabel('dB'); legend('0.1', '0.3', '0.5', '0.707', '1')
subplot(2,1,2); grid on; ylabel('graus'); xlabel('\omega (rad/s)')

%% Bode com retas
w = logspace(-2, 4, 1000);
s = 1j*w;
H = 10*(s + 10)./((s + 1).*(s + 100));
retas = -20*log10(max(w, 1)) + 20*log10(max(w/10, 1)) - 20*log10(max(w/100, 1));
fprintf('maior erro das retas = %.2f dB\n', max(abs(retas - 20*log10(abs(H)))));
figure
semilogx(w, 20*log10(abs(H)), w, retas, 'k--'); grid on
legend('H(s)', 'retas'); xlabel('\omega (rad/s)'); ylabel('dB')

%% Atraso de grupo: Butterworth e Bessel
ab = real(poly(exp(1j*pi*(5:2:11)/8)));
be = [1 10 45 105 105];
wc = fzero(@(w) abs(105/polyval(be, 1j*w)) - 1/sqrt(2), 2);
be = be.*wc.^(4:-1:0);
den = {ab, be}; nome = {'Butterworth', 'Bessel'};
w = linspace(0.001, 3, 3000);
t = linspace(0, 25, 2500);
figure
for i = 1:2
    a = den{i};
    H = a(end)./polyval(a, 1j*w);
    tg = -gradient(unwrap(angle(H)), w(2) - w(1));
    y = step(tf(a(end), a), t);
    fprintf('%-12s atraso ate 1 rad/s: %.2f a %.2f s   sobressinal = %.1f%%\n', nome{i}, min(tg(w <= 1)), max(tg(w <= 1)), 100*(max(y) - 1));
    subplot(1,3,1); plot(w, abs(H)); hold on
    subplot(1,3,2); plot(w, tg); hold on
    subplot(1,3,3); plot(t, y); hold on
end
subplot(1,3,1); grid on; title('modulo'); legend(nome)
subplot(1,3,2); grid on; title('atraso de grupo (s)')
subplot(1,3,3); grid on; title('degrau')

%% Pacote de ondas
w0 = 0.8;
t = linspace(0, 400, 40001);
p = exp(-((t - 150)/40).^2).*cos(w0*(t - 150));
y = lsim(tf(ab(end), ab), p, t);
env = @(x) abs(hilbert(x(:)))';
centro = @(x) sum(t.*env(x).^2)/sum(env(x).^2);
fprintf('atraso medido da envoltoria = %.2f s\n', centro(y) - centro(p));
figure
plot(t, p, 'k', t, y, t, env(p), 'k--', t, env(y), '--'); grid on
xlim([100 210]); legend('entrada', 'saida'); xlabel('t (s)')
