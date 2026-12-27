clear; clc; close all

%% Parametros
Ra = 1; Kb = 0.01; K = 0.01; J = 0.01; b = 0.1;
Km = K/(Ra*b + K*Kb);
Tm = Ra*J/(Ra*b + K*Kb);
fprintf('Km = %.4f   Tm = %.4f s\n', Km, Tm);
Las = [0.005 0.5];
t = (0:0.001:3)';

%% Velocidade, corrente e posicao com degrau de 1 V
figure
for i = 1:2
    La = Las(i);
    den = [J*La, Ra*J + La*b, Ra*b + K*Kb];
    wn = sqrt(den(3)/den(1));
    fprintf('La = %.3f H   polos = %.2f e %.2f   wn = %.2f   xi = %.2f\n', La, roots(den), wn, den(2)/den(1)/(2*wn));
    [r, p] = residue(K, [den 0]);
    fprintf('   w(t): '); fprintf('%+.5f e^(%.2ft)  ', [r p]'); fprintf('\n');
    [r, p] = residue([J b], [den 0]);
    fprintf('   i(t): '); fprintf('%+.5f e^(%.2ft)  ', [r p]'); fprintf('\n');
    w = step(tf(K, den), t);
    ia = step(tf([J b], den), t);
    th = step(tf(K, [den 0]), t);
    fprintf('   erro sem La = %.1f%%   posicao em 3 s = %.4f rad\n', 100*max(abs(w - Km*(1 - exp(-t/Tm))))/Km, th(end));
    subplot(1,3,1); plot(t, w); hold on
    subplot(1,3,2); plot(t, ia); hold on
    subplot(1,3,3); plot(t, th); hold on
end

%% Modelo sem La
subplot(1,3,1); plot(t, step(tf(Km, [Tm 1]), t), 'k--'); grid on
title('velocidade (rad/s)'); xlabel('t (s)'); legend('La = 0.005', 'La = 0.5', 'sem La')
subplot(1,3,2); grid on; title('corrente (A)'); xlabel('t (s)')
subplot(1,3,3); plot(t, step(tf(Km, [Tm 1 0]), t), 'k--'); grid on
title('posicao (rad)'); xlabel('t (s)')

%% Entrada em corrente
Kc = K/b;
Tmec = J/b;
figure
subplot(1,2,1); plot(t, step(tf(Kc, [Tmec 1]), t)); grid on; xlim([0 0.6]); title('velocidade, degrau de 1 A'); xlabel('t (s)')
subplot(1,2,2); plot(t, step(tf(Kc, [Tmec 1 0]), t)); grid on; title('posicao, degrau de 1 A'); xlabel('t (s)')
