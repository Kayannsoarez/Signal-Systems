clear; clc; close all

%% Dados
d = dlmread('motor_equipe15.csv', ',', 1, 0);
t = d(:,1); u = d(:,2); y = d(:,3);
U = u(1); T = t(2) - t(1);
figure
plot(t, y, '.', t, u, 'k--'); grid on
legend('rotacao', 'potencia'); xlabel('t (s)')

modelo = @(q, t) q(1)*U*(1 - exp(-q(3)*q(2)*t).*(cos(q(2)*sqrt(1-q(3)^2)*t) + q(3)/sqrt(1-q(3)^2)*sin(q(2)*sqrt(1-q(3)^2)*t)));

%% Metodo 1: grafico
fim = mean(y(end-ceil(length(y)/5)+1:end));
[ymax, k] = max(y);
L = log(ymax/fim - 1);
xi = -L/sqrt(pi^2 + L^2);
q1 = [fim/U, pi/(t(k)*sqrt(1 - xi^2)), xi];
tr = interp1(y(1:k), t(1:k), 0.9*fim) - interp1(y(1:k), t(1:k), 0.1*fim);
fprintf('wn por 2.2/tr = %.3f rad/s\n', 2.2/tr);

%% Metodo 2: ajuste da curva
custo = @(q) sum((y - modelo(q, t)).^2);
q2 = fminsearch(custo, q1, optimset('TolX', 1e-9, 'TolFun', 1e-9, 'MaxFunEvals', 5000, 'MaxIter', 5000));

%% Metodo 3: minimos quadrados (ARX)
X = [y(2:end-1) y(1:end-2) u(2:end-1)];
th = X\y(3:end);
s = log(roots([1 -th(1) -th(2)]))/T;
q3 = [th(3)/(1 - th(1) - th(2)), abs(s(1)), -real(s(1))/abs(s(1))];

%% Comparacao
q = [q1; q2; q3];
nome = {'grafico', 'ajuste', 'ARX'};
figure
subplot(1,2,1); plot(t, y, 'k.'); hold on
for i = 1:3
    e = y - modelo(q(i,:), t);
    fprintf('%-8s K = %.4f   wn = %.3f   xi = %.4f   erro eficaz = %.4f\n', nome{i}, q(i,:), sqrt(mean(e.^2)));
    subplot(1,2,1); plot(t, modelo(q(i,:), t))
    subplot(1,2,2); plot(t, e); hold on
end
subplot(1,2,1); grid on; legend('dados', nome{:}); xlabel('t (s)')
subplot(1,2,2); grid on; title('erro'); xlabel('t (s)')

G = tf(q2(1)*q2(2)^2, [1 2*q2(3)*q2(2) q2(2)^2])
