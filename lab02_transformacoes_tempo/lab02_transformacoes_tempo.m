clear; clc; close all
u = @(t) double(t >= 0);

%% Exemplo: x(t/2 + 1)
x = @(t) u(t) - u(t-1) + (2-t).*(u(t-1) - u(t-2));
t = -3:0.001:3;
figure
plot(t, x(t), 'k--', t, x(t/2 + 1)); grid on
legend('x(t)', 'x(t/2 + 1)'); xlabel('t (s)')

%% Sinal do laboratorio
x = @(t) u(t-2) + u(t-3) - 2*u(t-4);
a = [-1 2 -2 -1 1/3 1/6];
b = [1 -1 4 -2 2 -2];
nome = {'x(-t+1)', 'x(2t-1)', 'x(-2t+4)', 'x(-t-2)', 'x((t+6)/3)', 'x(t/6-2)'};
faixa = [-4 5; -1 5; -1 5; -7 5; -1 7; 0 38];

figure
for i = 1:6
    t = linspace(faixa(i,1), faixa(i,2), 4001);
    subplot(2,3,i)
    plot(t, x(t), 'k--', t, x(a(i)*t + b(i))); grid on
    title(nome{i}); xlabel('t (s)')
end

%% Intervalo e area
t = -20:0.0001:60;
for i = 1:6
    y = x(a(i)*t + b(i));
    prev = sort(([2 4] - b(i))/a(i)) + 0;
    k = find(y > 0);
    fprintf('%-11s previsto: %5.1f a %5.1f   medido: %5.1f a %5.1f   area = %5.2f (3/|a| = %5.2f)\n', ...
        nome{i}, prev, t(k(1)), t(k(end)), trapz(t, y), 3/abs(a(i)));
end

%% Ordem das operacoes
t = -1:0.001:6;
figure
subplot(1,3,1); plot(t, x(2*t-1)); grid on; title('atrasa 1 e comprime')
subplot(1,3,2); plot(t, x(2*(t-0.5))); grid on; title('comprime e atrasa 1/2')
subplot(1,3,3); plot(t, x(2*(t-1))); grid on; title('comprime e atrasa 1 (errado)')
