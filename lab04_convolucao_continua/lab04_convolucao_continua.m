clear; clc; close all
u = @(t) double(t >= 0);
p = @(t) double(t >= -0.5 & t < 0.5);
r = @(t) max(t, 0);

%% Sinais
t = -7:0.005:7;
f = {u, p, r}; nome = 'upr';
d = [0 3 5; 0 3 -5; 0 3 -5];
figure
for i = 1:3
    subplot(1,3,i)
    plot(t, f{i}(t), t, f{i}(t-d(i,2)), t, f{i}(t-d(i,3))); grid on
    legend([nome(i) '(t)'], sprintf('%s(t%+d)', nome(i), -d(i,2)), sprintf('%s(t%+d)', nome(i), -d(i,3))); xlabel('t (s)')
end

%% Metodo grafico
a = 15;
x = @(t) exp(-a*max(t, 0)).*u(t);
h = @(t) sin(a*t).*u(t);
exata = @(t) (exp(-a*t) + sin(a*t) - cos(a*t))/(2*a);
tau = -0.3:0.0001:0.8;
ti = [0.05 0.2 0.4];
figure
for i = 1:3
    prod_ = x(tau).*h(ti(i) - tau);
    subplot(1,3,i)
    plot(tau, x(tau), tau, h(ti(i) - tau), tau, prod_, 'k'); grid on
    title(sprintf('t = %.2f s', ti(i))); xlabel('\tau (s)')
    fprintf('t = %.2f   area = %.5f   exata = %.5f\n', ti(i), trapz(tau, prod_), exata(ti(i)));
end
legend('x(\tau)', 'h(t-\tau)', 'produto')

%% Convolucao numerica
figure; hold on
for dt = [0.05 0.01 0.001]
    t = (0:round(2/dt)-1)*dt;
    y = conv(x(t), h(t))*dt;
    y = y(1:length(t));
    plot(t, y)
    trap = y - dt*(x(0)*h(t) + h(0)*x(t))/2;
    fprintf('dt = %.3f   erro = %.5f   erro com trapezio = %.1e\n', dt, max(abs(y - exata(t))), max(abs(trap - exata(t))));
end
plot(t, exata(t), 'k--'); grid on; xlim([0 1])
legend('dt = 0.05', 'dt = 0.01', 'dt = 0.001', 'exata'); xlabel('t (s)')

%% Propriedades
dt = 0.01;
t = (-1000:1000)*dt;
ty = (-2000:2000)*dt;
sx = p(t); sh = u(t) - u(t-5); sg = r(t);
xh = conv(sx, sh)*dt;
hx = conv(sh, sx)*dt;
xg = conv(sx, sg)*dt;
xhg = conv(sx, sh + sg)*dt;
fprintf('comutativa:   %.1e\n', max(abs(xh - hx)));
fprintf('distributiva: %.1e\n', max(abs(xhg - xh - xg)));
fprintf('area = %.3f   produto das areas = %.3f\n', sum(xh)*dt, sum(sx)*dt*sum(sh)*dt);
figure
subplot(1,2,1); plot(ty, xh, ty, hx, 'k--'); grid on; xlim([-2 8]); title('x*h = h*x')
subplot(1,2,2); plot(ty, xhg, ty, xh + xg, 'k--'); grid on; xlim([-2 9.5]); title('x*(h+g) = x*h + x*g')
