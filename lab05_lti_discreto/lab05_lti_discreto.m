clear; clc; close all

%% Convolucao discreta
x = [1 2 0 -1];
h = [1 0.6 0.3];
y = zeros(1, length(x) + length(h) - 1);
for k = 1:length(x)
    y(k:k+length(h)-1) = y(k:k+length(h)-1) + x(k)*h;
end
disp([y; conv(x, h)])
figure
stem(0:length(y)-1, y); grid on; xlabel('n'); title('x[n]*h[n]')

%% FIR e IIR
n = 0:29;
d = double(n == 0);
fir = filter(ones(1,5)/5, 1, d);
iir = filter(0.2, [1 -0.8], d);
fprintf('erro do IIR: %.1e\n', max(abs(iir - 0.2*0.8.^n)));
figure
subplot(1,2,1); stem(n, fir); grid on; title('FIR'); xlabel('n')
subplot(1,2,2); stem(n, iir); grid on; title('IIR'); xlabel('n')

%% Estabilidade
a = [0.8 1 1.1];
figure
for i = 1:3
    subplot(1,3,i); stem(n, filter(1, [1 -a(i)], d)); grid on
    title(sprintf('a = %.1f', a(i))); xlabel('n')
end

%% Circuito RC
R = 10e3; C = 10e-6; V = 5;
tau = R*C;
v = @(t) V*(1 - exp(-t/tau));
for Ts = [0.05 0.02 0.01 0.001]
    t = (0:round(0.6/Ts))*Ts;
    alfa = exp(-Ts/tau);
    euler = zeros(size(t)); exato = zeros(size(t));
    for k = 2:length(t)
        euler(k) = (tau*euler(k-1) + Ts*V)/(tau + Ts);
        exato(k) = alfa*exato(k-1) + (1 - alfa)*V;
    end
    fprintf('Ts = %2.0f ms   erro Euler = %.4f V   erro exato = %.1e V\n', 1000*Ts, max(abs(euler - v(t))), max(abs(exato - v(t))));
    if Ts == 0.05
        figure
        tc = 0:0.001:0.6;
        plot(tc, v(tc), 'k', t, euler, 's', t, exato, 'o'); grid on
        legend('continua', 'Euler', 'exato'); xlabel('t (s)'); ylabel('V')
    end
end

%% Massa-mola
m = 1; c = 2; k = 100; F = 10;
sis = tf(1, [m c k]);
Ts = [0.002 0.01 0.03];
wn = sqrt(k/m); xi = c/(2*sqrt(k*m)); wd = wn*sqrt(1 - xi^2);
desloc = @(t) F/k*(1 - exp(-xi*wn*t).*(cos(wd*t) + xi/sqrt(1-xi^2)*sin(wd*t)));
figure
for i = 1:3
    T = Ts(i);
    t = (0:round(3/T))*T;
    ae = [1, -(2 - c*T/m), 1 - c*T/m + k*T^2/m];
    euler = filter([0 0 T^2/m], ae, F*ones(size(t)));
    [bz, az] = tfdata(c2d(sis, T, 'zoh'), 'v');
    exato = filter(bz, az, F*ones(size(t)));
    fprintf('Ts = %2.0f ms   polo Euler = %.4f   erro Euler = %.3g cm   polo exato = %.4f   erro exato = %.1e cm\n', ...
        1000*T, max(abs(roots(ae))), 100*max(abs(euler - desloc(t))), max(abs(roots(az))), 100*max(abs(exato - desloc(t))));
    subplot(1,3,i)
    plot(t, 100*desloc(t), 'k', t, 100*euler, t, 100*exato, '--'); grid on
    title(sprintf('Ts = %.0f ms', 1000*T)); xlabel('t (s)'); ylabel('x (cm)')
end
legend('continua', 'Euler', 'exato')
