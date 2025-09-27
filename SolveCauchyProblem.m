clc
clear
close all
odefun = @(x, y, z) [z; 4 * x * y - (4 * x^2 - 2) * y];
x0 = 0;
x1 = 1;
y0 = 1;
z0 = 1;
h = 0.1;
N = round((x1 - x0) / h);
x = zeros(N + 1, 1);
y = zeros(N + 1, 1);
z = zeros(N + 1, 1);
x(1) = x0;
y(1) = y0;
z(1) = z0;
for i = 1:N
    k1 = h * odefun(x(i), y(i), z(i));
    k2 = h * odefun(x(i) + 0.5 * h, y(i) + 0.5 * k1(1), z(i) + 0.5 * k1(2));
    k3 = h * odefun(x(i) + 0.5 * h, y(i) + 0.5 * k2(1), z(i) + 0.5 * k2(2));
    k4 = h * odefun(x(i) + h, y(i) + k3(1), z(i) + k3(2));
    x(i + 1) = x(i) + h;
    y(i + 1) = y(i) + (1 / 6) * (k1(1) + 2 * k2(1) + 2 * k3(1) + k4(1));
    z(i + 1) = z(i) + (1 / 6) * (k1(2) + 2 * k2(2) + 2 * k3(2) + k4(2));
end
subplot(2, 1, 1);
plot(x, y);
xlabel('x');
ylabel('y');
title('Численное решение методом Рунге-Кутты');
grid on;
f = @(x) (1 + x) .* exp(x.^2);
x2 = linspace(x0, x1, 100);
y2 = f(x2);
subplot(2, 1, 2);
plot(x2, y2);
xlabel('x');
ylabel('y');
title('Точное решение');
grid on;
sgtitle('Решение задачи Коши');