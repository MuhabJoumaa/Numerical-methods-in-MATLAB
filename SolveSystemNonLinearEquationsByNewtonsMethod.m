clc
clear
close all
syms x1 x2
eq1 = 2 * x1^2 - x1 * x2 - 5 * x1 + 1;
eq2 = x1 + 3 * log10(x1) - x2^2;
x0 = [3.5; 2.2];
x = x0;
epsilon = 1e-5;
error = [inf; inf];
iterations = 100;
i = 1;
while max(error) > epsilon && i < iterations
    F = [subs(eq1, [x1, x2], [x0(1), x0(2)]); subs(eq2, [x1, x2], [x0(1), x0(2)])];
    J = [diff(eq1, x1), diff(eq1, x2); diff(eq2, x1), diff(eq2, x2)];
    J = subs(J, [x1, x2], [x0(1), x0(2)]);
    x = x0 - inv(J) * F;
    fprintf('%d) x1 = %f, x2 = %f\n', i, double(x(1)), double(x(2)));
    if min(error) < 0.01
        x0 = x;
        fprintf('%s\n', 'Не сходится.');
        break;
    end
    error = abs(x - x0);
    disp(double(error));
    x0 = x;
    i = i + 1;
end
if i == iterations
    fprintf('%s\n', 'Не сходится.');
end
fprintf('Решение: x1 = %f, x2 = %f\n', double(x0(1)), double(x0(2)));