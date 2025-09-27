clc
clear
close all
syms x1 x2
eq1 = x1^3 - x2 + 2;
eq2 = log(x1) + sqrt(x2);
x0 = [3.5; 2.2];
x = x0;
epsilon = 1e-4;
error = [inf; inf];
iterations = 100;
i = 1;
while max(norm(error)) > epsilon && i < iterations
    F = [subs(eq1, [x1, x2], [x0(1), x0(2)]); subs(eq2, [x1, x2], [x0(1), x0(2)])];
    J = [diff(eq1, x1), diff(eq1, x2); diff(eq2, x1), diff(eq2, x2)];
    J = subs(J, [x1, x2], [x0(1), x0(2)]);
    x = x0 - inv(J) * F;
    error = norm(x - x0);
    x0 = x;
    i = i + 1;
end
if i == iterations
    fprintf('%s\n', 'Не сходится.');
end
fprintf('\nРешение: x1 = %f, x2 = %f\n', double(x0(1)), double(x0(2)));