clc
clear
close all
syms tk
f = @(x1, x2) x1.^2 + 4 .* x2.^2 + x1 .* x2 + x1;
gradf = @(x1, x2) [2 * x1 + x2 + 1; 8 * x2 + x1];
x0 = [3; 1];
eps1 = 0.01;
eps2 = 0.105;
M = 50;
k = 0;
normgradf = norm(gradf(x0(1), x0(2)));
while (normgradf >= eps1 && k < M)
    xk = x0 - tk * gradf(x0(1), x0(2));
    phi_tk = f(xk(1), xk(2));
    d_phi_tk = diff(phi_tk, tk);
    t_k = solve(d_phi_tk' == 0, tk);
    xk = x0 - t_k * gradf(x0(1), x0(2));
    if (norm(xk - x0) < eps2 && abs(f(xk(1), xk(2)) - f(x0(1), x0(2))) < eps2)
        break;
    end
    x0 = xk;
    normgradf = norm(gradf(xk(1), xk(2)));
    k = k + 1;
end
fprintf('x* = (%f, %f)\nf(x*) = %f\nk = %d', double(xk(1)), double(xk(2)), double(f(xk(1), xk(2))), k);