clc
clear
close all
syms tk
f = @(x1, x2) x1.^2 + 4 .* x2.^2 + x1 .* x2 + x1;
gradf = @(x1, x2) [2 * x1 + x2 + 1; 8 .* x2 + x1];
x0 = [3; 1];
x_k = [];
x_k(end + 1, :) = x0;
d0 = -gradf(x0(1), x0(2));
dk = d0;
eps1 = 0.01;
eps2 = 0.105;
M = 50;
k = 0;
normgradf = norm(gradf(x0(1), x0(2)));
while (normgradf >= eps1 && k < M)
    if (k >= 1)
        betta_k = norm(gradf(x_k(end, 1), x_k(end, 2))).^2 / norm(gradf(x_k(end - 1, 1), x_k(end - 1, 2))).^2;
        dk = -gradf(x_k(end, 1), x_k(end, 2)) + betta_k * d0;
    end
    xk = x0 + tk * dk;
    phi_tk = f(xk(1), xk(2));
    d_phi_tk = diff(phi_tk, tk);
    t_k = solve(d_phi_tk' == 0, tk);
    xk = x0 + t_k * dk;
    x_k(end + 1, :) = xk;
    %display(double(norm(xk - x0)));
    %display(double(abs(f(xk(1), xk(2)) - f(x0(1), x0(2)))));
    if (norm(xk - x0) < eps2 && abs(f(xk(1), xk(2)) - f(x0(1), x0(2))) < eps2)
        break;
    end
    normgradf = norm(gradf(xk(1), xk(2)));
    display(double(normgradf));
    x0 = xk;
    k = k + 1;
end
fprintf('x* = (%f, %f)\nf(x*) = %f\nk = %d', double(xk(1)), double(xk(2)), double(f(xk(1), xk(2))), k);