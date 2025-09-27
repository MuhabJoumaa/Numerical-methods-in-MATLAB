clc
clear
close all
syms x1 x2
f = @(x1, x2) x1.^2 + 4 .* x2.^2 + x1 .* x2 + x1;
gradf = @(x1, x2) [2 * x1 + x2 + 1; 8 * x2 + x1];
x0 = [3; 1];
eps1 = 0.01;
eps2 = 0.105;
M = 50;
k = 0;
normgradf = norm(gradf(x0(1), x0(2)));
f_sym = sym(f);
dfdx = diff(f_sym, x1);
dfdy = diff(f_sym, x2);
d2fdx2 = diff(dfdx, x1);
d2fdy2 = diff(dfdy, x2);
d2fdxy = diff(dfdx, x2);
H = [d2fdx2, d2fdxy; d2fdxy, d2fdy2];
while (normgradf >= eps1 && k < M)
    H = double(subs(H, [x1, x2], [x0(1), x0(2)]));
    a = H(1);
    b = H(2);
    c = H(3);
    d = H(4);
    inverseH = (1 / ((a * d) - (b * c))) .* [d, -b; -c, a];
    det1 = inverseH(1);
    det2 = (inverseH(1) * inverseH(4)) - (inverseH(2) * inverseH(3));
    tk = 1;
    gradf_at_xk = gradf(x0(1), x0(2));
    if (det1 > 0 && det2 > 0)
        dk = -inverseH * gradf_at_xk;
    else
        dk = -gradf_at_xk;
        c = 0.5;
        while f(x0(1) + tk * dk(1), x0(2) + tk * dk(2)) > f(x0(1), x0(2)) + c * tk * gradf(x0(1), x0(2))' * dk
            tk = tk / 2;
        end
    end
    xk = x0 + tk * dk;
    if (norm(xk - x0) < eps2 && abs(f(xk(1), xk(2)) - f(x0(1), x0(2))) < eps2)
        break;
    end
    x0 = xk;
    normgradf = norm(gradf(xk(1), xk(2)));
    k = k + 1;
end
fprintf('x* = (%f, %f)\nf(x*) = %f\nk = %d', double(xk(1)), double(xk(2)), double(f(xk(1), xk(2))), k);