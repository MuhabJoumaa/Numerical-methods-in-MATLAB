% Define the function
f = @(x,y) x.^3 + 2 .* x .* y + y.^2;

% Define the point of interest
xv = 0;
yv = 0;

% Compute the Hessian matrix
syms x y
f_sym = sym(f);
dfdx = diff(f_sym, x);
dfdy = diff(f_sym, y);
d2fdx2 = diff(dfdx, x);
d2fdy2 = diff(dfdy, y);
d2fdxy = diff(dfdx, y);
H = [d2fdx2, d2fdxy; d2fdxy, d2fdy2];
H = double(subs(H, [x, y], [xv, yv]));

% Display the result
display("Hessian matrix:");
display(H);
display(H(1));