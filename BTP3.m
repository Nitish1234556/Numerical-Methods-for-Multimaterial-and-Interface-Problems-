clear;
clc;

a = 1;
T = 1;
c = 1;
n = 4;
m = 10;

% Initial displacement f(x)
f = @(x) x.*(1-x);

% Initial velocity g(x)
g = @(x) 0*x;

% distance step size
h = a/n;

% time step size
k = T/m;

% stability parameter lambda
lambda = c*k/h;

% distance grid:
x = 0:h:a;

% time grid:
t = 0:k:T;

% U(i,j) will represent the numerical approximation
% of function at xi,tj
U = zeros(n+1, m+1);

% using initial condition
for i = 1:n+1
    U(i,1) = f(x(i));
end

% using boundary conditions
U(1,:) = 0;
U(n+1,:) = 0;

% using Taylor series to get first time step
% since du/dt at t = 0 is given by g(x)
for i = 2:n
    U(i,2) = U(i,1) ...
        + k*g(x(i)) ...
        + (lambda^2/2) * ...
        (U(i+1,1) - 2*U(i,1) + U(i-1,1));
end

% using previous time levels to get next time level
for j = 2:m
    for i = 2:n

        U(i,j+1) = ...
            2*U(i,j) ...
            - U(i,j-1) ...
            + lambda^2 * ...
            (U(i+1,j) - 2*U(i,j) + U(i-1,j));

    end
end

% display the numerical solution
x_labels = "x = " + string(x);
t_labels = "t = " + string(t);

U_table = array2table(U, ...
    'RowNames', x_labels, ...
    'VariableNames', matlab.lang.makeValidName(t_labels));

disp(U_table);

