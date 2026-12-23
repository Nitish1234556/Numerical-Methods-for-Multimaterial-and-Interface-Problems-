
clear;
clc;

a = 1;          
T = 1;          
c = 2;          

n = 5;
m = 20;

% n = 25;          
% m = 100;        


% distance step size
h = a/n;

% time step size
k = T/m;

% stability parameter lamda
lambda = c*k/h;

% distance grid:
x = 0:h:a;

% time grid:
t = 0:k:T;

% U(i,j) will represent the numerical approximation of function at xi,tj
U = zeros(n+1, m+1);

% using initial condtion 
for i = 1:n+1
    U(i,1) = sin(pi*x(i));
end

% using boundary conditions
U(1,:) = 0;
U(n+1,:) = 0;

% using taylor series to get first column since du/dt at t= 0 is given as 0
for i = 2:n
    U(i,2) = 0.125 * (U(i+1,1) + U(i-1,1)) + 0.75 * U(i,1);
end

% using previous columns to get next column
for j = 2:m
    for i = 2:n
        U(i,j+1) = 0.25*U(i+1,j) + 1.5*U(i,j) + 0.25*U(i-1,j)- U(i,j-1);
    end
end

% display the numerical solution
x_labels = "x = " + string(x);

t_labels = "t = " + string(t);

U_table = array2table(U, ...
    'RowNames', x_labels, ...
    'VariableNames', matlab.lang.makeValidName(t_labels));

disp(U_table);


%exact analytical solution

U_exact = zeros(n+1, m+1);

for i = 1:n+1
    for j = 1:m+1
        U_exact(i,j) = sin(pi*x(i)) * cos(2*pi*t(j));
    end
end

disp('Actual solution matrix = ');

U_table2 = array2table(U_exact, ...
    'RowNames', x_labels, ...
    'VariableNames', matlab.lang.makeValidName(t_labels));

disp(round(U_table2,7));