% Problem 1: EJIIM -- standalone 1D interface solver
clear; clc; close all;

%% 1. Grid and interface

N = 10;
h = 1/N;
x = (0:N)'*h;
alpha = 0.45;
n = N-1;

% Interface lies strictly between two interior nodes
k = floor(alpha/h);
dL = alpha-x(k+1);
dR = x(k+2)-alpha;

assert(k>=2 && k+1<=n && dL>0 && dR>0, ...
    'Choose a grid with an off-grid interface.');

%% 2. Standard FDM matrix

e = ones(n,1);

A = spdiags([e -2*e e],-1:1,n,n)/h^2;

%% 3. Boundary conditions

gL = 1;
gR = -0.1;

b = zeros(n,1);

b(1) = -gL/h^2;
b(end) = -gR/h^2;

%% 4. EJIIM jump corrections

% Known first derivative jump: [u_x] = -2
q = -2;

% Initialize correction vector
C = zeros(n,1);

% Correction at left irregular point
% Inside -> Outside
C(k) = dR*q/h^2;

% Correction at right irregular point
% Outside -> Inside
C(k+1) = -(-dL*q)/h^2;

%% 5. Solve the corrected global system

% Standard matrix A remains unchanged
% Only the right-hand side is corrected

U = A\(b+C);

% Include boundary values
u = [gL; U; gR];

%% 6. Exact solution and error calculation

% Exact solution at computational grid points
uExact = 1 - 2*max(x-alpha,0);

% Absolute error
err = abs(u-uExact);

% Display numerical results
disp(table(x,u,uExact,err, ...
    'VariableNames',{'x','Numerical','Exact','AbsError'}));

fprintf('Maximum error = %.12g\n',max(err));

fprintf('RMS error = %.12g\n', ...
    sqrt(mean(err(2:end-1).^2)));

%% 7. Corrected solution plot

% Fine plotting grid including the interface
xFine = sort(unique([linspace(0,1,1001)'; alpha]));

% Exact solution on fine grid
uExactFine = 1 - 2*max(xFine-alpha,0);

figure('Name','Problem 1 - EJIIM','Color','w');

% Exact solution: black dotted line
p1 = plot(xFine,uExactFine,'k:','LineWidth',2.5);

hold on;

% Numerical EJIIM solution: red circles
p2 = plot(x,u,'ro', ...
    'MarkerSize',7,'LineWidth',1.5);

% Interface location
xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('u(x)');

title('Problem 1: EJIIM Solution');

legend([p1,p2],{'Exact','EJIIM'},'Location','best');

xlim([0 1]);
ylim([-0.2 1.1]);

%% 8. Absolute error plot

figure('Name','Problem 1 - EJIIM Error','Color','w');

plot(x,err,'bo-','LineWidth',1.3,'MarkerSize',6);

hold on;

xline(alpha,'r--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('Absolute error');

title('Problem 1: EJIIM Absolute Error');

xlim([0 1]);