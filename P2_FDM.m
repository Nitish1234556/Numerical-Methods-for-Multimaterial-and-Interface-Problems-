% ============================================================
% Problem 2: Standard Finite Difference Method (FDM)
% ============================================================
%
% Governing equation:
%       d/dx(beta(x)*du/dx) = 0
%
% Domain:
%       x in [0,1]
%
% Interface:
%       alpha = 0.45
%
% Material coefficients:
%       beta = 1,  x <= 0.45
%       beta = 2,  x >  0.45
%
% Boundary conditions:
%       u(0) = 0
%       u(1) = 1
%
% Interface jump conditions:
%       [u] = 0
%       [beta*u_x] = 0
%
% Exact solution:
%       u(x) = (40/29)*x,                         x <= 0.45
%       u(x) = 18/29 + (20/29)*(x-0.45),          x >  0.45
%
% Standard FDM baseline:
%       Solves u_xx = 0 throughout the domain without
%       incorporating the interface flux condition.
%
% ============================================================

clear; clc; close all;

%% 1. Grid and interface

N = 10;
h = 1/N;
x = (0:N)'*h;

alpha = 0.45;
n = N-1;

% Identify irregular points
k = floor(alpha/h);

dL = alpha-x(k+1);
dR = x(k+2)-alpha;

assert(k>=2 && k+1<=n && dL>0 && dR>0, ...
    'Choose a grid with an off-grid interface.');

%% 2. Material coefficients

betaL = 1;
betaR = 2;

%% 3. Standard FDM matrix

e = ones(n,1);

A = spdiags([e -2*e e],-1:1,n,n)/h^2;

%% 4. Boundary conditions

gL = 0;
gR = 1;

b = zeros(n,1);

b(1) = -gL/h^2;
b(end) = -gR/h^2;

%% 5. Solve the global system

% Standard FDM ignores the interface flux condition

U = A\b;

% Include boundary values
u = [gL; U; gR];

%% 6. Exact solution and error calculation

% Slope on the left side
mL = (gR-gL)/(alpha+(betaL/betaR)*(1-alpha));

% Slope on the right side
mR = (betaL/betaR)*mL;

% Exact solution at computational grid points
uExact = gL + mL*min(x,alpha) ...
           + mR*max(x-alpha,0);

% Absolute error
err = abs(u-uExact);

% Display numerical results
disp(table(x,u,uExact,err, ...
    'VariableNames',{'x','Numerical','Exact','AbsError'}));

fprintf('Maximum error = %.12g\n',max(err));

fprintf('RMS error = %.12g\n', ...
    sqrt(mean(err(2:end-1).^2)));

%% 7. Numerical and exact solution plot

% Fine plotting grid including the interface
xFine = sort(unique([linspace(0,1,1001)'; alpha]));

% Exact solution on the fine grid
uExactFine = gL + mL*min(xFine,alpha) ...
               + mR*max(xFine-alpha,0);

figure('Name','Problem 2 - FDM','Color','w');

% Numerical solution: solid black line
p1 = plot(x,u,'k-o', ...
    'LineWidth',1.5,'MarkerSize',5);

hold on;

% Exact solution: red dotted line
p2 = plot(xFine,uExactFine,'r:', ...
    'LineWidth',2.5);

% Interface location
xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('u(x)');

title('Problem 2: Standard FDM Solution');

legend([p1,p2],{'FDM','Exact'},'Location','best');

xlim([0 1]);
ylim([0 1.1]);

%% 8. Absolute error plot

figure('Name','Problem 2 - FDM Error','Color','w');

plot(x,err,'k-o','LineWidth',1.5,'MarkerSize',5);

hold on;

xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('Absolute error');

title('Problem 2: Standard FDM Absolute Error');

xlim([0 1]);