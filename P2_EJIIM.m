% ============================================================
% Problem 2: Explicit Jump Immersed Interface Method (EJIIM)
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
% Unknown derivative jump:
%       q = [u_x] = u'_R - u'_L
%
% Exact solution:
%       u(x) = (40/29)*x,                       x <= 0.45
%       u(x) = 18/29 + (20/29)*(x-0.45),        x >  0.45
%
% Exact derivative jump:
%       [u_x] = -20/29
%
% EJIIM formulation:
%       Retain the standard FDM matrix and introduce
%       jump corrections into the right-hand side.
%       Solve an augmented system to determine both
%       the numerical solution and the unknown jump q.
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

% Distances from irregular points to interface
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

%% 5. EJIIM jump corrections

% Unknown derivative jump:
% q = u'_R - u'_L
%
% Corrected system:
% A*U = b + c*q

c = zeros(n,1);

% Correction coefficient at left irregular point
c(k) = dR/h^2;

% Correction coefficient at right irregular point
c(k+1) = dL/h^2;

%% 6. Enforce interface flux continuity

% Flux continuity:
% betaR*u'_R = betaL*u'_L
%
% Since u'_R = u'_L + q:
%
% (betaR-betaL)*u'_L + betaR*q = 0

% Approximate left derivative using two left-side nodes
% This is exact for the piecewise linear solution.

L = sparse(1,n);

L(k) = 1/h;
L(k-1) = -1/h;

%% 7. Construct augmented system

% Augmented system:
%
% [ A                 -c    ] [ U ] = [ b ]
% [ (betaR-betaL)*L   betaR ] [ q ]   [ 0 ]

K = [A, sparse(-c);
     (betaR-betaL)*L, sparse(betaR)];

rhs = [b; 0];

%% 8. Solve augmented system

z = K\rhs;

% Extract numerical solution
U = z(1:n);

% Extract computed derivative jump
q = z(end);

% Include boundary values
u = [gL; U; gR];

fprintf('Computed derivative jump = %.12g\n',q);

%% 9. Exact solution and error calculation

% Exact slope on the left side
mL = (gR-gL)/(alpha+(betaL/betaR)*(1-alpha));

% Exact slope on the right side
mR = (betaL/betaR)*mL;

% Exact derivative jump
qExact = mR-mL;

% Exact solution at computational grid points
uExact = gL + mL*min(x,alpha) ...
           + mR*max(x-alpha,0);

% Absolute error
err = abs(u-uExact);

% Display numerical results
disp(table(x,u,uExact,err, ...
    'VariableNames',{'x','Numerical','Exact','AbsError'}));

fprintf('Exact derivative jump = %.12g\n',qExact);

fprintf('Derivative jump error = %.12g\n',abs(q-qExact));

fprintf('Maximum error = %.12g\n',max(err));

fprintf('RMS error = %.12g\n', ...
    sqrt(mean(err(2:end-1).^2)));

%% 10. Numerical and exact solution plot

% Fine plotting grid including the interface
xFine = sort(unique([linspace(0,1,1001)'; alpha]));

% Exact solution on fine grid
uExactFine = gL + mL*min(xFine,alpha) ...
               + mR*max(xFine-alpha,0);

figure('Name','Problem 2 - EJIIM','Color','w');

% Exact solution: red dotted line
p1 = plot(xFine,uExactFine,'r:', ...
    'LineWidth',2.5);

hold on;

% Numerical solution: black circles
p2 = plot(x,u,'ko', ...
    'LineWidth',1.5,'MarkerSize',6);

% Interface location
xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('u(x)');

title('Problem 2: EJIIM Solution');

legend([p1,p2],{'Exact','EJIIM'},'Location','best');

xlim([0 1]);
ylim([0 1.1]);

%% 11. Absolute error plot

figure('Name','Problem 2 - EJIIM Error','Color','w');

plot(x,err,'k-o','LineWidth',1.5,'MarkerSize',5);

hold on;

xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('Absolute error');

title('Problem 2: EJIIM Absolute Error');

xlim([0 1]);