% ============================================================
% Problem 2: Immersed Interface Method (IIM)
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
% From flux continuity:
%       u'_R = (betaL/betaR)*u'_L
%
% Exact solution:
%       u(x) = (40/29)*x,                       x <= 0.45
%       u(x) = 18/29 + (20/29)*(x-0.45),        x >  0.45
%
% IIM formulation:
%       Use standard FDM at regular points.
%       At irregular points, calculate modified stencil
%       coefficients using Taylor expansions about the
%       interface and the given jump conditions.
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

assert(k>=2 && k+1<=n-1 && dL>0 && dR>0, ...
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

%% 5. IIM corrections at irregular points

% Flux continuity:
% betaL*u'_L = betaR*u'_R
%
% Therefore:
% u'_R = (betaL/betaR)*u'_L
% u'_L = (betaR/betaL)*u'_R

for i = [k,k+1]

    % Stencil indices
    ids = i-1:i+1;

    % Signed distances from interface
    d = x(ids+1)-alpha;

    % Initialize first derivative coefficients
    slope = d;

    if i == k

        % Left irregular point:
        % Express right derivatives using left derivatives

        slope(d>0) = (betaL/betaR)*d(d>0);

    else

        % Right irregular point:
        % Express left derivatives using right derivatives

        slope(d<0) = (betaR/betaL)*d(d<0);

    end

    % Taylor coefficient matching matrix
    % Both second derivatives are zero for this problem.
    % The quadratic row provides stencil normalization.

    M = [ones(1,3);
         slope';
         (d.^2/2)'];

    % Calculate modified stencil coefficients
    lambda = M\[0;0;1];

    % Display modified stencil coefficients
    fprintf('\nIrregular point x = %.2f\n',x(i+1));

    fprintf('Lambda 1 = %.10f\n',lambda(1));
    fprintf('Lambda 2 = %.10f\n',lambda(2));
    fprintf('Lambda 3 = %.10f\n',lambda(3));

    % Replace the standard FDM row
    A(i,:) = 0;
    A(i,ids) = lambda';

end

%% 6. Solve the global system

% The coefficient matrix is modified at irregular points.
% The right-hand side remains unchanged for this problem.

U = A\b;

% Include boundary values
u = [gL; U; gR];

%% 7. Exact solution and error calculation

% Exact slope on the left side
mL = (gR-gL)/(alpha+(betaL/betaR)*(1-alpha));

% Exact slope on the right side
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

%% 8. Numerical and exact solution plot

% Fine plotting grid including the interface
xFine = sort(unique([linspace(0,1,1001)'; alpha]));

% Exact solution on fine grid
uExactFine = gL + mL*min(xFine,alpha) ...
               + mR*max(xFine-alpha,0);

figure('Name','Problem 2 - IIM','Color','w');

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

title('Problem 2: IIM Solution');

legend([p1,p2],{'Exact','IIM'},'Location','best');

xlim([0 1]);
ylim([0 1.1]);

%% 9. Absolute error plot

figure('Name','Problem 2 - IIM Error','Color','w');

plot(x,err,'k-o','LineWidth',1.5,'MarkerSize',5);

hold on;

xline(alpha,'b--','Interface','LineWidth',1.3);

grid on;
box on;

xlabel('x');
ylabel('Absolute error');

title('Problem 2: IIM Absolute Error');

xlim([0 1]);