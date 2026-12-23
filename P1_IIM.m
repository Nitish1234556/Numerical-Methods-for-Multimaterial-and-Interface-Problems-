% Problem 1: IIM -- Grid refinement study
clear; clc; close all;

%% 1. Problem parameters

alpha = 0.45;

% Boundary conditions
gL = 1;
gR = -0.1;

% First derivative jump
q = -2;

% Increasing grid sizes
N_values = [10, 50, 110, 210];

numGrids = length(N_values);

% Store error results
h_values = zeros(numGrids,1);
MaxError = zeros(numGrids,1);
RMSError = zeros(numGrids,1);

%% 2. Fine grid for exact solution plotting

xFine = sort(unique([linspace(0,1,2001)'; alpha]));

uExactFine = 1 - 2*max(xFine-alpha,0);

%% 3. Create figures

figSolution = figure('Name','IIM - Grid Refinement', ...
                     'Color','w');

figError = figure('Name','IIM - Absolute Errors', ...
                  'Color','w');

%% 4. Solve for each grid size

for m = 1:numGrids

    %% Grid construction

    N = N_values(m);
    h = 1/N;
    x = (0:N)'*h;
    n = N-1;

    h_values(m) = h;

    %% Identify irregular points

    k = floor(alpha/h);

    dL = alpha-x(k+1);
    dR = x(k+2)-alpha;

    assert(k>=2 && k+1<=n-1 && ...
           dL>1e-12 && dR>1e-12, ...
           'Interface must lie between interior grid points.');

    %% Construct standard FDM matrix

    e = ones(n,1);

    A = spdiags([e -2*e e],-1:1,n,n)/h^2;

    %% Construct RHS using boundary conditions

    b = zeros(n,1);

    b(1) = -gL/h^2;
    b(end) = -gR/h^2;

    %% IIM corrections at irregular points

    for i = [k,k+1]

        % Stencil indices
        ids = i-1:i+1;

        % Signed distances from interface
        d = x(ids+1)-alpha;

        % Taylor coefficient matching matrix
        M = [ones(1,3);
             d';
             (d.^2/2)'];

        % Calculate stencil coefficients
        lambda = M\[0;0;1];

        % Jump correction
        J = q*d.*(d>0);

        % Replace standard FDM equation
        A(i,:) = 0;
        A(i,ids) = lambda';

        % Correct RHS
        b(i) = lambda'*J;

    end

    %% Solve global system

    U = A\b;

    % Include boundary values
    u = [gL; U; gR];

    %% Exact solution and errors

    uExact = 1 - 2*max(x-alpha,0);

    err = abs(u-uExact);

    MaxError(m) = max(err);

    RMSError(m) = sqrt(mean(err(2:end-1).^2));

    %% Display results

    fprintf('\n====================================\n');
    fprintf('Grid N = %d\n',N);
    fprintf('Grid spacing h = %.8f\n',h);
    fprintf('Total grid points = %d\n',N+1);
    fprintf('Interior unknowns = %d\n',n);

    fprintf('Maximum error = %.12e\n',MaxError(m));
    fprintf('RMS error = %.12e\n',RMSError(m));

    disp(table(x,u,uExact,err, ...
        'VariableNames', ...
        {'x','Numerical','Exact','AbsError'}));

    %% Plot numerical and exact solutions

    figure(figSolution);

    subplot(2,2,m);

    p1 = plot(xFine,uExactFine,'k-', ...
              'LineWidth',2);

    hold on;

    p2 = plot(x,u,'ro', ...
              'MarkerSize',3.5, ...
              'LineWidth',1);

    xline(alpha,'b:','Interface', ...
          'LineWidth',1.3);

    grid on;
    box on;

    xlabel('x');
    ylabel('u(x)');

    title(sprintf('N = %d, h = %.5f',N,h));

    legend([p1,p2],{'Exact','IIM'}, ...
           'Location','best');

    xlim([0 1]);
    ylim([-0.2 1.1]);

    %% Plot absolute error

    figure(figError);

    subplot(2,2,m);

    plot(x,err,'b.-','LineWidth',1.2);

    hold on;

    xline(alpha,'r:','Interface', ...
          'LineWidth',1.3);

    grid on;
    box on;

    xlabel('x');
    ylabel('Absolute error');

    title(sprintf('N = %d, Max Error = %.2e', ...
                  N,MaxError(m)));

    xlim([0 1]);

end

%% 5. Add overall figure titles

figure(figSolution);
sgtitle('Problem 1: IIM Solution for Increasing Grid Sizes');

figure(figError);
sgtitle('Problem 1: Absolute Error for Increasing Grid Sizes');

%% 6. Final error comparison table

Results = table(N_values',N_values'+1,h_values, ...
                MaxError,RMSError, ...
    'VariableNames', ...
    {'N','GridPoints','h','MaxError','RMSError'});

fprintf('\n====================================\n');
fprintf('FINAL ERROR COMPARISON\n');
fprintf('====================================\n');

disp(Results);