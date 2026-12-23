clc;
clear;

% Domain
xMin = 0;
xMax = 3;

yMin = 0;
yMax = 2;

% Different mesh sizes
hValues = [1, 0.5, 0.25, 0.125];

% Excel file
fileName = 'Laplace_Solutions.xlsx';

% ---------------------------------------------------------
% Boundary Conditions
% ---------------------------------------------------------

% Left boundary: u(0,y) = 0
left = @(x,y) 0;

% Right boundary: u(3,y) = y(2-y)
right = @(x,y) y.*(2-y);

% Bottom boundary: u(x,0) = 0
bottom = @(x,y) 0;

% Top boundary: u(x,2) = x(3-x)
top = @(x,y) x.*(3-x);

% ---------------------------------------------------------
% Solve for different mesh sizes
% ---------------------------------------------------------

for k = 1:length(hValues)

    h = hValues(k);

    % Create grid
    x = xMin:h:xMax;
    y = yMin:h:yMax;

    nx = length(x);
    ny = length(y);

    % Boundary values
    U = zeros(ny,nx);

    for j = 1:ny
        U(j,1) = left(x(1),y(j));
        U(j,nx) = right(x(nx),y(j));
    end

    for i = 1:nx
        U(1,i) = bottom(x(i),y(1));
        U(ny,i) = top(x(i),y(ny));
    end

    % -----------------------------------------------------
    % Construct A and B
    % -----------------------------------------------------

    n = (nx-2)*(ny-2);

    A = zeros(n,n);
    B = zeros(n,1);

    count = 0;

    for j = 2:ny-1

        for i = 2:nx-1

            count = count + 1;

            A(count,count) = 4;

            % Left neighbour
            if i-1 == 1
                B(count) = B(count) + U(j,i-1);
            else
                leftNumber = count - 1;
                A(count,leftNumber) = -1;
            end

            % Right neighbour
            if i+1 == nx
                B(count) = B(count) + U(j,i+1);
            else
                rightNumber = count + 1;
                A(count,rightNumber) = -1;
            end

            % Bottom neighbour
            if j-1 == 1
                B(count) = B(count) + U(j-1,i);
            else
                bottomNumber = count - (nx-2);
                A(count,bottomNumber) = -1;
            end

            % Top neighbour
            if j+1 == ny
                B(count) = B(count) + U(j+1,i);
            else
                topNumber = count + (nx-2);
                A(count,topNumber) = -1;
            end

        end

    end

    % -----------------------------------------------------
    % Gauss-Seidel Method
    % -----------------------------------------------------

    X = zeros(n,1);

    tol = 1e-6;
    maxIter = 10000;

    iter = 0;
    error = inf;

    while error > tol && iter < maxIter

        X_old = X;

        for i = 1:n

            sumValue = 0;

            for j = 1:n

                if i ~= j
                    sumValue = sumValue + A(i,j)*X(j);
                end

            end

            X(i) = (B(i)-sumValue)/A(i,i);

        end

        error = max(abs(X-X_old));

        iter = iter + 1;

    end

    % -----------------------------------------------------
    % Put solution into U matrix
    % -----------------------------------------------------

    count = 0;

    for j = 2:ny-1

        for i = 2:nx-1

            count = count + 1;
            U(j,i) = X(count);

        end

    end

    % -----------------------------------------------------
    % Display final solution
    % -----------------------------------------------------

    fprintf('\n========================================\n');
    fprintf('Mesh size h = %.3f\n',h);
    fprintf('========================================\n');

    disp(U);

    % -----------------------------------------------------
    % Save into separate sheet of SAME Excel file
    % -----------------------------------------------------

    sheetName = ['h_' strrep(num2str(h),'.','_')];

    solutionTable = array2table(U);

    writetable(solutionTable, fileName, ...
        'Sheet', sheetName, ...
        'WriteRowNames', false);

end

fprintf('\n========================================\n');
fprintf('All solutions saved successfully.\n');
fprintf('Excel file: %s\n',fileName);
fprintf('========================================\n');