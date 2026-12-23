clear;
clc;

a = 1;             
T = 1;              
c = 2;              

lambda = 0.5;       

% different n values to test the error relation with h 
n_values = [5 10 20 100 250 700 1500 3000];

% will store maximum errors for differnt n 
max_error = zeros(size(n_values));

%%
for case_no = 1:length(n_values)
    n = n_values(case_no);
    h = a/n;

    % choosing k such that lamda value remains same like 0.5
    k = lambda*h/c;

    m = round(T/k);

    % Recalculate k so that T is reached exactly
    k = T/m;

    % Actual lambda
    lambda_actual = c*k/h;

    fprintf('\n----------------------------------------\n');
    fprintf('Grid: n = %d, m = %d\n', n, m);
    fprintf('h = %.6f\n', h);
    fprintf('k = %.6f\n', k);
    fprintf('lambda = %.6f\n', lambda_actual);
    

    % using the previous code to get the function value in U matrix
    x = linspace(0, a, n+1);
    t = linspace(0, T, m+1);

    U = zeros(n+1, m+1);

    U(:,1) = sin(pi*x);

    U(1,:) = 0;
    U(end,:) = 0;

    for i = 2:n
        U(i,2) = U(i,1) ...
            + (lambda_actual^2/2) * ...
            (U(i+1,1) - 2*U(i,1) + U(i-1,1));
    end

    for j = 2:m
        for i = 2:n
            U(i,j+1) = ...
                2*U(i,j) ...
                - U(i,j-1) ...
                + lambda_actual^2 * ...
                (U(i+1,j) - 2*U(i,j) + U(i-1,j));
        end
    end

    % we already know the exact solution
    % u(x,t) = sin(pi*x)*cos(2*pi*t)
    U_exact = zeros(n+1, m+1);
    for i = 1:n+1
        for j = 1:m+1
            U_exact(i,j) = ...
                sin(pi*x(i)) * cos(2*pi*t(j));
        end
    end

    % calculate maximum absolute error
    error_matrix = abs(U - U_exact);

    max_error(case_no) = max(error_matrix(:));

    fprintf('Maximum error = %.10e\n', max_error(case_no));

end

%% display final results

fprintf('\n========================================\n');
fprintf('GRID REFINEMENT RESULTS\n');
fprintf('========================================\n');

fprintf('   n          h              Maximum Error\n');

for case_no = 1:length(n_values)

    n = n_values(case_no);
    h = a/n;

    fprintf('%4d    %12.6f    %14.6e\n', ...
        n, h, max_error(case_no));

end