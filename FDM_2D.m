function [X,Y,U,U_exact,MaxError,RMSError] = FDM_2D(makePlot)
% Circular interface problem on [0,2] x [0,2]
% Interface: r = 0.5, r = sqrt((x-1)^2+(y-1)^2).
% PDE: Laplace(u) = 0 on either side of the interface.
% Jump convention: outside minus inside; outward normal.
% [u] = 0, [u_n] = -2.
% Exact solution: u = 1 for r <= 0.5;
%                 u = 1 - log(r/0.5) for r > 0.5.
% Dirichlet boundary values are given by the exact solution.
% Single grid: N = 40 intervals per direction, h = 0.05.
% Method: Uncorrected five-point baseline; ignores interface jumps.

if nargin < 1, makePlot = true; end
N = 40; s = 0.5; xc = 1; yc = 1;
h = 2/N; n = N-1;
%% Common grid, exact solution, matrix and boundary data
    x = linspace(0,2,N+1);                        % node ix  <-> x(ix)
    [X,Y] = ndgrid(x,x);                          % X(ix,iy), Y(ix,iy)
    g = uExact(X,Y,s);                            % used ONLY for boundary data + errors

    % --- sparse 5-point Laplacian; unknown k=(iy-2)*n+(ix-1) (x runs fastest)
    e = ones(n,1);
    T = spdiags([e -2*e e],-1:1,n,n);
    A = (kron(speye(n),T) + kron(T,speye(n)))/h^2;

    % --- right-hand side: f=0, only the outer Dirichlet values enter
    B = zeros(n,n);                               % B(p,q), p=ix-1, q=iy-1
    B(1,:) = B(1,:) - g(1,2:N)/h^2;               % x = 0
    B(n,:) = B(n,:) - g(N+1,2:N)/h^2;             % x = 2
    B(:,1) = B(:,1) - g(2:N,1)/h^2;               % y = 0
    B(:,n) = B(:,n) - g(2:N,N+1)/h^2;             % y = 2
    b = B(:);
%% 1. Standard FDM (ignores interface jumps)
UF = A\b;

%% Reconstruct solution and report errors
U_exact = g;
U = g;
U(2:N,2:N) = reshape(UF,n,n);
D = U(2:N,2:N)-U_exact(2:N,2:N);
MaxError = max(abs(D(:)));
RMSError = sqrt(mean(D(:).^2));
if makePlot
    fprintf('FDM: N = %d, h = %.5f\n',N,h);
    fprintf('Maximum error = %.12e\nRMS error = %.12e\n',MaxError,RMSError);
    figure('Name','FDM solution','Color','w');
    hs = surf(X,Y,U,'EdgeColor','none','FaceAlpha',0.8); hold on;
    he = mesh(X,Y,U_exact,'EdgeColor',[0.15 0.15 0.15],'FaceColor','none');
    xlabel('x'); ylabel('y'); zlabel('u'); title('FDM: numerical and exact');
    legend([hs he],{'Numerical','Exact'},'Location','best');
    xlim([0 2]); ylim([0 2]);
    zlim([min([U(:);U_exact(:)])-0.05,max([U(:);U_exact(:)])+0.05]);
    view(45,30); grid on;
end
end

function u = uExact(x,y,s)
    r = sqrt((x-1).^2 + (y-1).^2);
    u = ones(size(r));
    out = r > s + 1e-12;
    u(out) = 1 - log(r(out)/s);
end

