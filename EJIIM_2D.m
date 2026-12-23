function [X,Y,U,U_exact,MaxError,RMSError] = EJIIM_2D(makePlot)
% Circular interface problem on [0,2] x [0,2]
% Interface: r = 0.5, r = sqrt((x-1)^2+(y-1)^2).
% PDE: Laplace(u) = 0 on either side of the interface.
% Jump convention: outside minus inside; outward normal.
% [u] = 0, [u_n] = -2.
% Exact solution: u = 1 for r <= 0.5;
%                 u = 1 - log(r/0.5) for r > 0.5.
% Dirichlet boundary values are given by the exact solution.
% Single grid: N = 40 intervals per direction, h = 0.05.
% Method: Standard five-point matrix with quadratic explicit jump corrections.

if nargin < 1, makePlot = true; end
N = 40; s = 0.5; xc = 1; yc = 1;
h = 2/N; n = N-1;
axisList = [1 1 2 2]; dirList = [1 -1 1 -1];
M = 2; % quadratic jump correction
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
r = sqrt((X-xc).^2+(Y-yc).^2);
inside = r.^2 <= s^2 + 1e-12;
%% 3. EJIIM (standard matrix, explicit jump corrections)
    % --- jump corrections C:  C_P = (1/h^2) * sum over the 4 neighbours Q,
    %     sum over interface crossings alpha_k on segment P->Q of
    %     sgn_k * sum_{m=0}^{M} (Q-alpha_k)^m/m! * [d^m u/d(axis)^m](alpha_k)
    %     sgn=+1 for inside->outside crossing, -1 for outside->inside.
    C = zeros(n*n,1);
    for iy = 2:N
        for ix = 2:N
            if abs(r(ix,iy)-s) > 2.5*h, continue; end   % far from interface: C=0
            k = (iy-2)*n + (ix-1);   xP = x(ix);  yP = x(iy);
            for d = 1:4
                axisID = axisList(d);  dirSign = dirList(d);
                if axisID == 1, p0 = xP; eLine = yP-yc; cLine = xc;
                else,           p0 = yP; eLine = xP-xc; cLine = yc; end
                [bList,sList] = segmentCrossings(p0,dirSign,eLine,h,s,cLine);
                for q = 1:numel(bList)
                    if axisID == 1, ax = bList(q); ay = yP; else, ax = xP; ay = bList(q); end
                    theta = atan2(ay-yc, ax-xc);          % outward normal angle at alpha
                    J  = cartesianJumps(theta,axisID,M,s);% [u],[u_.],[u_..],([u_...])
                    dQ = (p0 + dirSign*h) - bList(q);     % signed distance alpha -> Q
                    for m = 0:M
                        C(k) = C(k) + sList(q)*dQ^m/factorial(m)*J(m+1)/h^2;
                    end
                end
            end
        end
    end


UE = A\(b+C);

%% Reconstruct solution and report errors
U_exact = g;
U = g;
U(2:N,2:N) = reshape(UE,n,n);
D = U(2:N,2:N)-U_exact(2:N,2:N);
MaxError = max(abs(D(:)));
RMSError = sqrt(mean(D(:).^2));
if makePlot
    fprintf('EJIIM: N = %d, h = %.5f\n',N,h);
    fprintf('Maximum error = %.12e\nRMS error = %.12e\n',MaxError,RMSError);
    figure('Name','EJIIM solution','Color','w');
    hs = surf(X,Y,U,'EdgeColor','none','FaceAlpha',0.8); hold on;
    he = mesh(X,Y,U_exact,'EdgeColor',[0.15 0.15 0.15],'FaceColor','none');
    xlabel('x'); ylabel('y'); zlabel('u'); title('EJIIM: numerical and exact');
    legend([hs he],{'Numerical','Exact'},'Location','best');
    xlim([0 2]); ylim([0 2]);
    zlim([min([U(:);U_exact(:)])-0.05,max([U(:);U_exact(:)])+0.05]);
    view(45,30); grid on;
end
end

function [bList,sList] = segmentCrossings(p0,dirSign,eLine,h,s,cLine)
% Crossings of the circle with the axis-parallel segment from coordinate p0 to
% p0+dirSign*h on a line at offset eLine from the centre.  The inside set on that
% line is the closed interval [cLine-w, cLine+w] (r<=s counts as inside).
% "enter" (out->in) crossing counts if 0<tau<=h, "leave" (in->out) if 0<=tau<h:
% this makes grid points ON the circle belong to the inside and handles
% tangent lines and two crossings on one segment.
    bList = [];  sList = [];
    w2 = s^2 - eLine^2;
    if abs(w2) < 1e-12, w2 = 0; end
    if w2 < 0, return; end
    w = sqrt(w2);  lo = cLine - w;  hi = cLine + w;
    if dirSign > 0, bEnter = lo; bLeave = hi; else, bEnter = hi; bLeave = lo; end
    tauE = snapTau(dirSign*(bEnter-p0),h);
    tauL = snapTau(dirSign*(bLeave-p0),h);
    if tauE > 0 && tauE <= h, bList(end+1) = bEnter; sList(end+1) = -1; end
    if tauL >= 0 && tauL <  h, bList(end+1) = bLeave; sList(end+1) = +1; end
end

function t = snapTau(t,h)
    if abs(t) < 1e-10, t = 0; elseif abs(t-h) < 1e-10, t = h; end
end
function J = cartesianJumps(theta,axisID,M,s)
% Cartesian jumps [d^m u/dx^m] (axisID=1) or [d^m u/dy^m] (axisID=2), m=0..M.
% Normal(xi)/tangent(eta) jumps: paper eq.(18) with w=0, f=0, v=[u_xi]=-1/s,
% curvature theta'=1/s, theta''=0.  Rotation to Cartesian: paper Sec. 4.
    v = -1/s;  kap = 1/s;
    Jxi = v;            Jeta = 0;
    Jxixi = -kap*v;     Jxieta = 0;           Jetaeta = kap*v;
    Jxixixi = 2*kap^2*v; Jxixieta = 0;  Jxietaeta = -2*kap^2*v;  Jetaetaeta = 0;
    c = cos(theta);  sn = sin(theta);
    if axisID == 1
        all = [0, c*Jxi - sn*Jeta, ...
               c^2*Jxixi - 2*c*sn*Jxieta + sn^2*Jetaeta, ...
               c^3*Jxixixi - 3*c^2*sn*Jxixieta + 3*c*sn^2*Jxietaeta - sn^3*Jetaetaeta];
    else
        all = [0, sn*Jxi + c*Jeta, ...
               sn^2*Jxixi + 2*c*sn*Jxieta + c^2*Jetaeta, ...
               sn^3*Jxixixi + 3*sn^2*c*Jxixieta + 3*c^2*sn*Jxietaeta + c^3*Jetaetaeta];
    end
    J = all(1:M+1);
end
function u = uExact(x,y,s)
    r = sqrt((x-1).^2 + (y-1).^2);
    u = ones(size(r));
    out = r > s + 1e-12;
    u(out) = 1 - log(r(out)/s);
end

