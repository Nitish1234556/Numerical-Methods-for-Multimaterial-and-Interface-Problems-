function [X,Y,U,U_exact,MaxError,RMSError] = IIM_2D(makePlot)
% Circular interface problem on [0,2] x [0,2]
% Interface: r = 0.5, r = sqrt((x-1)^2+(y-1)^2).
% PDE: Laplace(u) = 0 on either side of the interface.
% Jump convention: outside minus inside; outward normal.
% [u] = 0, [u_n] = -2.
% Exact solution: u = 1 for r <= 0.5;
%                 u = 1 - log(r/0.5) for r > 0.5.
% Dirichlet boundary values are given by the exact solution.
% Single grid: N = 40 intervals per direction, h = 0.05.
% Method: Nine-point minimum-norm Taylor-matching variant, not the original LeVeque-Li stencil.

if nargin < 1, makePlot = true; end
N = 40; s = 0.5; xc = 1; yc = 1;
h = 2/N; n = N-1;
axisList = [1 1 2 2]; dirList = [1 -1 1 -1];
[DI,DJ] = ndgrid(-1:1,-1:1); DI = DI(:)'; DJ = DJ(:)';
v = -1/s; kap = 1/s;
Jxi = v; Jeta = 0; Jxixi = -kap*v; Jxieta = 0; Jetaeta = kap*v;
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
%% 2. IIM-style nine-point stencil (from supplied IIM.m)
bI = b;
    isIrr = zeros(n*n,1);  tI = []; tJ = []; tV = [];
    for iy = 2:N
        for ix = 2:N
            if abs(r(ix,iy)-s) > 2.5*h, continue; end
            xP = x(ix);  yP = x(iy);
            % --- irregular if any of the 4 segments P->Q is crossed by the circle
            irregular = false;
            for d = 1:4
                if axisList(d) == 1, p0 = xP; eLine = yP-yc; cLine = xc;
                else,                p0 = yP; eLine = xP-xc; cLine = yc; end
                bl = segmentCrossings(p0,dirList(d),eLine,h,s,cLine);
                if ~isempty(bl), irregular = true; end
            end
            if ~irregular, continue; end
            k = (iy-2)*n + (ix-1);  isIrr(k) = 1;

            % --- local frame at x* (projection of P on the circle)
            theta = atan2(yP-yc, xP-xc);  c = cos(theta);  sn = sin(theta);
            xs = xc + s*c;  ys = yc + s*sn;
            Mat = zeros(6,9);  Jk = zeros(1,9);  isOut = false(1,9);
            for m = 1:9
                jx = ix + DI(m);  jy = iy + DJ(m);
                dx = x(jx)-xs;  dy = x(jy)-ys;
                xi = c*dx + sn*dy;  et = -sn*dx + c*dy;
                % rows = coefficients of u-(x*), u_xi, u_eta, u_xixi, u_xieta, u_etaeta
                Mat(:,m) = [1; xi; et; xi^2/2; xi*et; et^2/2];
                isOut(m) = ~inside(jx,jy);
                % Taylor jump u+ - u- at that point (second order), jump [u]=0
                Jk(m) = Jxi*xi + Jeta*et + 0.5*Jxixi*xi^2 + Jxieta*xi*et + 0.5*Jetaeta*et^2;
            end
            % Conditions: cancel u-, u-_xi, u-_eta, u-_xieta ; leave u-_xixi+u-_etaeta = Laplace u- = 0
            gam = pinv(Mat)*[0;0;0;1;0;1];        % minimum-norm solution of 6 eq. / 9 unknowns
            brow = 0;
            for m = 1:9
                jx = ix + DI(m);  jy = iy + DJ(m);
                if jx == 1 || jx == N+1 || jy == 1 || jy == N+1
                    brow = brow - gam(m)*g(jx,jy);          % known boundary value
                else
                    tI(end+1) = k;  tJ(end+1) = (jy-2)*n + (jx-1);  tV(end+1) = gam(m);
                end
            end
            bI(k) = brow + sum(gam(isOut).*Jk(isOut)');       % + C_P (jump correction)
        end
    end
    % replace irregular rows of the standard matrix by the 9-point rows
    AI = A - spdiags(isIrr,0,n*n,n*n)*A + sparse(tI,tJ,tV,n*n,n*n);

UI = AI\bI;

%% Reconstruct solution and report errors
U_exact = g;
U = g;
U(2:N,2:N) = reshape(UI,n,n);
D = U(2:N,2:N)-U_exact(2:N,2:N);
MaxError = max(abs(D(:)));
RMSError = sqrt(mean(D(:).^2));
if makePlot
    fprintf('IIM: N = %d, h = %.5f\n',N,h);
    fprintf('Maximum error = %.12e\nRMS error = %.12e\n',MaxError,RMSError);
    figure('Name','IIM solution','Color','w');
    hs = surf(X,Y,U,'EdgeColor','none','FaceAlpha',0.8); hold on;
    he = mesh(X,Y,U_exact,'EdgeColor',[0.15 0.15 0.15],'FaceColor','none');
    xlabel('x'); ylabel('y'); zlabel('u'); title('IIM: numerical and exact');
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
function u = uExact(x,y,s)
    r = sqrt((x-1).^2 + (y-1).^2);
    u = ones(size(r));
    out = r > s + 1e-12;
    u(out) = 1 - log(r(out)/s);
end

