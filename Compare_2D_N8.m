% Coarse-grid comparison: N=8 intervals, 9-by-9 nodes, h=0.25.
% Domain [0,2]^2; circle centered at (1,1), radius 0.5.
% Laplace(u)=0 away from circle; [u]=0, [u_n]=-2.
% Exact: u=1 for r<=0.5; u=1-log(r/0.5) otherwise.
% Exact Dirichlet boundary data. IIM is the nine-point variant.
% Fine exact plotting grid is for visualization only.
% At the circle center the closest interface point is not unique;
% atan2(0,0)=0 selects the east point if a projection is needed.
%% Solve the same circular interface problem using FDM, IIM and EJIIM
clear; clc; close all;
% IIM is the supplied nine-point Taylor-matching variant, not the
% original published LeVeque-Li stencil. EJIIM uses quadratic jumps.
N = 8;                 % number of intervals in each direction
s = 0.5; xc = 1; yc = 1;
h = 2/N; n = N-1;
M = 2;                  % EJIIM: second derivative jumps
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

%% 1. Standard FDM (ignores interface jumps)
UF = A\b;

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

%% Reconstruct full solutions, including known boundary values
U_exact = g;
U_FDM = g; U_IIM = g; U_EJIIM = g;
U_FDM(2:N,2:N) = reshape(UF,n,n);
U_IIM(2:N,2:N) = reshape(UI,n,n);
U_EJIIM(2:N,2:N) = reshape(UE,n,n);

%% Pointwise absolute errors and summary (interior RMS)
Error_FDM = abs(U_FDM-U_exact);
Error_IIM = abs(U_IIM-U_exact);
Error_EJIIM = abs(U_EJIIM-U_exact);
D = [UF UI UE] - repmat(reshape(g(2:N,2:N),[],1),1,3);
Method = {'FDM'; 'IIM-style'; 'EJIIM'};
MaxError = max(abs(D),[],1)';
RMSError = sqrt(mean(D.^2,1))';
ErrorTable = table(Method,MaxError,RMSError);

%% Output: one row per grid point, including all solutions and errors
SolutionTable = table(X(:),Y(:),U_exact(:),U_FDM(:),U_IIM(:),U_EJIIM(:), ...
    Error_FDM(:),Error_IIM(:),Error_EJIIM(:), ...
    'VariableNames',{'x','y','Exact','FDM','IIM','EJIIM', ...
    'Error_FDM','Error_IIM','Error_EJIIM'});
disp(SolutionTable);
fprintf('\nError summary for N = %d, h = %.5f\n',N,h);
disp(ErrorTable);

%% Visualization: numerical values are not smoothed or interpolated
[Xfine,Yfine] = ndgrid(linspace(0,2,201));
Ufine = uExact(Xfine,Yfine,s);
solutions = {U_FDM,U_IIM,U_EJIIM};
errors = {Error_FDM,Error_IIM,Error_EJIIM};
names = {'FDM','IIM-style','EJIIM'};
colors = [0.80 0.25 0.18; 0.12 0.42 0.75; 0.10 0.60 0.40];
lo = min([Ufine(:);UF;UI;UE]); hi = max([Ufine(:);UF;UI;UE]);
theta = linspace(0,2*pi,361);
cx = xc+s*cos(theta); cy = yc+s*sin(theta);

%% Figure 1: separate solution surfaces with common scales
figure('Name','Solution surfaces','Color','w','Position',[80 60 1100 780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for j = 1:4
    ax = nexttile;
    if j == 1
        surf(Xfine,Yfine,Ufine,'EdgeColor','none');
        title('Exact solution');
    else
        surf(X,Y,solutions{j-1},'EdgeColor',[.35 .35 .35],'LineWidth',.4);
        hold on;
        plot3(X(:),Y(:),reshape(solutions{j-1},[],1),'k.','MarkerSize',9);
        title(names{j-1});
    end
    xlabel('x'); ylabel('y'); zlabel('u(x,y)');
    xlim([0 2]); ylim([0 2]); zlim([lo-.03 hi+.03]);
    caxis([lo hi]); colormap(ax,parula(256)); colorbar;
    view(-38,32); pbaspect([1 1 .65]); grid on; box on;
end
sgtitle(sprintf('Circular interface: N = %d, h = %.3f',N,h));

%% Figure 2: central cross-section (actual numerical nodes)
figure('Name','Central cross-section','Color','w','Position',[100 100 950 520]);
xf = sort(unique([linspace(0,2,1001),xc-s,xc+s]));
plot(xf,uExact(xf,yc,s),'k-','LineWidth',2.2,'DisplayName','Exact'); hold on;
[~,mid] = min(abs(x-yc));
markers = {'o','s','d'};
for j=1:3
    plot(x,solutions{j}(:,mid),markers{j},'Color',colors(j,:), ...
        'MarkerSize',8,'LineWidth',1.6,'LineStyle','none','DisplayName',names{j});
end
xline(xc-s,'--','Interface','HandleVisibility','off');
xline(xc+s,'--','Interface','HandleVisibility','off');
xlabel('x'); ylabel('u(x,1)'); title('Solution along y = 1');
legend('Location','south'); grid on; box on; xlim([0 2]);

%% Figure 3: node-based error maps, shared logarithmic color scale
figure('Name','Absolute error maps','Color','w','Position',[60 100 1250 440]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
positiveErrors = D(abs(D)>0); 
if isempty(positiveErrors), floorErr = 1e-16; else, floorErr = max(1e-16,min(abs(positiveErrors))); end
% Clip only the displayed log scale; error arrays remain unchanged.
floorErr = max(floorErr,1e-8);
upperErr = max([MaxError;10*floorErr]);
for j=1:3
    ax=nexttile;
    scatter(X(:),Y(:),85,log10(max(errors{j}(:),floorErr)),'filled','MarkerEdgeColor',[.4 .4 .4]); hold on;
    plot(cx,cy,'k--','LineWidth',1.5);
    axis equal; xlim([0 2]); ylim([0 2]); xticks(x); yticks(x);
    xlabel('x'); ylabel('y'); grid on; box on;
    colormap(ax,parula(256)); caxis(log10([floorErr upperErr]));
    cb=colorbar; cb.Label.String='log_{10} absolute error';
    title(sprintf('%s | max = %.2e',names{j},MaxError(j)));
end
sgtitle('Pointwise errors at computational nodes (shared log scale)');

%% Figure 4: error magnitude comparison
figure('Name','Error comparison','Color','w','Position',[150 120 760 480]);
bar(max([MaxError RMSError],eps),'grouped');
set(gca,'YScale','log','XTick',1:3,'XTickLabel',names);
ylabel('Error magnitude (log scale)'); title('Maximum and RMS errors');
legend('Maximum absolute error','RMS error','Location','best'); grid on; box on;

%% Local functions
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

