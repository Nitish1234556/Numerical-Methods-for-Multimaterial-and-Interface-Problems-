% ============================================================
% 2D Poisson circular interface problem - EJIIM
% Domain: [0,2] x [0,2]; centre (1,1); radius R=0.5.
% r = sqrt((x-1)^2+(y-1)^2).
% PDE: Laplace(u)=f, away from the interface.
% f=4 inside; f=-8 outside. Interface nodes use inside trace.
% Jump convention: [u]=u_plus-u_minus; normal points outward.
% [u]=0; [u_n]=-3; [u_t]=0.
% [u_nn]=-6; [u_nt]=0; [u_tt]=-6; [f]=-12.
% Exact solution: u=r^2 inside/on circle;
%                 u=3*R^2-2*r^2 outside.
% Dirichlet boundary: u=3*R^2-2*r^2 on outer square.
% Exact solution is used only for boundary data and validation.
% ============================================================
clear; clc; close all;

%% Grid and standard Poisson system
N=40; h=2/N; n=N-1; R=0.5;
x=linspace(0,2,N+1); [X,Y]=ndgrid(x,x);
r2=(X-1).^2+(Y-1).^2;
inside=r2<=R^2+1e-12;
f=-8*ones(size(X)); f(inside)=4;
g=3*R^2-2*r2; g(inside)=r2(inside);
e=ones(n,1); T=spdiags([e -2*e e],-1:1,n,n);
A=(kron(speye(n),T)+kron(T,speye(n)))/h^2;
B=f(2:N,2:N);
B(1,:)=B(1,:)-g(1,2:N)/h^2;
B(end,:)=B(end,:)-g(end,2:N)/h^2;
B(:,1)=B(:,1)-g(2:N,1)/h^2;
B(:,end)=B(:,end)-g(2:N,end)/h^2;
b=B(:);

%% Explicit jump correction (standard matrix retained)
C=zeros(n*n,1);
DI=[1 -1 0 0]; DJ=[0 0 1 -1];
for iy=2:N
    for ix=2:N
        k=(iy-2)*n+ix-1;
        for m=1:4
            jx=ix+DI(m); jy=iy+DJ(m);
            % For this polynomial benchmark, two crossings on a segment
            % with same-side endpoints cancel exactly.
            if inside(ix,iy)==inside(jx,jy), continue; end
            if DI(m)~=0
                p0=x(ix); q=x(jx); offset=x(iy)-1;
            else
                p0=x(iy); q=x(jy); offset=x(ix)-1;
            end
            w=sqrt(max(0,R^2-offset^2));
            roots=[1-w,1+w];
            valid=roots>=min(p0,q)-1e-10 & roots<=max(p0,q)+1e-10;
            candidates=roots(valid);
            assert(~isempty(candidates),'Missing interface intersection');
            % Select crossing nearest the outside endpoint.
            if inside(ix,iy), outsideCoord=q; sigma=1;
            else, outsideCoord=p0; sigma=-1; end
            [~,j]=min(abs(candidates-outsideCoord)); G=candidates(j);
            d=q-G;
            % Cartesian first jump = -3 times normal component.
            % Cartesian second jump = -6 in either axis direction.
            J=-3*(G-1)/R*d-3*d^2;
            C(k)=C(k)+sigma*J/h^2;
        end
    end
end
U=A\(b+C);

%% Reconstruct solution and report errors
Unum=g; Unum(2:N,2:N)=reshape(U,n,n);
err=abs(Unum-g); interior=err(2:N,2:N);
fprintf('EJIIM: N=%d, h=%.5f\n',N,h);
fprintf('Maximum error = %.12g\n',max(err(:)));
fprintf('Interior RMS error = %.12g\n',sqrt(mean(interior(:).^2)));
SolutionTable=table(X(:),Y(:),g(:),Unum(:),err(:), ...
    'VariableNames',{'x','y','Exact','Numerical','AbsError'});
disp(SolutionTable);

%% Solution plots (no error plots)
xf=linspace(0,2,201); [XF,YF]=ndgrid(xf,xf);
rf2=(XF-1).^2+(YF-1).^2;
exactFine=3*R^2-2*rf2; mask=rf2<=R^2;
exactFine(mask)=rf2(mask);
lims=[min([g(:);Unum(:)]),max([g(:);Unum(:)])];
figure('Name','EJIIM - Poisson solution','Color','w');
subplot(1,2,1); surf(XF,YF,exactFine,'EdgeColor','none');
title('Exact solution'); xlabel('x'); ylabel('y'); zlabel('u');
xlim([0 2]); ylim([0 2]); zlim(lims); caxis(lims); view(40,30); colorbar;
subplot(1,2,2); surf(X,Y,Unum,'EdgeColor','none');
title('EJIIM numerical solution'); xlabel('x'); ylabel('y'); zlabel('u');
xlim([0 2]); ylim([0 2]); zlim(lims); caxis(lims); view(40,30); colorbar;
figure('Name','EJIIM - central cross-section','Color','w');
[~,mid]=min(abs(x-1));
plot(xf,exactFine(:,101),'r:','LineWidth',2.5); hold on;
plot(x,Unum(:,mid),'ko','MarkerSize',5,'LineWidth',1.2);
xline(1-R,'b--'); xline(1+R,'b--'); grid on;
xlabel('x'); ylabel('u(x,1)'); title('Central cross-section y=1');
legend('Exact','Numerical','Location','best');
