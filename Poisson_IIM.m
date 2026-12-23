% ============================================================
% 2D Poisson circular interface problem - IIM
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

%% Nine-point Taylor-matching IIM variant
[DI,DJ]=ndgrid(-1:1,-1:1); DI=DI(:); DJ=DJ(:);
AI=A; bI=b;
for iy=2:N
    for ix=2:N
        % All nine stencil points must be on the same side to be regular.
        idsX=ix+DI; idsY=iy+DJ;
        ids=sub2ind(size(X),idsX,idsY);
        out=~inside(ids);
        if all(out) || ~any(out), continue; end
        k=(iy-2)*n+ix-1;
        theta=atan2(Y(ix,iy)-1,X(ix,iy)-1);
        c=cos(theta); s=sin(theta);
        Gx=1+R*c; Gy=1+R*s;
        dx=X(ids)-Gx; dy=Y(ids)-Gy;
        xi=c*dx+s*dy; eta=-s*dx+c*dy;
        Mat=[ones(1,9); xi'; eta'; (xi.^2/2)'; ...
             (xi.*eta)'; (eta.^2/2)'];
        lambda=pinv(Mat)*[0;0;0;1;0;1];
        % Expand all points relative to the inside branch.
        % J=u_plus-u_minus from prescribed jumps (exact quadratic).
        J=-3*xi-3*xi.^2-3*eta.^2;
        % Matching the inside branch requires f_minus=4, even if P is outside.
        rhs=4+sum(lambda(out).*J(out));
        AI(k,:)=0;
        for m=1:9
            jx=idsX(m); jy=idsY(m);
            if jx==1 || jx==N+1 || jy==1 || jy==N+1
                rhs=rhs-lambda(m)*g(jx,jy);
            else
                AI(k,(jy-2)*n+jx-1)=lambda(m);
            end
        end
        bI(k)=rhs;
    end
end
U=AI\bI;

%% Reconstruct solution and report errors
Unum=g; Unum(2:N,2:N)=reshape(U,n,n);
err=abs(Unum-g); interior=err(2:N,2:N);
fprintf('IIM: N=%d, h=%.5f\n',N,h);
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
figure('Name','IIM - Poisson solution','Color','w');
subplot(1,2,1); surf(XF,YF,exactFine,'EdgeColor','none');
title('Exact solution'); xlabel('x'); ylabel('y'); zlabel('u');
xlim([0 2]); ylim([0 2]); zlim(lims); caxis(lims); view(40,30); colorbar;
subplot(1,2,2); surf(X,Y,Unum,'EdgeColor','none');
title('IIM numerical solution'); xlabel('x'); ylabel('y'); zlabel('u');
xlim([0 2]); ylim([0 2]); zlim(lims); caxis(lims); view(40,30); colorbar;
figure('Name','IIM - central cross-section','Color','w');
[~,mid]=min(abs(x-1));
plot(xf,exactFine(:,101),'r:','LineWidth',2.5); hold on;
plot(x,Unum(:,mid),'ko','MarkerSize',5,'LineWidth',1.2);
xline(1-R,'b--'); xline(1+R,'b--'); grid on;
xlabel('x'); ylabel('u(x,1)'); title('Central cross-section y=1');
legend('Exact','Numerical','Location','best');
