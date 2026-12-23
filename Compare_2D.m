% Circular interface problem on [0,2] x [0,2]
% Interface: r = 0.5, r = sqrt((x-1)^2+(y-1)^2).
% PDE: Laplace(u) = 0 on either side of the interface.
% Jump convention: outside minus inside; outward normal.
% [u] = 0, [u_n] = -2.
% Exact solution: u = 1 for r <= 0.5;
%                 u = 1 - log(r/0.5) for r > 0.5.
% Dirichlet boundary values are given by the exact solution.
% Single grid: N = 40 intervals per direction, h = 0.05.
% Compare all three methods on the same grid.
% Keep the three solver files in the same folder as this script.
clear; clc; close all;
[X,Y,U_FDM,U_exact,eF,rF] = FDM_2D(false);
[~,~,U_IIM,~,eI,rI] = IIM_2D(false);
[~,~,U_EJIIM,~,eE,rE] = EJIIM_2D(false);
Method = {'FDM';'IIM-style';'EJIIM'};
MaxError = [eF;eI;eE]; RMSError = [rF;rI;rE];
ErrorTable = table(Method,MaxError,RMSError);
disp(ErrorTable);
SolutionTable = table(X(:),Y(:),U_exact(:),U_FDM(:),U_IIM(:),U_EJIIM(:), ...
    'VariableNames',{'x','y','Exact','FDM','IIM','EJIIM'});
solutions = {U_FDM,U_IIM,U_EJIIM};
allU = [U_exact(:);U_FDM(:);U_IIM(:);U_EJIIM(:)];
limits = [min(allU)-0.05,max(allU)+0.05];
figure('Name','Comparison of three methods','Color','w');
for k = 1:3
    subplot(1,3,k);
    hs = surf(X,Y,solutions{k},'EdgeColor','none','FaceAlpha',0.8); hold on;
    he = mesh(X,Y,U_exact,'EdgeColor',[0.15 0.15 0.15],'FaceColor','none');
    xlabel('x'); ylabel('y'); zlabel('u'); title(Method{k});
    legend([hs he],{'Numerical','Exact'},'Location','best');
    xlim([0 2]); ylim([0 2]); zlim(limits); caxis(limits);
    view(45,30); grid on;
end
