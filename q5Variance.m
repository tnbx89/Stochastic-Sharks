%EM Euler-Maruyama method on linear SDE
%
% SDE is dX = (X-X^3) dt + c dW, X(0) = Xzero,
% where c = 0.1 and Xzero = 1.

% Set up
randn('state',100)
c = 2; % problem parameters
T = 100;
R = 1; Dt = 2^(-8); L = T/Dt; % L EM steps of size Dt = R*dt
numPaths = 1000; % The number of Brownian increments used
numXZeros = 4; % The number of starting values

% X_0 in [-2 2]
Xzeros = linspace(-2,2,numXZeros);
figure; hold on;
for Xzero=Xzeros
    Xtemp = Xzero*ones(1,numPaths);
    XVars = zeros(1,L+1);
    XVars(1) = Xzero;
    for j = 1:L
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp.^3) + c*sqrt(Dt)*randn(1,numPaths);
        XVars(j+1) = var(Xtemp);
    end
    plot(0:Dt:T,XVars, '--b', 'LineWidth',2,'DisplayName', sprintf('c = %d',c))
end

c=4;
for Xzero=Xzeros
    Xtemp = Xzero*ones(1,numPaths);
    XVars = zeros(1,L+1);
    XVars(1) = Xzero;
    for j = 1:L
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp.^3) + c*sqrt(Dt)*randn(1,numPaths);
        XVars(j+1) = var(Xtemp);
    end
    plot(0:Dt:T,XVars, '--r', 'LineWidth',2,'DisplayName', sprintf('c = %d',c))
end

% % X_0 in [-5 0]
% Xzeros = linspace(-5,0,numPaths);
% for Xzero=Xzeros
%     Xems = zeros(1,L,numPaths);
%     XemAvgs = zeros(1,L);
%     Xtemp = Xzero;
%     for j = 1:L
%         for n=1:numPaths
%             Winc = sum(dWs(1,R*(j-1)+1:R*j,n));
%             Xtemp = Xtemp + Dt*(Xtemp - Xtemp^3) + c*Winc;
%             Xems(1,j,n) = Xtemp;
%         end
%         XemAvgs(j) = mean(Xems(:,j,:));
%     end
%     plot(0:Dt:T,[Xzero,XemAvgs], '--', 'LineWidth',1.5,'DisplayName', sprintf('X_0 = %.1f',Xzero))
% end

xlabel('t','FontSize',12)
ylabel('Var[X]','FontSize',16,'Rotation',0,'HorizontalAlignment','right')
% title(sprintf('X_0 \\in [-5,5], averaged across %d Brownian paths, c=%g',numPaths, c))
set(gca, 'FontSize', 36)
% ylim([-0.5 1.5])
legend('c = 2', '', '', '', 'c = 4', 'Location', 'southeast')
grid on
hold off
