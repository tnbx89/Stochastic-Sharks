%EM Euler-Maruyama method on linear SDE
%
% SDE is dX = (X-X^3) dt + c dW, X(0) = Xzero,
% where c = 0.1 and Xzero = 1.

% Set up
randn('state',100)
c = 0.5; % problem parameters
T = 1;
R = 1; Dt = 2^(-8); L = T/Dt; % L EM steps of size Dt = R*dt
numPaths = 1000; % The number of Brownian increments used
numXZeros = 8; % The number of starting values

% X_0 in [-2 2]
Xzeros = linspace(-2,2,numXZeros); Xzeros = [0 Xzeros];
figure; hold on;
for Xzero=Xzeros
    Xtemp = Xzero*ones(1,numPaths);
    XAvgs = zeros(1,L+1);
    XAvgs(1) = Xzero;
    for j = 1:L
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp.^3) + c*sqrt(Dt)*randn(1,numPaths);
        XAvgs(j+1) = mean(Xtemp);
    end
    plot(0:Dt:T,XAvgs, '--', 'LineWidth',2,'DisplayName', sprintf('X_0 = %.1f',Xzero))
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
ylabel('E[X]','FontSize',16,'Rotation',0,'HorizontalAlignment','right')
% title(sprintf('X_0 \\in [-2,2], averaged across %d Brownian paths, c = %g',numPaths, c))
set(gca, 'FontSize', 26)
grid on
hold off
