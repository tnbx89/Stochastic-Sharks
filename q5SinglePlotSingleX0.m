%EM Euler-Maruyama method on linear SDE
%
% SDE is dX = (X-X^3) dt + c dW, X(0) = Xzero,
% where c = 0.5 and Xzero = 1.
%
% Discretized Brownian path over [0,1] has dt = 2^(-8).
% Euler-Maruyama uses timestep Dt = R*dt.

% Sorry for the disgusting file name

% Set up
randn('state',70)
cs = [0.5 1]; % problem parameters
T = 100;
R = 1; Dt = 2^(-8); L = T/Dt; % L EM steps of size Dt = R*dt
N = R*T/Dt; dt = T/N;
dW = sqrt(Dt)*randn(1,N); % Brownian increments
Xzero = 0.5; % X_0

% EM method
figure; hold on;
for n = 1:length(cs)
    c = cs(n);
    Xem = [Xzero zeros(1,L)]; % preallocate for efficiency
    Xtemp = Xzero;
    for j = 2:L
        Winc = sum(dW(R*(j-1)+1:R*j));
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp^3) + c*Winc;
        Xem(j) = Xtemp;
    end
    subplot(2,1,n)
    plot(0:Dt:T, Xem,'DisplayName', sprintf('X_0 = %.1f',Xzero))
    yline(1,'r--','LineWidth',1.5); yline(-1,'r--','LineWidth',1.5); yline(0,'k:','LineWidth',1.5)
    set(gca, 'FontSize', 28)
    xlabel('t','FontSize',28)
    ylabel('X','FontSize',30,'Rotation',0,'HorizontalAlignment','right')
    subtitle(sprintf('c = %g', c), 'FontSize', 24)
    grid on
end
hold off