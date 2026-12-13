%EM Euler-Maruyama method on linear SDE
%
% SDE is dX = (X-X^3) dt + cX dW, X(0) = Xzero,
% where c = 0.5 and Xzero = 1.
%
% Discretized Brownian path over [0,1] has dt = 2^(-8).
% Euler-Maruyama uses timestep Dt = R*dt.

% Set up
randn('state',70)
c = 0.5; % problem parameters
T = 10;
N = 2^10; dt = T/N;
dW = sqrt(dt)*randn(1,N); % Brownian increments
R = 1; Dt = R*dt; L = N/R; % L EM steps of size Dt = R*dt

% X_0 in [-2 2]
Xzeros = linspace(-2,2,20); Xzeros = [0, Xzeros];
figure; subplot(2,1,1); hold on;
yline(1,'r','LineWidth',1.5)
yline(-1,'r','LineWidth',1.5)
for Xzero=Xzeros
    Xem = zeros(1,L); % preallocate for efficiency
    Xtemp = Xzero;
    for j = 1:L
        Winc = sum(dW(R*(j-1)+1:R*j));
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp^3) + c*Xtemp*Winc;
        Xem(j) = Xtemp;
    end
    plot(0:Dt:T,[Xzero,Xem], '--', 'LineWidth', 1,'DisplayName', sprintf('X_0 = %.1f',Xzero))
end
set(gca, 'FontSize', 28)
xlabel('t', 'FontSize',28)
ylabel('X','Rotation',0,'HorizontalAlignment','right', 'FontSize', 30)
subtitle('c = 0.5', 'FontSize', 24)
grid on
hold off

c = 2;
T = 10;
N = 2^14; dt = T/N;
dW = sqrt(dt)*randn(1,N); % Brownian increments
R = 1; Dt = R*dt; L = N/R; % L EM steps of size Dt = R*dt
Xzeros = linspace(-2,2,20); Xzeros = [0, Xzeros];
subplot(2,1,2); hold on;
yline(1,'r','LineWidth',1.5)
yline(-1,'r','LineWidth',1.5)
for Xzero=Xzeros
    Xem = zeros(1,L); % preallocate for efficiency
    Xtemp = Xzero;
    for j = 1:L
        Winc = sum(dW(R*(j-1)+1:R*j));
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp^3) + c*Xtemp*Winc;
        Xem(j) = Xtemp;
    end
    plot(0:Dt:T,[Xzero,Xem], '--','DisplayName', sprintf('X_0 = %.1f',Xzero))
end
set(gca, 'FontSize', 28)
xlabel('t', 'FontSize',28)
ylabel('X','Rotation',0,'HorizontalAlignment','right', 'FontSize', 30)
subtitle('c = 2', 'FontSize', 24)
grid on
hold off