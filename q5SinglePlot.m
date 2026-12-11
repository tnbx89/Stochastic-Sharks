%EM Euler-Maruyama method on linear SDE
%
% SDE is dX = (X-X^3) dt + c dW, X(0) = Xzero,
% where c = 0.5 and Xzero = 1.
%
% Discretized Brownian path over [0,1] has dt = 2^(-8).
% Euler-Maruyama uses timestep Dt = R*dt.

% Set up
randn('state',70)
c = 0.5; % problem parameters
T = 10;
N = 2^8; dt = T/N;
dW = sqrt(dt)*randn(1,N); % Brownian increments
R = 1; Dt = R*dt; L = N/R; % L EM steps of size Dt = R*dt

% X_0 in [-2 2]
Xzeros = linspace(-2,2,10); Xzeros = [0, Xzeros];
figure; hold on;
yline(1,'r'); yline(-1,'r');
for Xzero=Xzeros
    Xem = zeros(1,L); % preallocate for efficiency
    Xtemp = Xzero;
    for j = 1:L
        Winc = sum(dW(R*(j-1)+1:R*j));
        Xtemp = Xtemp + Dt*(Xtemp - Xtemp^3) + c*Winc;
        Xem(j) = Xtemp;
    end
    if Xzero == 0
        p0 = plot(0:Dt:T,[Xzero,Xem], 'LineWidth',2,'DisplayName', 'X_0 = 0');
    else
        plot(0:Dt:T,[Xzero,Xem], '--', 'LineWidth',2)
    end
end
xlabel('t')
ylabel('X','Rotation',0,'HorizontalAlignment','right')
% title('X_0 \in [-5,5]')
set(gca, 'Fontsize', 26)
legend(p0)
grid on
hold off