% Figure 1
theta = 1;
c = 0.5;
X0 = 2;
dt = 0.01;
T = 20;
M = 3000;
N = round(T/dt);
t = (0:N)*dt;
Z = randn(M,N);
dW = sqrt(dt)*Z;
X_OU = zeros(M,N+1);
X_BM = zeros(M,N+1);
X_OU(:,1) = X0;
X_BM(:,1) = X0;
for n = 1:N
    X_OU(:,n+1) = X_OU(:,n) - theta*X_OU(:,n)*dt + c*dW(:,n);
    X_BM(:,n+1) = X_BM(:,n) + c*dW(:,n);
end
% Average over all M paths at each time step
mean_OU = mean(X_OU,1);
mean_BM = mean(X_BM,1);
figure(1);
% First subplot: Ornstein-Uhlenbeck process
subplot(1,2,1);
plot(t,X_OU(1:8,:)','LineWidth',0.9, ...
    'HandleVisibility','off');
hold on;
h1 = plot(t,mean_OU,'k--','LineWidth',1.5, ...
    'DisplayName','Mean (all paths)');
hold off;
xlabel('Time, t');
ylabel('X(t)');
title('Restoring drift: f(X) = -\theta X');
legend(h1,'Location','best');
grid on;
% Second subplot: Brownian motion
subplot(1,2,2);
plot(t,X_BM(1:8,:)','LineWidth',0.9, ...
    'HandleVisibility','off');
hold on;
h2 = plot(t,mean_BM,'k--','LineWidth',1.5, ...
    'DisplayName','Mean (all paths)');
hold off;
xlabel('Time, t');
ylabel('X(t)');
title('No drift: f(X) = 0');
legend(h2,'Location','best');
grid on;



% Figure 2

r = 1-theta*dt;
mean_theta_sim = X0*r.^(0:N);
var_theta_sim = c^2*dt*(1-r.^(2*(0:N)))/(1-r^2);
mean_theta_limit = X0*exp(-theta*t);
var_theta_limit = (c^2/(2*theta))*(1-exp(-2*theta*t));
mean_0_theory = X0*ones(size(t));
var_0_theory = c^2*t;

sample_mean_theta = mean(X_OU,1);
sample_var_theta = var(X_OU,1,1);
sample_mean_0 = mean(X_BM,1);
sample_var_0 = var(X_BM,1,1);

figure(2);
subplot(1,2,1);
plot(t,sample_mean_theta,'b','LineWidth',1.1); hold on;
plot(t,sample_mean_0,'Color',[0.2 0.6 0.2],'LineWidth',1.1);
plot(t, 0*ones(size(t)), 'm-.', 'LineWidth', 1.1);hold off;
xlabel('Time, t'); ylabel('Ensemble mean');
title('Mean across independent paths');
legend('f=-(theta)X simulation','f=0 simulation','long-term f=-(theta)X','Location','best');
grid on;

subplot(1,2,2);
plot(t,sample_var_theta,'b','LineWidth',1.1); hold on;
plot(t,sample_var_0,'Color',[0.2 0.6 0.2],'LineWidth',1.1);
plot(t,(c^2/(2*theta))*ones(size(t)),'m-.','LineWidth',1.1);
hold off;
xlabel('Time, t');
ylabel('Variance across paths');
title('Variance across independent paths');
legend('f=-(theta)X simulation','f=0 simulation',...
    'long-term f=-(theta)X','Location','best');
grid on;


% Figure 3

Z_one = randn(1,N);
theta_values = [1 5 20];
c_values = [1 5 10];

figure(3);
clf;

% First subplot: Vary theta
subplot(1,2,1);
hold on;
for q = 1:3
    theta_q = theta_values(q);
    X = zeros(1,N+1);
    X(1) = X0;

    for n = 1:N
        X(n+1) = X(n) - theta_q*X(n)*dt + c*sqrt(dt)*Z_one(n);
    end

    plot(t,X,'LineWidth',1.0);
end
hold off;

xlabel('Time, t');
ylabel('X(t)');
title('Changing \theta (c = 0.5)');
legend('\theta = 1','\theta = 5','\theta = 20','Location','best');
grid on;

% Second subplot: Vary c
subplot(1,2,2);
hold on;
for q = 1:3
    c_q = c_values(q);
    X = zeros(1,N+1);
    X(1) = X0;

    for n = 1:N
        X(n+1) = X(n) - theta*X(n)*dt + c_q*sqrt(dt)*Z_one(n);
    end

    plot(t,X,'LineWidth',1.0);
end
hold off;

xlabel('Time, t');
ylabel('X(t)');
title('Changing c (\theta = 1)');
legend('c = 1','c = 5','c = 10','Location','best');
grid on;
