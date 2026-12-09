theta = 1;
X0 = 1;
c = 1;

N = 1200;

dtNear = [1.99, 2.01];

% Figure 4

figure(4);
clf;
hold on;

colors = lines(length(dtNear));

for k = 1:length(dtNear)

    dt = dtNear(k);
    a = 1 - theta*dt;
    E_X = zeros(N+1,1);
    E_X(1) = X0;
    for n = 1:N
        E_X(n+1) = a*E_X(n);
    end
    semilogy(0:N, abs(E_X), ...
        'LineWidth', 1.5, ...
        'Color', colors(k,:));

end

xlabel('Number of timesteps, n');
ylabel('E[X_n] (logarithmic scale) x10^{-4}');

title('Expected value of X_n on either side of the boundary');

legend('\Delta t = 1.99', ...
'\Delta t = 2.01', ...
'Location', 'northwest');

ax = gca;
ax.YTickLabel = compose('%.1f', ax.YTick/1e4);

xlim([0 N]);
grid on;
box on;
hold off;


% Figure 5 and 6

theta = 1;
c = 0.5;
dtValues = [1.999, 2.000, 2.001];
Nshort = 50;
Nlong = 2000;
figure(5);
clf;
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% Figure 5

nexttile;
hold on;

for k = 1:length(dtValues)
    dt = dtValues(k);
    a = 1-theta*dt;
    v = zeros(Nshort+1,1);
    for n = 1:Nshort
        v(n+1) = a^2*v(n) + c^2*dt;
    end
    plot(0:Nshort,v,'LineWidth',1.8);

end

xlabel('Number of timesteps, n');
ylabel('Expected variance, Var(X_n)');
title('Short simulation (N = 50)');
legend('\Delta t = 1.999', ...
'\Delta t = 2.000', ...
'\Delta t = 2.001', ...
'Location','northwest');

grid on;
box on;
hold off;


% Figure 6

nexttile;
hold on;

for k = 1:length(dtValues)
    dt = dtValues(k);
    a = 1-theta*dt;
    v = zeros(Nlong+1,1);
    for n = 1:Nlong
        v(n+1) = a^2*v(n) + c^2*dt;
    end
    semilogy(0:Nlong,v,'LineWidth',1.8);

end

xline(Nshort,'--','End of short simulation');
xlabel('Number of timesteps, n');
ylabel('Expected variance, Var(X_n) (log scale)');
title('Long simulation (N = 2000)');

legend('\Delta t = 1.999', ...
'\Delta t = 2.000', ...
'\Delta t = 2.001', ...
'Location','north');

grid on;
box on;
hold off;
