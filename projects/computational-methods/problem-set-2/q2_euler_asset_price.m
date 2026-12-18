% Computational Methods (McGill University), Problem Set 2: Question 2

clc;
clear;
close all;

% Parameters
D = 1;
rho = 0.04;
T = 100;

% number of steps
N = 100;              % increase N for better accuracy
h = T / N;

% time grid
t = linspace(0, T, N+1);

% Exact solution
P_exact = (D/rho) * (1 - exp(-rho * (T - t)));

% euler approximation
P_euler = zeros(1, N+1);

% Terminal condition: P(T) = 0
P_euler(N+1) = 0;

% Backward Euler stepping in time
for n = N+1:-1:2
    P_euler(n-1) = (1 - h * rho) * P_euler(n) + h * D;
end

% Plot
figure;
plot(t, P_exact, 'b-', 'LineWidth', 2);
hold on;
plot(t, P_euler, 'r--', 'LineWidth', 2);
xlabel('t');
ylabel('P(t)');
title('Exact and Euler Approximate Asset Price');
legend('Exact solution', 'Euler approximation', 'Location', 'best');
grid on;
