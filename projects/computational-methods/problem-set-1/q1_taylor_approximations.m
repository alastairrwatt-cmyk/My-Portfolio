% Computational Methods (McGill University), Problem Set 1: Question 1

    % define the function f(x) and its Taylor approximations
f = @(x) 1 - exp(-2*x);    % original function f(x)
T1 = @(x) 2*x;             % first-order Taylor approx around 0
T2 = @(x) 2*x - 2*x.^2;    % second-order Taylor approx around 0

% Create 500 equally spaced points in the interval [-1, 1]
x = linspace(-1, 1, 500);

% evaluate the function and approximations on this grid
y_f  = f(x);
y_T1 = T1(x);
y_T2 = T2(x);

% plot all three on the same figure with different colours
plot(x, y_f, 'b-', 'LineWidth', 2);       % f(x) in blue solid line
hold on;
plot(x, y_T1, 'r--', 'LineWidth', 1.5);   % T1(x) in red dashed line
plot(x, y_T2, 'g:', 'LineWidth', 1.5);    % T2(x) in green dotted line
hold off;
legend('f(x) = 1 - e^{-2x}', '1st-order Taylor', '2nd-order Taylor');
xlabel('x'); ylabel('y');
title('f(x) and Taylor Approximations around x=0');
grid on;
