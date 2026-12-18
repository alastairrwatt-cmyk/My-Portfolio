% Computational Methods (McGill University), Problem Set 2: Question 3

clear; clc; close all;

f = @(x) exp(-x.^2);

n = 15;                  % 15 nodes
deg = n - 1;             % degree 14 polynomial
xFine = linspace(-1,1,2000).';
yTrue = f(xFine); % calculates actual values

% 1) Naive polynomial interpolation
x_eq = linspace(-1,1,n).'; % using [-1,1] for all for easier comparison
y_eq = f(x_eq); % evaluates at nodes

% Solve in monomial basis using polyfit/polyval
p_naive = polyfit(x_eq, y_eq, deg);
y_naive = polyval(p_naive, xFine);
err_naive = y_naive - yTrue;

%2) Chebyshev polynomial interpolation
j = (1:n)';
x_cheb = cos((2*j - 1) * pi / (2*n));   % Chebyshev nodes on [-1,1]
y_cheb = f(x_cheb);

% build Chebyshev matrix T(:,k+1) = T_k(x_cheb), k=0,...,n-1
T = zeros(n,n); % creates matrix
T(:,1) = 1; % T_0(x) = 1
if n >= 2
    T(:,2) = x_cheb;
end % T_1(x) = x
for k = 3:n
    T(:,k) = 2*x_cheb .* T(:,k-1) - T(:,k-2);
end % full 15 x 15 matrix

% Solve for Chebyshev coefficients
a = T \ y_cheb; % solves T * a = y_cheb

% Evaluate on fine grid
Tf = zeros(length(xFine), n); % very large matrix
Tf(:,1) = 1;
if n >= 2
    Tf(:,2) = xFine;
end
for k = 3:n
    Tf(:,k) = 2*xFine .* Tf(:,k-1) - Tf(:,k-2);
end % true values

y_chebpoly = Tf * a;
err_cheb = y_chebpoly - yTrue;

% 3) Linear spline interpolation
y_linear = interp1(x_eq, y_eq, xFine, 'linear');
err_linear = y_linear - yTrue;

% 4) Cubic spline interpolation
% MATLAB spline() is standard cubic spline
y_cubic = spline(x_eq, y_eq, xFine);
err_cubic = y_cubic - yTrue;

% Plot the approximants
figure;
plot(xFine, yTrue, 'k-', 'LineWidth', 2); hold on;
plot(xFine, y_naive, '--', 'LineWidth', 1.3);
plot(xFine, y_chebpoly, '-', 'LineWidth', 1.3);
plot(xFine, y_linear, ':', 'LineWidth', 1.6);
plot(xFine, y_cubic, '-.', 'LineWidth', 1.4);
plot(x_eq, y_eq, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
legend('True f(x)=e^{-x^2}', 'Naive polynomial', 'Chebyshev polynomial', ...
       'Linear spline', 'Cubic spline', 'Nodes', 'Location', 'best');
title('15-node approximants on [-1,1]');
xlabel('x'); ylabel('Function value');
grid on;

%%Plot the errors
figure;
plot(xFine, err_naive, 'LineWidth', 1.3); hold on;
plot(xFine, err_cheb, 'LineWidth', 1.3);
plot(xFine, err_linear, 'LineWidth', 1.3);
plot(xFine, err_cubic, 'LineWidth', 1.3);
yline(0,'k-');
legend('Naive polynomial error', 'Chebyshev polynomial error', ...
       'Linear spline error', 'Cubic spline error', 'Location', 'best');
title('Interpolation errors: approximant minus true function');
xlabel('x'); ylabel('Error');
grid on;

% Display max absolute errors
fprintf('Max |error|, naive polynomial   = %.6e\n', max(abs(err_naive)));
fprintf('Max |error|, Chebyshev poly    = %.6e\n', max(abs(err_cheb)));
fprintf('Max |error|, linear spline     = %.6e\n', max(abs(err_linear)));
fprintf('Max |error|, cubic spline      = %.6e\n', max(abs(err_cubic)));
