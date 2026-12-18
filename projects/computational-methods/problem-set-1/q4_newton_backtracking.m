% Computational Methods (McGill University), Problem Set 1: Question 4

function [x, k] = Q4(x0, tol, maxit)
% find the unique root of f(x)=log(x) using Newton's method with backtracking.
% Inputs
%   x0    initial guess (must be > 0)
%   tol   tolerance for |f(x)|
%   maxit maximum iterations

% Outputs:
%   x     approximate root
%   k     number of iterations used

x0 = 25
tol = 1e-6
maxit = 100000

    if x0 <= 0 % domain check needed for log
        error('Initial guess x0 must be positive.');
    end

    % function and derivative
    f  = @(x) log(x);
    fp = @(x) 1./x;

    % merit function
    phi = @(x) 0.5*(f(x)^2);

    % Backtracking parameters
    rho = 0.5;     % shrink factor
    x = x0;

    for k = 1:maxit

        fx = f(x);

        % Convergence test
        if abs(fx) < tol
            fprintf('Root = %.1f:\n',x)
            fprintf('Number of iterations = %.1f\n',k)
            return
        end

        % Newton direction
        p = -fx / fp(x);

        % Backtracking line search
        alpha = 1.0;

        % keep shrinking alpha until:
        % (1) next x stays in domain: x + alpha*p > 0
        % (2) merit function decreases: phi(next) < phi(current)
        while (x + alpha*p) <= 0 || phi(x + alpha*p) >= phi(x)
            alpha = rho * alpha;

            % safety stop (prevents infinite loop) and for myself when
            % coding it
            if alpha < 1e-16
                error('Backtracking failed: step size became too small.');
            end
        end

        % Accept step
        x = x + alpha*p;
    end

    error('Newton method did not converge within maxit iterations.');
end
