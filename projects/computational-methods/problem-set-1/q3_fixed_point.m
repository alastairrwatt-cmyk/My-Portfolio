% Computational Methods (McGill University), Problem Set 1: Question 3

b_Values = [-2, 0, 1, 2];    % array of b values to test
x_0 = 0.5;                   % initial guess
tol = 1e-6;                 % convergence tolerance
maxIter = 1000000;          % iteration stopper

for b = b_Values
    x_old = x_0;
    fprintf('Testing b = %.1f:\n', b); % prints small header line
    for k = 1:maxIter
        % apply the iteration formula
        x_new = 1 - b + b * x_old;
        % check if the change is small enough to declare convergence
        if abs(x_new - x_old) < tol
            fprintf('  Converged to %.4f after %d iterations.\n', x_new, k);
            break;
        end
        % update x
        x_old = x_new;
    end
    % if we exited the loop without converging, report that, mostly
    % for myself during construction
    if k == maxIter
        fprintf('  Did not converge within %d iterations (last x = %.4f).\n', maxIter, x_new);
    end
end
