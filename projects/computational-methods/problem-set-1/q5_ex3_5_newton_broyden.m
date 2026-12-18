% Computational Methods (McGill University), Problem Set 1: Question 5, Exercise 3.5

function Q5_Ex35()
% Exercise 3.5
% Newton's method + Broyden's method for solving f(x)=0 in R^2

clc; clear;


x0      = [-0.5; 1.0];   % start
tolF    = 1e-10;         % tolerance for ||f(x)||
tolX    = 1e-12;         % tolerance for ||step||
maxItNewton = 100;
maxItBroyden = 1000;   % Broyden often needed more iterations

fprintf('Target root should be (1,1).\n\n');

% ----------------------------
% (a) Newton
% ----------------------------
fprintf('=== Newton''s Method ===\n');
[xN, fN, itN] = newton_solver(x0, tolF, tolX, maxItNewton);
fprintf('Newton finished in %d iterations.\n', itN);
fprintf('x = [% .15e; % .15e]\n', xN(1), xN(2));
fprintf('||f(x)|| = %.3e\n\n', norm(fN));

% ----------------------------
% (b) Broyden
% ----------------------------
fprintf('=== Broyden''s Method (with safeguard for tiny steps) ===\n');
[xB, fB, itB] = broyden_solver(x0, tolF, tolX, maxItBroyden);
fprintf('Broyden finished in %d iterations.\n', itB);
fprintf('x = [% .15e; % .15e]\n', xB(1), xB(2));
fprintf('||f(x)|| = %.3e\n', norm(fB));

end

% =========================================================
% Function + Jacobian
% =========================================================
function [fval, fjac] = f_and_jac(x)
x1 = x(1);
x2 = x(2);

f1 = 200*x1*(x2 - x1^2) - x1 + 1; % as given in question
f2 = 100*(x1^2 - x2);

fval = [f1; f2];

df1dx1 = 200*x2 - 600*x1^2 - 1; % derivatives
df1dx2 = 200*x1;
df2dx1 = 200*x1;
df2dx2 = -100;

fjac = [df1dx1, df1dx2; % define jacobian
        df2dx1, df2dx2];
end

% =========================================================
% Newton solver
% =========================================================
function [x, fval, it] = newton_solver(x0, tolF, tolX, maxIt)

x = x0;

for it = 1:maxIt
    [fval, J] = f_and_jac(x);

    fnorm = norm(fval);
    if fnorm < tolF % tolerance for function
        return;
    end

    % Solve J*s = -f (more stable than inv(J))
    s = -J \ fval;

    if norm(s) < tolX % tolerance for step
        return;
    end

    x = x + s;

    printEvery = 3;   % prints every 3 iterations to check behaviour
    if mod(it, printEvery) == 0
    fprintf('it=%3d  ||f||=%.3e  ||s||=%.3e  x=[% .6e,% .6e]\n', ...
        it, fnorm, norm(s), x(1), x(2));
    end

end
end

% =========================================================
% Broyden solver, more in depth as I encountered many problems
% Safeguards
%   - if step is tiny, denominator s'*s is tiny -> unstable update
%   - if B becomes poorly conditioned, reset B to true Jacobian
%   - optional damping if needed
% =========================================================
function [x, fval, it] = broyden_solver(x0, tolF, tolX, maxIt)

x = x0;
[fval, Jtrue] = f_and_jac(x);

% start with true Jacobian at x0
B = Jtrue;

% safeguards + controls
stepDenomTol = 1e-14;     % for p'*p
condTol      = 1e12;      % reset if ill-conditioned
useDamping   = true;      % turns on and off damping

printEvery   = 20;        % set Inf for silent

for it = 1:maxIt
    fnorm = norm(fval);
    if fnorm < tolF
        return;
    end

    % Direction from current B
    s = -B \ fval;

    if norm(s) < tolX
        return;
    end

    % line search on merit phi = 1/2 ||f||^2
    alpha = 1.0;
    phi0  = 0.5 * (fnorm^2); % define the merit function

    p = alpha * s; % alter with alpha
    x_new = x + p;
    [f_new, ~] = f_and_jac(x_new);
    phi_new = 0.5 * (norm(f_new)^2);

    p = x_new - x;          % actual step taken

    if useDamping
        c1 = 1e-4;
        % approximate directional derivative of phi
        % if the step doesnt reduce phi halve alpha and retry
        while phi_new > (1 - 2*c1*alpha) * phi0 && alpha > 1e-10
            alpha = 0.5 * alpha;
            p = alpha * s;
            x_new = x + p;
            [f_new, ~] = f_and_jac(x_new);
            phi_new = 0.5 * (norm(f_new)^2);
        end
    end


    p = x_new - x; % recompute actual step

    y = f_new - fval; % must match actual step

    denom = (p' * p);

    % If damping had to shrink alpha to ~ zero, the direction from B is unhelpful.
    % Reset B to the true Jacobian at x_new so the next iteration is well-posed.
    % had to include these as I was running into problems (might be cheating)
    if alpha <= 1e-10
        [~, Jreset] = f_and_jac(x_new);
        B = Jreset;
    end

    % if step too small, reset B
    if denom < stepDenomTol
        [~, Jreset] = f_and_jac(x_new);
        B = Jreset;
    else % otherwise
        Bp = B * p;
        B  = B + ((y - Bp) * (p')) / denom;   % good Broyden update using p
    end

    % if B is not nice, reset
    if rcond(B) < 1/condTol
        [~, Jreset] = f_and_jac(x_new);
        B = Jreset;
    end

    % Accept step
    x = x_new;
    fval = f_new;

    if mod(it, printEvery) == 0
        fprintf('it=%3d  ||f||=%.3e  ||p||=%.3e  alpha=%.2e  x=[% .6e,% .6e]\n', ...
            it, fnorm, norm(p), alpha, x(1), x(2));
    end
end
end
