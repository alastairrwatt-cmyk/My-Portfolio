% Computational Methods (McGill University), Problem Set 1: Question 5, Exercise 3.7

function Q5_Ex37()
% Exercise 3.7
% 3 agents, 2 goods need t solve equilibrium prices p=[p1;p2] with normalization p1+p2=1
% using damped Newton with a finite-difference Jacobian.

% robustness features
%   - Inner lambda_i solved by bisection
%   - Damping/backtracking keeps prices positive and reduces ||F||.
%   - Finite-difference Jacobian avoids algebra mistakes

clc; clear;

% ------------------------------------------------------------
% Parameters from the table (i=1..3, j=1..2)
% ------------------------------------------------------------
a = [2.0, 1.5; % agent 1 has a_11 = 2.0 and a_12 = 1.5 etc
     1.5, 2.0;
     1.5, 2.0];

v = [-2.0, -0.5;
     -1.5, -0.5;
     -0.5, -1.5];

e = [2.0, 3.0;
     1.0, 2.0;
     4.0, 0.0];

E = sum(e,1)';   % total endowment by good: [E1; E2]

fprintf('Total endowments: E1=%.1f, E2=%.1f\n', E(1), E(2));

% ------------------------------------------------------------
% Initial guess for prices (must be positive and sum to 1)
% ------------------------------------------------------------
p = [0.5; 0.5];

% Tolerances / iteration cap
tolF  = 1e-10;     % stop when ||F|| < tolF
tolX  = 1e-12;     % or when ||step|| < tolX
maxIt = 200;        % classic max iterations

% ------------------------------------------------------------
% Damped/altered Newton iterations
% ------------------------------------------------------------
for it = 1:maxIt
    F = equilibrium_F(p, a, v, e, E); % complicated output
    Fn = norm(F);

    if Fn < tolF
        break;
    end

    J = fd_jacobian(@(pp) equilibrium_F(pp, a, v, e, E), p); % jacobian of F

    % classic newton step
    s = -J \ F;

    if norm(s) < tolX % step-size criteria
        break;
    end

    % backtracking line search to keep p>0 and decrease ||F||
    alpha = 1.0;
    while alpha > 1e-8
        p_new = p + alpha*s;

        if all(p_new > 0)
            F_new = equilibrium_F(p_new, a, v, e, E);
            if norm(F_new) <= (1 - 1e-4*alpha)*Fn % shrinks alpha until step actually improves
                break;
            end
        end

        alpha = 0.5*alpha;
    end % crucial segment to ensure we are always actually going somewhere

    p = p + alpha*s;
    % helpful to keep track of iterations, mostly for myself to actually
    % see in action
    fprintf('it=%3d  ||F||=%.3e  ||s||=%.3e  alpha=%.2e  p=[%.12f, %.12f]\n', ...
        it, Fn, norm(s), alpha, p(1), p(2));
end

% ------------------------------------------------------------
% Report results
% ------------------------------------------------------------
F = equilibrium_F(p, a, v, e, E);
fprintf('\n=== Solution ===\n');
fprintf('p1 = %.12f\n', p(1));
fprintf('p2 = %.12f\n', p(2));
fprintf('p1+p2 = %.12f\n', p(1)+p(2)); % should always equal to 1 for normalisation
fprintf('||F|| = %.3e\n\n', norm(F));

print_allocations(p, a, v, e, E);

end

% ============================================================
% equilibrium system F(p) = [Z1(p); p1+p2-1]
% ============================================================
function F = equilibrium_F(p, a, v, e, E)
p1 = p(1); p2 = p(2); % extract scalars

% guard against invalid prices
if p1 <= 0 || p2 <= 0
    F = [1e6; 1e6];
    return;
end

Xtot = [0;0]; % total demand
for i = 1:3
    xi = agent_demand(i, p, a, v, e);  % 2x1
    Xtot = Xtot + xi;
end

% just one clearing and normalisation condition needed
Z1     = Xtot(1) - E(1);   % excess demand good 1
normEq = p1 + p2 - 1;      % normalization

F = [Z1; normEq];
end

% ============================================================
% probably easier ways to do this but this is what I cam to
% agent i demand given prices p = [p1;p2]
% ============================================================
function xi = agent_demand(i, p, a, v, e)
p1 = p(1); p2 = p(2);
m  = p1*e(i,1) + p2*e(i,2);  % income is value of endowment at prices p

% Budget residual in lambda
% spending(lambda) - income, from Lagrangian
budget_res = @(lam) ...
    p1*( (lam*p1/a(i,1))^(1/v(i,1)) ) + ...
    p2*( (lam*p2/a(i,2))^(1/v(i,2)) ) - m;

% Bracket for lambda needs to be wide, (0, +inf)
% For very small lambda, 1/v < 0 makes x large => spending large => residual > 0.
% For very large lambda, x tiny => spending tiny => residual < 0.
lo = 1e-12; hi = 1e12;

flo = budget_res(lo);
fhi = budget_res(hi);

% widen and repair bracket if needed
if flo < 0
    lo = 1e-30;
    flo = budget_res(lo);
end
if fhi > 0
    hi = 1e30;
    fhi = budget_res(hi);
end

% Bisection
lam = sqrt(lo*hi);
for k = 1:250
    lam = sqrt(lo*hi);           % geometric midpoint
    fmid = budget_res(lam);     % hold midpoint

    if abs(fmid) < 1e-12      % stopping condition
        break;
    end

    if fmid > 0 % update if needs be
        lo = lam;
    else
        hi = lam;
    end
end

x1 = (lam*p1/a(i,1))^(1/v(i,1)); % where lambda was chosen to satisfy budget
x2 = (lam*p2/a(i,2))^(1/v(i,2));
xi = [x1; x2];
end

% ============================================================
% Finite-difference Jacobian (central differences)
% ============================================================
function J = fd_jacobian(Ffun, x)
n  = length(x);
fx = Ffun(x);
m  = length(fx);

J = zeros(m,n); % here n = 2 and m = 2

h_base = 1e-6; % makes relative when x(k) is big
for k = 1:n
    h = h_base * max(1, abs(x(k)));
    xp = x; xm = x;
    xp(k) = xp(k) + h;
    xm(k) = xm(k) - h;
    J(:,k) = (Ffun(xp) - Ffun(xm)) / (2*h); % approximates
end
end

% ============================================================
% Print equilibrium allocations and market clearing check
% ============================================================
function print_allocations(p, a, v, e, E)
fprintf('--- Allocations at p=[%.12f, %.12f] ---\n', p(1), p (2));
Xtot = [0;0];
for i = 1:3
    xi = agent_demand(i, p, a, v, e);
    Xtot = Xtot + xi;
    fprintf('Agent %d: x1=%.10f, x2=%.10f\n', i, xi(1), xi(2));
end
fprintf('Totals: X1=%.10f (E1=%.1f), X2=%.10f (E2=%.1f)\n', ...
    Xtot(1), E(1), Xtot(2), E(2));
fprintf('Excess: Z1=%.3e, Z2=%.3e (Z2 implied by Walras/normalization)\n', ...
    Xtot(1)-E(1), Xtot(2)-E(2));
end
