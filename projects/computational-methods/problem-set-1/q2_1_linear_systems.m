% Computational Methods (McGill University), Problem Set 1: Question 2.1

% Question 2

A = [ 54  14 -11   2; % defines matrix from question
      14  50  -4  29;
     -11  -4  55  22;
       2  29  22  95];
b = [1;1;1;1]; % defines vector from question

% (a)
[L,U,P] = lu(A); % factors A out as per LU decomposition
x_LU = U \ (L \ (P*b)); % solves using factors created above

disp("x_LU =") % prints the output
disp(x_LU)

% (b)
D  = diag(diag(A));  % first diag takes into vector second makes it a matrix
R  = A - D;                 % R = L+U (everything except diagonal)

x  = zeros(4,1);            % initial guess
tol = 5e-5;                 % safe for ~4 sig figs
maxit = 1000000;     % cap on iterations

for k = 1:maxit
    x_new = D \ (b - R*x); % compute iteration

    % stop criterion, close to LU reference
    if norm(x_new - x_LU, inf) < tol
        break
    end

    x = x_new; % if not update and continue
end

x_J = x_new; % store solutions and iterations
it_J = k;

% prints the solution in a nice message
fprintf('Gauss-Jacobi iteration converged to the solution\n');
fprintf('[%.4f  %.4f  %.4f  %.4f]^T\n', x_J(1), x_J(2), x_J(3), x_J(4));
fprintf('after %d iterations.\n', it_J);

% does it match LU solution?
if norm(x_LU - x_J, inf) < tol
    fprintf('Jacobi solution matches LU solution to 4 significant digits.\n')
else
    fprintf('Jacobi solution does NOT match LU solution.\n')
end

% (c)

D_L = tril(A);               % D+L
U_u = triu(A,1);             % strictly upper part

for k = 1:maxit
    x_new = D_L \ (b - U_u*x); % perfrom the iteration

    if norm(x_new - x_LU, inf) < tol % same stopping rule
        break
    end

    x = x_new; % same
end

x_GS = x_new; % save answer as before
it_GS = k;

% prints message
fprintf('Gauss-Seidel iteration converged to the solution\n');
fprintf('[%.4f  %.4f  %.4f  %.4f]^T\n', x_GS(1), x_GS(2), x_GS(3), x_GS(4));
fprintf('after %d iterations.\n', it_GS);

% does it match LU?
if norm(x_LU - x_GS, inf) < tol
    fprintf('Seidel solution matches LU solution to 4 significant digits.\n')
else
    fprintf('Seidel solution does NOT match LU solution.\n')
end
