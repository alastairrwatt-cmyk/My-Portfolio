% Computational Methods (McGill University), Problem Set 1: Question 2.2

% Exercise 2.2 timing comparison

rng(0);                 % reproducible random numbers
n = 100;

A = randn(n,n);         % create random matrix
b = randn(n,1);         % create random vector

reps_list = [1 10 50];      % number of repetitions for timing

for reps = reps_list % only loop over values 1, 10 and 50

    % (a) Backslash each time
    tic
    for i = 1:reps % solve 'reps' amount of times
        x = A \ b; % method
    end
    T_a = toc; % returns elapsed seconds

    % (b) Reuse LU factorization each time
    tic
    [L,U,P] = lu(A);              % setup cost
    for i = 1:reps
        x = U \ (L \ (P*b));        % method solve cost
    end
    T_b = toc;


    % (c) Reuse inverse each time
    tic
    Ainv = inv(A);                % setup cost
    for i = 1:reps
        x = Ainv * b;             % method solve cost
    end
    T_c = toc;

% prints results
    fprintf('\nRepetitions = %d\n', reps);
    fprintf(' (a) A\\b time       = %.6e s\n', T_a);
    fprintf(' (b) LU reuse time   = %.6e s\n', T_b);
    fprintf(' (c) inv(A)*b time   = %.6e s\n', T_c);

end
