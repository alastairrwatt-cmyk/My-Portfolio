% Computational Methods (McGill University), Problem Set 1: Question 5, Exercise 3.3

% sourced from question

delta = 0; % continuous dividend yield
tau   = 1; % time to maturity in years
K     = 1.1; % strike
S     = 1; % spot price today
r     = 0.08; % continuous compunded risk-free interest rate
V_mkt = 0.0728; % the observed market option price

[sigma_hat, it] = ImpVol(S, K, tau, r, delta, V_mkt); % calls function where sigma_hat is the implied
% volatality estimate and it is number of newton iterations

fprintf("Implied volatility = %.12f (iterations = %d)\n", sigma_hat, it);
fprintf("Check price: BSVa1 = %.10f\n", BSVa1(S,K,tau,r,delta,sigma_hat)); % just to confirm it matches


function [sigma, it] = ImpVol(S, K, tau, r, delta, V_mkt, sigma0, tol, maxIt)
%ImpVol Implied volatility for a call using Newton's method.

% Required inputs are above
%   S, K, tau, r, delta, V_mkt

% Can change these below when needed
%   sigma0 initial guess
%   tol    tolerance on |V_model - V_mkt| (default 1e-10)
%   maxIt  max iterations (default 100)

% Outputs:
%   sigma implied vol
%   it    iterations used

% just to have a fail safe if optional inputs arent provided
    if nargin < 7 || isempty(sigma0), sigma0 = 1; end
    if nargin < 8 || isempty(tol),    tol    = 1e-10; end
    if nargin < 9 || isempty(maxIt),  maxIt  = 100; end

    sigma = sigma0; % start iterations at given sigma

    for it = 1:maxIt
        V_model = BSVa1(S, K, tau, r, delta, sigma);
        f = V_model - V_mkt; % define root finding function

        if abs(f) < tol % if within tolerance stop
            fprintf("Converged: sigma = %.12f after %d iterations\n", sigma, it);
            return
        end

        sqrtT = sqrt(tau); % square root tau

        % d as defined in question
        d = ( log(exp(-delta*tau)*S) - log(exp(-r*tau)*K) )/(sigma*sqrtT) ...
            + 0.5*sigma*sqrtT;

        % V partial defined from question
        vega = S*exp(-delta*tau)*sqrt(tau/(2*pi))*exp(-0.5*d^2);

        if abs(vega) < 1e-14 % just to protect against divison by ~0
            error("Vega too small; Newton update unstable. Try a different sigma0.");
        end

        sigma = sigma - f/vega; % newton step

        % enforce sigma > 0
        if sigma <= 0
            sigma = 1e-8;
        end
    end
% if did not converge display
    error("Newton did not converge in %d iterations (last sigma=%.6g).", maxIt, sigma);
end


function V = BSVa1(S, K, tau, r, delta, sigma)
%BSVa1  Black-Scholes call option value using CompEcon cdfn for N(0,1) CDF
%as instructed

% Inputs
%   S     - spot price
%   K     - strike
%   tau   - time to maturity
%   r     - risk-free rate
%   delta - continuous dividend yield
%   sigma - volatility

% Output
%   V     call option value

    if tau <= 0 % ensuring positivity
        error("tau must be > 0");
    end
    if sigma <= 0
        error("sigma must be > 0");
    end

    sqrtT = sqrt(tau);

    % d again
    d = ( log(exp(-delta*tau)*S) - log(exp(-r*tau)*K) )/(sigma*sqrtT) ...
        + 0.5*sigma*sqrtT;

    % Use CompEcon Toolbox standard normal CDF
    Phi_d  = cdfn(d);
    Phi_d2 = cdfn(d - sigma*sqrtT);

    V = exp(-delta*tau)*S*Phi_d - exp(-r*tau)*K*Phi_d2; % exactly as defined in question
    % in order to check call option value
end
