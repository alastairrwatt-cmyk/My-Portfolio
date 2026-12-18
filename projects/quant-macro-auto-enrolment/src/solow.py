"""Solow Model Complete"""
import numpy as np

def k_next(k, alpha=0.33, s=0.30, n=0.03, g=0.04, delta=0.15): 
    """Next Period Solow"""
    return s * k**alpha + (1 - delta - n - g) * k

def steady_state(alpha=0.33, s=0.30, n=0.03, g=0.04, delta=0.15): 
    """Steady State Solow"""
    return ( s / ( delta + n + g))**( 1 / (1 - alpha)) 

def simulate(k0, T, **params): 
    """Path of k from k0 for T periods (length T+1)."""
    path = [k0] 
    for t in range(T): 
        path.append(k_next(path[-1], **params)) 
    return np.array(path) 

def fixed_point(g, x0, tol=1e-8, max_iter=800): 
    """Iterate until we find the solution"""
    x = x0
    for it in range(max_iter): 
        x_new = g(x) 
        if abs(x_new - x) < tol: 
            return x_new, it + 1 
        x = x_new 
    raise RuntimeError(f"Does not converge after {max_iter} iterations.")

def steady_state_consumption(s=0.30, alpha=0.33, n= 0.03, g=0.04, delta=0.15):
    """Steady State Consumption"""
    kstar_new = steady_state(alpha=alpha, s=s, n=n, g=g, delta=delta)
    return (1-s)*(kstar_new)**alpha

def golden_rule_saving(s_grid, **params):
    """Golden Rule Saving"""
    c_grid = steady_state_consumption(s=s_grid, **params)
    i_max = np.argmax(c_grid)
    s_gold = s_grid[i_max]
    return s_gold


