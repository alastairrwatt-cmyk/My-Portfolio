"""The two-period test bench (SPEC.md, build step 1): a transition simple enough to solve
exactly, so the collocation machinery can be checked against it before the full model uses it.

Two-period OLG with log utility, one generation per period (so delta = 1), a pay-as-you-go
pension tau_p, and a fund: the young pay theta_t of the wage into it, and it pays back the
untaxed R_{t+1} theta_t w_t when they are old, while own saving earns the taxed return
1 + (1 - tau_K)(R - 1). The tax advantage makes the fund raise capital. Capital is own saving
plus the fund, K_{t+1} = s_t + theta_t w_t, with one young household per period. Saving
depends on next period's wage and return, so even the exact path needs one brentq per period.
"""

import numpy as np
from scipy.optimize import brentq

from transition import node_times, path_from_nodes

BENCH = dict(alpha=0.3, beta=0.9, tau_p=0.3, tau_K=0.3,
             theta_steps=((0, 0.05), (1, 0.10), (2, 0.15)), theta_ss=0.15,
             start_year=0, t_bar=40)


def firm_2p(K, b):
    """The wage and the gross return at K, with full depreciation: w = (1 - alpha) K^alpha,
    R = alpha K^(alpha - 1)."""
    return (1 - b["alpha"]) * K ** b["alpha"], b["alpha"] * K ** (b["alpha"] - 1)


def theta_2p(t, b):
    """theta in period t: zero before the first step, then each step's rate from its period."""
    theta = 0.0
    for period, rate in b["theta_steps"]:
        if t >= period:
            theta = rate
    return theta


def savings(w, w_next, R_next, theta, b):
    """The young's own saving with log utility, floored at zero:
    s = [beta y_1 - y_2 / R~'] / (1 + beta), with y_1 = (1 - tau_p - theta) w,
    y_2 = tau_p w' + R' theta w (the pension and the fund), and R~' = 1 + (1 - tau_K)(R' - 1)
    the return on own saving."""
    R_own = 1 + (1 - b["tau_K"]) * (R_next - 1)
    y1 = (1 - b["tau_p"] - theta) * w
    pv2 = (b["tau_p"] * w_next + R_next * theta * w) / R_own
    return np.maximum(0.0, (b["beta"] * y1 - pv2) / (1 + b["beta"]))


def supply_2p(K, K_next, theta, b):
    """Next period's capital, own saving plus the fund, when capital is K now and K_next then."""
    w, _ = firm_2p(K, b)
    w_next, R_next = firm_2p(K_next, b)
    return savings(w, w_next, R_next, theta, b) + theta * w


def steady_state_2p(theta, b):
    """K = supply_2p(K, K, theta): the steady state at a constant theta."""
    return brentq(lambda K: K - supply_2p(K, K, theta, b), 1e-6, 1.0, xtol=1e-14)


def two_period_transition_exact(b):
    """The exact path from the theta = 0 steady state, solved forward: in each period, the
    K_{t+1} that the young, expecting its wage and return, actually supply (one brentq each)."""
    K = [steady_state_2p(0.0, b)]
    for t in range(b["t_bar"]):
        theta = theta_2p(t, b)
        K.append(brentq(lambda x: x - supply_2p(K[-1], x, theta, b), 1e-8, 1.0, xtol=1e-14))
    return np.array(K)


def capital_supply_path_2p(K_nodes, b):
    """The bench's version of capital_supply_path: the guessed path through the nodes, then in
    each node period t the capital the young of t - 1 supply, given the guess at t - 1 and t."""
    K = path_from_nodes(K_nodes, b, steady_state_2p(0.0, b), steady_state_2p(b["theta_ss"], b))
    t = node_times(b)
    theta = np.array([theta_2p(s, b) for s in t - 1])
    return supply_2p(K[t - 1], K[t], theta, b)