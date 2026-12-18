# Life-cycle household on an asset grid, at given prices.

#Three features, each switched off by default:
  #1. funded pension      params["pension"] = "funded"   (default "repl")
  #3. age-varying return  params["r_gap_ret"] > 0        (default 0.0)
  #5. second income type  params["income_type"] = "graduate"   (default "baseline")
#Extension 9, My Future Fund, also switched off by default: the taxes tau_L and tau_K and
#the enrolment age j_enrol (params); theta, T, tau_T and payout (prices), all zero unless
#given; and j0, a0, which start the simulated life part-way through (default 0 and 0.0).


import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar

PROFILES = {
    "baseline": (0.06, 0.0012),
    "graduate": (0.10, 0.0020),
}

def efficiency_profile(J, J_R, income_type="baseline"):
    """Efficiency e_j by age, normalised to mean one over working ages, zero when retired."""
    g1, g2 = PROFILES[income_type]
    j = np.arange(1, J + 1)
    e = np.exp(g1 * j - g2 * j**2)
    e = e / e[:J_R].mean()
    e[J_R:] = 0.0
    return e

def pension(params, w, e):
    """Pension b per retired period."""
    J, J_R = params["J"], params["J_R"]
    if params.get("pension", "repl") == "funded":
        # Feature 1: b (J - J_R) = tau w sum_{j <= J_R} e_j, no interest on contributions
        return params["tau"] * w * e[:J_R].sum() / (J - J_R)
    return params["repl"] * w * e[:J_R].mean()

# Income profile is extended to include the My Future Fund features. 

def income_profile(params, w, theta=0.0, T=0.0, payout=0.0, tau_T=0.0):
    """Income y_j: (1 - tau - tau_L - tau_T - theta) w e_j while working, the pension b when
    retired, the fund's payout at the first retired age, less the lump-sum top-up tax T at
    every age. theta is charged only from age j_enrol. w, theta, T and tau_T may be a single
    number or one value per age (a transition); every new input defaults to zero."""
    J, J_R = params["J"], params["J_R"]
    w = np.full(J, w, dtype=float)                 # a wage by age; a single number still works
    e = efficiency_profile(J, J_R, params.get("income_type", "baseline"))
    enrol = np.arange(J) >= params.get("j_enrol", 0)
    y = (1 - params["tau"] - params.get("tau_L", 0.0) - tau_T - theta * enrol) * w * e
    y[J_R:] = pension(params, w[J_R:], e)
    y[J_R] += payout                               # My Future Fund paid out at 66
    y -= T                                         # lump-sum top-up tax at every age
    return y


def return_profile(params, r):
    """Gross return R_j on assets carried into age j.

    Feature 3: retired ages earn r - r_gap_ret. With r_gap_ret = 0 this is
    1 + r at every age. Extension: the return is taxed at tau_K (default 0), and r may
    be one value per age (a transition).
    """
    R = np.full(params["J"], 1 + (1 - params.get("tau_K", 0.0)) * np.asarray(r, dtype=float))
    R[params["J_R"]:] -= params.get("r_gap_ret", 0.0)
    return R

def utility(c, sigma):
    """Utility function"""
    return np.log(c) if sigma == 1.0 else c ** (1 - sigma) / (1 - sigma)


def solve_household(params, prices):
    """Solve the life-cycle household on the asset grid at given prices, and simulate one
    life from age j0 with assets a0 (params; default 0 and 0.0, that is from a_1 = 0)."""
    R = return_profile(params, prices["r"])
    w = prices["w"]
    J, beta, sigma = params["J"], params["beta"], params["sigma"]
    a = np.linspace(0.0, params["a_max"], params["n_a"])
    y = income_profile(params, w, prices.get("theta", 0.0), prices.get("T", 0.0),
                       prices.get("payout", 0.0), prices.get("tau_T", 0.0))

    # backward induction
    V = np.zeros((J + 1, len(a)))                  # V[J] = 0 is the terminal condition
    policy_idx = np.zeros((J, len(a)), dtype=int)
    for j in range(J - 1, -1, -1):                 # last age first
        c = R[j] * a[:, None] + y[j] - a[None, :]  # rows: a today; columns: a' choices
        u = np.full(c.shape, -np.inf)
        u[c > 0] = utility(c[c > 0], sigma)
        value = u + beta * V[j + 1][None, :]
        policy_idx[j] = value.argmax(axis=1)
        V[j] = value.max(axis=1)

    # simulate one life from age j0 with assets a0 (default: from a_1 = 0)
    assets = [params.get("a0", 0.0)]
    cons = []
    for j in range(params.get("j0", 0), J):
        a_next = np.interp(assets[-1], a, a[policy_idx[j]])
        cons.append(R[j] * assets[-1] + y[j] - a_next)
        assets.append(a_next)

    return {
        "a_grid": a,
        "V": V,
        "policy": a[policy_idx],
        "assets": np.array(assets),
        "consumption": np.array(cons),
        "income": y,
    }

def best_saving(cash, V_next, a_grid, beta, sigma, xatol=1e-10):
    """Best a' for one state, chosen anywhere in [a_grid[0], a_grid[-1]]"""
    objective = lambda ap: -(utility(cash - ap, sigma) + beta * V_next(ap))
    upper = min(cash - 1e-10, a_grid[-1])          # c > 0, and never beyond the grid
    res = minimize_scalar(objective, bounds=(a_grid[0], upper), method="bounded",
                          options={"xatol": xatol})
    # The bounded method never returns its bound, so check the borrowing
    # constraint a' = a_grid[0] explicitly (Lecture 6: "check the boundary").
    at_bound = objective(a_grid[0])
    if at_bound <= res.fun:
        return a_grid[0], -float(at_bound)
    return res.x, -float(res.fun)

def solve_household_continuous(params, prices, xatol=1e-10):
    """Solve the life-cycle household with a' chosen continuously, and simulate one life
    from age j0 with assets a0 (params; default 0 and 0.0, that is from a_1 = 0)."""
    R = return_profile(params, prices["r"])
    w = prices["w"]
    J, beta, sigma = params["J"], params["beta"], params["sigma"]
    a = np.linspace(0.0, params["a_max"], params["n_a"])
    y = income_profile(params, w, prices.get("theta", 0.0), prices.get("T", 0.0),
                       prices.get("payout", 0.0), prices.get("tau_T", 0.0))
    if (y <= 0).any():
        # e.g. a funded pension with tau = 0: at a = 0 nothing is affordable, V = -inf,
        # and PCHIP cannot interpolate -inf. The grid solver copes; this one stops here.
        raise ValueError("income is zero at some age, so V = -inf at a = 0; "
                         "solve_household_continuous needs y_j > 0 at every age")

    # backward induction
    V = np.zeros((J + 1, len(a)))                  # V[J] = 0 is the terminal condition
    policy = np.zeros((J, len(a)))
    for j in range(J - 1, -1, -1):                 # last age first
        V_next = PchipInterpolator(a, V[j + 1])    # built once per age
        for i, ai in enumerate(a):
            policy[j, i], V[j, i] = best_saving(R[j] * ai + y[j], V_next, a, beta, sigma, xatol)

    # simulate one life from age j0 with assets a0, reading the policy between grid points
    assets = [params.get("a0", 0.0)]
    cons = []
    for j in range(params.get("j0", 0), J):
        a_next = np.interp(assets[-1], a, policy[j])
        cons.append(R[j] * assets[-1] + y[j] - a_next)
        assets.append(a_next)

    return {
        "a_grid": a,
        "V": V,
        "policy": policy,
        "assets": np.array(assets),
        "consumption": np.array(cons),
        "income": y,
    }

def euler_errors(sol, params, prices):
    """Relative Euler-equation errors along a simulated path, from age j0 + 1 to J - 1."""
    R = return_profile(params, prices["r"])
    beta, sigma = params["beta"], params["sigma"]
    c = sol["consumption"]
    c_implied = (beta * R[params.get("j0", 0) + 1:] * c[1:] ** (-sigma)) ** (-1 / sigma)
    errors = 1 - c_implied / c[:-1]
    binds = sol["assets"][1:-1] <= sol["a_grid"][0]
    return errors, binds

