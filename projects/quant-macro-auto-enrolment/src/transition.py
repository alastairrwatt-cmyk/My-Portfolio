"""Extension 9: the transition from the economy without My Future Fund to the economy with it.

Every cohort alive between start_year and t_bar is solved on its own sequence of prices and
policy, and all of them at once: one backward sweep over age, with a golden-section search
on whole (group, cohort, asset) arrays and PCHIP on next age's value.
The capital path is found by collocation: its values in the node years are the unknowns,
PCHIP in time fills in the years between, and damped Gauss-Seidel makes the capital
households supply equal the guess in the node years. Fallback will probably have to be used.

Index conventions. Model age j = 0, ..., J - 1 is real age 21, ..., 80. Year t = 0 is
start_year (2026). Cohort c is aged j in year t = c + j, so c = -(J - 1), ..., t_bar - 1 covers
everyone alive from 2026 to t_bar; it is born in start_year + c - 21. Group 0 is enrolled in
My Future Fund, group 1 is not.
"""

import numpy as np
from scipy.interpolate import PchipInterpolator

from equilibrium import (cohort_sizes, contribution_rate, fund_profile, fund_return,
                         labour_supply, prices, top_up_tax)
from household import efficiency_profile, euler_errors, income_profile, return_profile, utility

GOLDEN = (np.sqrt(5) - 1) / 2
FIRST_AGE = 21


# --- The policy ------------------------------------------------

def theta_path(params, years):
    """theta_t by calendar year: zero before the first step, then each step's rate from its year."""
    years = np.asarray(years)
    theta = np.zeros(years.shape)
    for year, rate in params.get("theta_steps", ()):
        theta[years >= year] = rate
    return theta


# --- Numerical tools, on whole arrays -----------------------------------------------------

def pchip_slopes(y, h):
    """PCHIP slopes at the nodes of a uniform grid with spacing h, along the last axis, as
    scipy's PchipInterpolator sets them: the harmonic mean of the two neighbouring secants
    (zero where they differ in sign or one is zero), and the three-point formula at the ends."""
    m = np.diff(y, axis=-1) / h
    m0, m1 = m[..., :-1], m[..., 1:]
    same_sign = (np.sign(m0) == np.sign(m1)) & (m0 != 0) & (m1 != 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        harmonic = 2.0 / (1.0 / m0 + 1.0 / m1)
    d = np.zeros_like(y)
    d[..., 1:-1] = np.where(same_sign, harmonic, 0.0)
    d[..., 0] = _end_slope(m[..., 0], m[..., 1])
    d[..., -1] = _end_slope(m[..., -1], m[..., -2])
    return d


def _end_slope(m0, m1):
    """PCHIP's end slope on a uniform grid, kept shape-preserving."""
    d = (3 * m0 - m1) / 2
    d = np.where(np.sign(d) != np.sign(m0), 0.0, d)
    return np.where((np.sign(m0) != np.sign(m1)) & (np.abs(d) > 3 * np.abs(m0)), 3 * m0, d)


def pchip_eval(y, d, h, x):
    """The PCHIP interpolant with node values y and slopes d (last axis, grid 0, h, 2h, ...)
    at the points x, which share y's leading axes: each row is read at its own points."""
    n = y.shape[-1]
    k = np.clip((x / h).astype(int), 0, n - 2)
    t = x / h - k
    rows = np.arange(y.size // n).reshape(y.shape[:-1] + (1,)) * n
    flat = (rows + k).ravel()                      # flat indices: faster than take_along_axis
    y_flat, d_flat = y.ravel(), d.ravel()
    y0, y1 = y_flat[flat].reshape(x.shape), y_flat[flat + 1].reshape(x.shape)
    d0, d1 = d_flat[flat].reshape(x.shape), d_flat[flat + 1].reshape(x.shape)
    t2, t3 = t * t, t * t * t
    return ((2 * t3 - 3 * t2 + 1) * y0 + (t3 - 2 * t2 + t) * h * d0
            + (3 * t2 - 2 * t3) * y1 + (t3 - t2) * h * d1)

def golden_vec(f, lo, hi, tol=1e-10):
    """Maximise f elementwise on [lo, hi] by golden-section search on whole arrays:
    every element takes the same number of steps, enough to shrink the widest bracket below
    tol. Returns the maximiser and the maximum."""
    width = float(np.max(hi - lo))
    n_steps = max(int(np.ceil(np.log(tol / width) / np.log(GOLDEN))), 1) if width > tol else 1
    a, b = lo.copy(), hi.copy()
    x1, x2 = b - GOLDEN * (b - a), a + GOLDEN * (b - a)
    f1, f2 = f(x1), f(x2)
    for _ in range(n_steps):
        left = f1 > f2                             # the maximum lies in [a, x2]
        a, b = np.where(left, a, x1), np.where(left, x2, b)
        x_new = np.where(left, b - GOLDEN * (b - a), a + GOLDEN * (b - a))
        f_new = f(x_new)
        x1, x2, f1, f2 = (np.where(left, x_new, x2), np.where(left, x1, x_new),
                          np.where(left, f_new, f2), np.where(left, f1, f_new))
    x = (a + b) / 2
    return x, f(x)


# --- Every cohort on the path, at once ----------------------------------------------------

def solve_cohorts(K_path, p, ss_old):
    """Every cohort alive from start_year to t_bar, both groups, on its own prices and policy.

    K_path[t], t = 0, ..., t_bar, is capital in year start_year + t. K_path[0] is the old
    steady state's (capital cannot jump), and K_path[t_bar] holds from then on. Cohorts alive
    in start_year start there at their age j0, with the old steady state's assets a0 and no
    fund: the reform is a surprise, with perfect foresight after it.

    Returns each cohort's life (assets, consumption, fund), its value at (j0, a0), and by year
    the capital households supply, K^s_t, with the other aggregates the identities need."""
    J, J_R, T = p["J"], p["J_R"], p["t_bar"]
    beta, sigma, phi = p["beta"], p["sigma"], p.get("phi", 1.0)
    mu, L = cohort_sizes(p), labour_supply(p)
    e = efficiency_profile(J, J_R, p.get("income_type", "baseline"))
    enrol = np.arange(J) >= p.get("j_enrol", 0)
    C = T + J - 1                                  # cohorts c = -(J - 1), ..., T - 1
    c = np.arange(-(J - 1), T)
    t_ext = np.arange(-(J - 1), T + J - 1)         # every year any of them lives
    years = p["start_year"] + t_ext

    # prices and policy in every year: the old steady state before 2026, the path, then K_new
    K_ext = np.asarray(K_path, dtype=float)[np.clip(t_ext, 0, T)]
    r, w = prices(K_ext, p)
    theta = np.where(t_ext >= T, p.get("theta_ss", 0.0), theta_path(p, years) * (t_ext >= 0))
    s = p.get("top_up_share", 1 / 6) * theta
    R_F = fund_return(r, p)

    # the fund of an enrolled member of each cohort: it depends only on prices
    F = np.zeros((C, J + 1))
    for j in range(J_R):
        F[:, j + 1] = R_F[c + J - 1 + j] * F[:, j] + (theta + s)[c + J - 1 + j] * w[c + J - 1 + j] * e[j] * enrol[j]
    payout = R_F[c + J - 1 + J_R] * F[:, J_R]

    # the top-up and the tax that pays for it, year by year
    F_agg = np.zeros(T)
    for j in range(J):
        F_agg += mu[j] * F[J - 1 - j: J - 1 - j + T, j]
    T_ext, tau_T_ext, cost = np.zeros(len(t_ext)), np.zeros(len(t_ext)), np.zeros(len(t_ext))
    on_path = (t_ext >= 0) & (t_ext < T)
    T_path, tau_T_path, cost[on_path] = top_up_tax(w[on_path], r[on_path], F_agg, theta[on_path], p)
    T_ext[on_path], tau_T_ext[on_path] = T_path, tau_T_path
    after = t_ext >= T                             # the steady state at K_path[T]
    F_ss, _ = fund_profile(r[-1], w[-1], p.get("theta_ss", 0.0), p)
    T_ss, tau_T_ss, cost_ss = top_up_tax(w[-1], r[-1], mu @ F_ss, p.get("theta_ss", 0.0), p)
    T_ext[after], tau_T_ext[after], cost[after] = T_ss, tau_T_ss, cost_ss

    # each cohort's income and return by age, from the household's own functions
    hh_p = {**p, "tau": contribution_rate(p)}
    y = np.empty((2, C, J))
    R = np.empty((C, J))
    for i in range(C):
        life = slice(i, i + J)                     # cohort c = i - (J - 1) lives years c, ..., c + J - 1
        y[0, i] = income_profile(hh_p, w[life], theta[life], T_ext[life], payout[i], tau_T_ext[life])
        y[1, i] = income_profile(hh_p, w[life], 0.0, T_ext[life], 0.0, tau_T_ext[life])
        R[i] = return_profile(hh_p, r[life])
    if (y <= 0).any():
        raise ValueError("income is zero or negative at some age: V = -inf at a = 0")

    # where each cohort starts: in 2026 at age j0 with old-steady-state assets, or newborn
    j0 = np.maximum(0, -c)
    a0 = np.where(c < 0, ss_old["household"]["assets"][j0], 0.0)

    # backward induction over age, every cohort and both groups together
    a_grid = np.linspace(0.0, p["a_max"], p["n_a"])
    h = a_grid[1] - a_grid[0]
    V_next = np.zeros((2, C, len(a_grid)))         # V_J = 0
    policy = np.empty((2, C, J, len(a_grid)))
    V0 = np.empty((2, C))
    zero = np.zeros_like(V_next)
    for j in range(J - 1, -1, -1):
        cash = R[None, :, j, None] * a_grid + y[:, :, j, None]
        d_next = pchip_slopes(V_next, h)

        def objective(ap):
            return utility(cash - ap, sigma) + beta * pchip_eval(V_next, d_next, h, ap)

        upper = np.minimum(cash - 1e-10, a_grid[-1])           # c > 0, never beyond the grid
        ap, v = golden_vec(objective, zero, upper)
        v_bound = objective(zero)                  # check the borrowing constraint (Lecture 6)
        at_bound = v_bound >= v
        policy[:, :, j] = np.where(at_bound, 0.0, ap)
        V_j = np.where(at_bound, v_bound, v)
        start = j0 == j
        if start.any():
            V_s = V_j[:, start]
            a_s = np.broadcast_to(a0[start][None, :, None], (2, start.sum(), 1))
            V0[:, start] = pchip_eval(V_s, pchip_slopes(V_s, h), h, a_s)[..., 0]
        V_next = V_j

    # simulate every life forward from (j0, a0), reading the policy between grid points
    assets = np.full((2, C, J + 1), np.nan)
    cons = np.full((2, C, J), np.nan)
    a_now = np.zeros((2, C))
    for j in range(J):
        a_now[:, j0 == j] = a0[j0 == j]
        live = j0 <= j
        k = np.clip((a_now / h).astype(int), 0, len(a_grid) - 2)
        frac = np.clip(a_now / h - k, 0.0, 1.0)
        pol = policy[:, :, j]
        lo = np.take_along_axis(pol, k[..., None], -1)[..., 0]
        hi = np.take_along_axis(pol, k[..., None] + 1, -1)[..., 0]
        a_next = lo + frac * (hi - lo)
        c_now = R[None, :, j] * a_now + y[:, :, j] - a_next
        assets[:, live, j], assets[:, live, j + 1] = a_now[:, live], a_next[:, live]
        cons[:, live, j] = c_now[:, live]
        a_now = a_next

    # aggregates by year t = 0, ..., T: what households hold, consume and carry forward
    held = phi * (assets[0, :, :J] + F[:, :J]) + (1 - phi) * assets[1, :, :J]
    carried = phi * (assets[0, :, 1:] + F[:, 1:]) + (1 - phi) * assets[1, :, 1:]
    private = phi * assets[0, :, :J] + (1 - phi) * assets[1, :, :J]
    eaten = phi * cons[0] + (1 - phi) * cons[1]
    K_supply, A, S, C_agg = np.zeros(T + 1), np.zeros(T), np.zeros(T), np.zeros(T)
    for j in range(J):
        rows = np.arange(T + 1) - j + J - 1        # the cohort aged j in each year
        ok = rows < C                              # (aged 0 in year T: holds nothing yet)
        K_supply[ok] += mu[j] * held[rows[ok], j]
        rows = rows[:T]
        A += mu[j] * private[rows, j]
        S += mu[j] * carried[rows, j]
        C_agg += mu[j] * eaten[rows, j]

    path = (t_ext >= 0) & (t_ext < T)
    r_t, w_t = r[path], w[path]
    G = p.get("tau_L", 0.0) * w_t * L + p.get("tau_K", 0.0) * r_t * K_supply[:T]
    return {
        "years": years[path], "K_path": np.asarray(K_path, dtype=float), "K_supply": K_supply,
        "r": r_t, "w": w_t, "theta": theta[path], "tau_T": tau_T_ext[path], "T": T_ext[path],
        "top_up_cost": cost[path], "F_agg": F_agg, "A": A, "S": S, "C": C_agg, "G": G,
        "resources": (r_t * K_supply[:T] + w_t * L - C_agg - G
                      - p.get("fee", 0.0) * phi * F_agg - (S - K_supply[:T])),
        "cohort": c, "birth_year": p["start_year"] + c - FIRST_AGE, "j0": j0, "a0": a0,
        "assets": assets, "consumption": cons, "fund": F, "payout": payout, "V0": V0,
        "a_grid": a_grid,
        # by year t_ext, so that each cohort's prices can be read off its diagonal
        "t_ext": t_ext, "r_ext": r, "w_ext": w, "theta_ext": theta, "T_ext": T_ext,
        "tau_T_ext": tau_T_ext,
    }

def cohort_prices(out, i, enrolled):
    """The prices and policy cohort i lives through, by age, as solve_household's prices dict.
    For the non-enrolled, theta and the payout are zero; they still pay T or tau_T."""
    J = out["assets"].shape[2] - 1
    life = slice(i, i + J)
    return {"r": out["r_ext"][life], "w": out["w_ext"][life],
            "theta": out["theta_ext"][life] if enrolled else 0.0,
            "T": out["T_ext"][life], "tau_T": out["tau_T_ext"][life],
            "payout": out["payout"][i] if enrolled else 0.0}


def path_euler_errors(out, p, floor=1e-6):
    """log10 |Euler error| along every cohort's path, both groups, at the ages where it saves,
    a' > floor (as in m3_calibration.ipynb), each with that cohort's own return at each age.
    Returns one array per group."""
    logs = []
    for g in (0, 1):
        errs = []
        for i, j0 in enumerate(out["j0"]):
            if j0 >= p["J"] - 1:
                continue
            sol = {"consumption": out["consumption"][g, i, j0:], "assets": out["assets"][g, i, j0:],
                   "a_grid": out["a_grid"]}
            rel, _ = euler_errors(sol, {**p, "j0": j0}, cohort_prices(out, i, g == 0))
            saves = sol["assets"][1:-1] > floor
            errs.append(np.log10(np.abs(rel[saves]) + 1e-17))
        logs.append(np.concatenate(errs))
    return logs


# --- Collocation on the capital path -------------------------------------

def node_times(p):
    """The node years as t = year - start_year; every year 1, ..., t_bar - 1 if node_years is None."""
    if p.get("node_years") is None:
        return np.arange(1, p["t_bar"])
    return np.asarray(p["node_years"]) - p["start_year"]


def path_from_nodes(K_nodes, p, K_old, K_new):
    """The capital path t = 0, ..., t_bar: PCHIP in time through K_old at t = 0, the node values,
    and K_new at t_bar."""
    t = np.concatenate([[0], node_times(p), [p["t_bar"]]])
    K = np.concatenate([[K_old], K_nodes, [K_new]])
    return PchipInterpolator(t, K)(np.arange(p["t_bar"] + 1))


def capital_supply_path(K_nodes, p, ss_old, K_new):
    """path_from_nodes, then solve_cohorts, then the capital supplied in the node years.
    Returns that supply and the full solution behind it."""
    out = solve_cohorts(path_from_nodes(K_nodes, p, ss_old["K"], K_new), p, ss_old)
    return out["K_supply"][node_times(p)], out


def gauss_seidel_path(supply, K_nodes0, damping=0.5, tol=1e-6, max_iter=200):
    """Damped Gauss-Seidel on a whole vector of node values: supply(K) is passed in,
    the domain check covers every node, and it stops on the largest gap. Returns the guess
    whose supply is within tol of it and the largest gap at each step."""
    K, gaps = np.asarray(K_nodes0, dtype=float), []
    for n in range(max_iter):
        K_new = supply(K)
        if not np.all(np.isfinite(K_new)) or np.any(K_new <= 0):
            raise RuntimeError(f"left the domain at step {n}")
        gaps.append(np.max(np.abs(K_new - K)))
        if gaps[-1] < tol:
            return K, np.array(gaps)
        K = damping * K_new + (1 - damping) * K
    raise RuntimeError(f"did not converge: largest gap {gaps[-1]:.1e} after {max_iter} steps")


def solve_transition(p, ss_old, ss_new, K_path0=None, damping=0.7, tol=1e-7, max_iter=100):
    """The general-equilibrium path: damped Gauss-Seidel on the node values until the largest
    gap is below tol. K_path0, a guess for the whole path t = 0, ..., t_bar, is read off at the
    node years; by default capital approaches K_new over about twenty years. damping = 0.7
    roughly halves the steps that 0.5 needs without zig-zagging; if the iteration fails anyway,
    it starts again at half the damping. Returns the full solution at the
    converged nodes, with the diagnostics."""
    t = node_times(p)
    if K_path0 is None:
        K_nodes0 = ss_new["K"] + (ss_old["K"] - ss_new["K"]) * np.exp(-t / 20)
    else:
        K_nodes0 = np.asarray(K_path0, dtype=float)[t]
    supply = lambda K: capital_supply_path(K, p, ss_old, ss_new["K"])[0]
    try:
        K_nodes, gaps = gauss_seidel_path(supply, K_nodes0, damping, tol, max_iter)
    except RuntimeError:                           # zig-zag or out of the domain: smaller steps
        damping = damping / 2
        K_nodes, gaps = gauss_seidel_path(supply, K_nodes0, damping, tol, 2 * max_iter)
    K_supply_nodes, out = capital_supply_path(K_nodes, p, ss_old, ss_new["K"])
    out.update(K_nodes=K_nodes, node_gap=np.max(np.abs(K_supply_nodes - K_nodes)),
               market_gap=np.max(np.abs(out["K_supply"] - out["K_path"])),
               gs_gaps=gaps, damping=damping, evaluations=len(gaps) + 1)
    return out


def fixed_price_path(p, ss_old):
    """The reform at the old steady state's prices: every cohort solved once, no outer loop."""
    return solve_cohorts(np.full(p["t_bar"] + 1, ss_old["K"]), p, ss_old)


# --- Welfare and the borrowing limit ---------------------------------

def cev(V_reform, V_base, sigma, beta=None, years_left=None):
    """The consumption equivalent: the rise in consumption at every remaining age
    of the baseline life that makes it as good as the reform, from V at (j0, a0) under each.
    With CRRA, lambda = (V_reform / V_base)^(1 / (1 - sigma)) - 1; with log utility,
    exp((V_reform - V_base) / sum_k beta^k) - 1 over the years left."""
    if sigma == 1.0:
        weight = (1 - beta ** years_left) / (1 - beta)
        return np.exp((V_reform - V_base) / weight) - 1
    return (V_reform / V_base) ** (1 / (1 - sigma)) - 1


def borrowing_age(sol, tol=1e-6):
    """The last age at which the borrowing limit a' = 0 binds early in life: the end of the
    first spell of ages that carry nothing forward. None if a household saves from 21."""
    saves = np.asarray(sol["assets"])[1:] > tol
    first_saving = int(np.argmax(saves))
    return None if first_saving == 0 else FIRST_AGE + first_saving - 1