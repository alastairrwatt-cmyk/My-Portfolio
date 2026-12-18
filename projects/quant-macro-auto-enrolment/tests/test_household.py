import numpy as np
from household import solve_household, solve_household_continuous, euler_errors

base = dict(J=60, J_R=45, beta=0.96, sigma=2.0, tau=0.0, repl=0.4, a_max=25.0, n_a=300)
prices = {"r": 0.04, "w": 1.0}

def test_two_period_log_matches_closed_form():
    """J = 2, log utility, constraint slack: s = y1 - (y1 + y2/R) / (1 + beta)."""
    params = dict(J=2, J_R=1, beta=0.96, sigma=1.0, tau=0.0, repl=0.4, a_max=2.0, n_a=2001)
    prices = {"r": 0.04, "w": 1.0}
    sol = solve_household(params, prices)
    R = 1 + prices["r"]
    y1, y2 = sol["income"]
    s_closed = y1 - (y1 + y2 / R) / (1 + params["beta"])
    s_grid = sol["assets"][1]
    spacing = params["a_max"] / (params["n_a"] - 1)
    assert s_closed > 0
    assert abs(s_grid - s_closed) <= spacing


    # --- Feature 1: funded pension ---
 
def test_funded_pension_pays_back_contributions():
    """Total pension received equals total contributions paid (no interest)."""
    params = {**base, "pension": "funded", "tau": 0.1}
    sol = solve_household(params, prices)
    y, J_R, tau = sol["income"], params["J_R"], params["tau"]
    contributions = tau / (1 - tau) * y[:J_R].sum()   # tau w e_j, from net pay (1 - tau) w e_j
    receipts = y[J_R:].sum()
    assert np.isclose(receipts, contributions)
 
 
def test_funded_pension_crowds_out_private_saving():
    """A higher contribution rate buys a bigger pension, so private wealth falls."""
    peaks = [solve_household({**base, "pension": "funded", "tau": t}, prices)["assets"].max()
             for t in (0.05, 0.10, 0.15)]
    assert peaks[0] > peaks[1] > peaks[2]
 
 
# --- Feature 3: lower return in retirement ---
 
 
def test_lower_retirement_return_tilts_retirement_consumption_down():
    """Euler: c_{j+1}/c_j = (beta R_{j+1})^(1/sigma), so a lower R in retirement
    makes consumption fall faster while retired."""
    J_R = base["J_R"]
    growth = []
    for gap in (0.0, 0.02, 0.04):
        c = solve_household({**base, "r_gap_ret": gap}, prices)["consumption"]
        growth.append(np.diff(np.log(c[J_R:])).mean())
    assert growth[0] > growth[1] > growth[2]
 
 
# --- Feature 5: graduate income profile ---
 
 
def test_graduates_start_saving_later_and_retire_with_more():
    """Steeper earnings: constrained for longer when young, more wealth at retirement."""
    J_R = base["J_R"]
    a_base = solve_household(base, prices)["assets"]
    a_grad = solve_household({**base, "income_type": "graduate"}, prices)["assets"]
    first_saving = lambda a: np.argmax(a[1:] > 0)
    assert first_saving(a_grad) > first_saving(a_base)
    assert a_grad[J_R] > a_base[J_R]


# --- Part C: continuous choice ---


def test_continuous_two_period_log_matches_closed_form():
    """The grid test's closed form, now hit far inside one grid spacing."""
    params = dict(J=2, J_R=1, beta=0.96, sigma=1.0, tau=0.0, repl=0.4, a_max=2.0, n_a=51)
    sol = solve_household_continuous(params, prices)
    R = 1 + prices["r"]
    y1, y2 = sol["income"]
    s_closed = y1 - (y1 + y2 / R) / (1 + params["beta"])
    spacing = params["a_max"] / (params["n_a"] - 1)
    assert s_closed > 0
    assert abs(sol["assets"][1] - s_closed) < 1e-3 * spacing


def test_euler_errors_along_path_beat_the_grid():
    """Test Euler Error"""
    rel_grid, binds_grid = euler_errors(solve_household(base, prices), base, prices)
    sol = solve_household_continuous(base, prices)
    rel, binds = euler_errors(sol, base, prices)
    log_grid = np.log10(np.abs(rel_grid[~binds_grid]))
    log_cont = np.log10(np.abs(rel[~binds]))
    assert binds.any() and (~binds).any()
    assert log_cont.max() < -4
    assert log_cont.max() < log_grid.max()
    assert log_cont.mean() < log_grid.mean()
    assert (rel[binds] <= 0).all()
    assert sol["policy"].max() < base["a_max"]

def test_continuous_value_never_below_grid_value():
    """The continuous choice set contains every grid point, and PCHIP is exact at the
    nodes, so V_continuous >= V_grid at every age and grid state."""
    for income_type in ("baseline", "graduate"):
        params = {**base, "income_type": income_type}
        V_grid = solve_household(params, prices)["V"]
        V_cont = solve_household_continuous(params, prices)["V"]
        gap = V_cont - V_grid
        assert gap.min() >= -1e-10, (f"{income_type}: V_cont below V_grid at "
                                     f"{(gap < -1e-10).sum()} nodes, by up to {-gap.min():.1e}")

    