import numpy as np
from scipy.optimize import brentq
from equilibrium import solve_steady_state, capital_supply
from calibration import calibrate_beta

# The lecture's economy: M1's household, alpha = 0.3, delta = 0.06, equal cohorts.
base = dict(J=60, J_R=45, beta=0.96, sigma=2.0, tau=0.0, repl=0.4, a_max=25.0, n_a=60,
            alpha=0.3, delta=0.06, damping=0.5, tol=1e-6)
mu = np.full(base["J"], 1 / base["J"])


def test_capital_market_clears():
    """Households supply exactly the capital stock the loop returns: K = sum_j mu_j a_j."""
    ss = solve_steady_state(base)
    K_supplied = mu @ ss["household"]["assets"][:-1]
    assert abs(K_supplied - ss["K"]) < 1e-12
    assert ss["household"]["assets"][-1] == 0.0


def test_payg_budget_balances():
    """Contributions pay this year's pensions, tau w L = b sum_{j > J_R} mu_j, and the wage
    cancels, so tau = repl x (retirees / L): 0.4 x 0.25 / 0.75 with equal cohorts."""
    ss = solve_steady_state(base)
    J_R = base["J_R"]
    retirees = mu[J_R:].sum()
    assert np.isclose(ss["tau"] * ss["w"] * ss["L"], ss["b"] * retirees, rtol=1e-12)
    assert np.isclose(ss["tau"], base["repl"] * retirees / ss["L"], rtol=1e-12)
    assert np.allclose(ss["household"]["income"][J_R:], ss["b"])


def test_resources_add_up():
    """Output net of depreciation is consumed: Y - delta K = C. A failure is a bug, not an insight."""
    ss = solve_steady_state(base)
    C = mu @ ss["household"]["consumption"]
    assert abs(ss["Y"] - base["delta"] * ss["K"] - C) < 1e-8


def test_two_guesses_one_answer():
    """From far too little capital and far too much, damping brings the loop to the same K."""
    K = solve_steady_state(base)["K"]
    for K0 in (0.2, 20.0):
        assert abs(solve_steady_state(base, K0)["K"] - K) < 10 * base["tol"]


def test_gauss_seidel_matches_root_finding():
    """Card 7: brentq on the excess supply K_new(K) - K, with a bracket that excludes the
    trivial root K = 0, finds the same capital stock as the loop."""
    K = solve_steady_state(base)["K"]
    K_root = brentq(lambda K: capital_supply(K, base)[0] - K, 0.5, 20.0, xtol=1e-8)
    assert abs(K_root - K) < 10 * base["tol"]


# --- Calibration ---


def test_calibrate_beta_recovers_beta():
    """K/Y rises strictly with beta, so the capital-output ratio identifies beta: generate K/Y
    at beta = 0.95, and calibrate_beta must recover 0.95 and hit that K/Y within 0.01."""
    true_beta = 0.95
    s = solve_steady_state({**base, "beta": true_beta})
    target = s["K"] / s["Y"]
    beta = calibrate_beta(base, target)
    s_hat = solve_steady_state({**base, "beta": beta})
    assert abs(beta - true_beta) < 1e-3
    assert abs(s_hat["K"] / s_hat["Y"] - target) < 0.01


# --- The economics of the pension ---


def test_payg_pension_crowds_out_capital():
    """A bigger pay-as-you-go pension means households need less private saving for retirement
    and pay a higher contribution rate while working, so in general equilibrium K falls, the
    firm's r = alpha (K/L)^(alpha - 1) - delta rises and w falls, over three values of repl."""
    results = [solve_steady_state({**base, "repl": repl}) for repl in (0.2, 0.4, 0.6)]
    K = np.array([s["K"] for s in results])
    r = np.array([s["r"] for s in results])
    w = np.array([s["w"] for s in results])
    assert np.all(np.diff(K) < 0)
    assert np.all(np.diff(r) > 0)
    assert np.all(np.diff(w) < 0)