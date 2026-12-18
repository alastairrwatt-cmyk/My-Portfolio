# Calibrating beta to the capital-output ratio.
#
# K/Y rises with beta, so solve K/Y(beta) - target = 0 by brentq on a bracket. Every
# evaluation is a whole steady state, which is why the method must be safe and frugal.
#
# The M3 calibration (m3_calibration.ipynb) as functions, plus Extension 9's parameters:
# params() has every extension key switched off so it is still the M3 economy; TAXES and
# MY_FUTURE_FUND hold the values the experiment uses (SPEC.md, section 4).

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from equilibrium import capital_supply, solve_steady_state

DATA = Path(__file__).resolve().parents[1] / "data"
KY_TARGET = 2.741   # CSO net capital stock less intangibles and transport / GNI*, 2025 (M3)

# The economy before the reform: the taxes the extension adds (SPEC.md, section 4)
TAXES = dict(
    tau_L=0.21,       # OECD Taxing Wages 2026: income tax, single worker on the average wage, 2025
    tau_K=0.33,       # DIRT on deposit interest, 33% (Revenue)
)

# The reform: My Future Fund as legislated
MY_FUTURE_FUND = dict(
    theta_steps=((2026, 0.03), (2029, 0.06), (2032, 0.09), (2035, 0.12)),  # employee + employer, DSP
    theta_ss=0.12,             # the rate from 2035 on: the new steady state
    top_up_share=1 / 6,        # State: EUR 1 per EUR 3 of employee contribution, 0.5% to 2% of pay
    j_enrol=2,                 # contributions from age 23 (model age 21 is j = 0)
    phi=0.34,                  # 835,000 participants (NAERSA) / 2,456,900 employees (CSO LFS Q2 2026)
    fee=0.001,                 # annual management charge, at most 10 basis points (DSP tender)
    financing="labour",        # top-up paid by a tax on labour income; "lump" = per adult
)


# The 14 collocation nodes planned in SPEC
SPEC_NODES = (2027, 2028, 2029, 2030, 2032, 2035, 2038, 2042, 2048, 2056, 2071, 2091, 2116, 2156)


def k_over_y(params, beta):
    """K/Y in the steady state at this beta: one full Gauss-Seidel solve."""
    ss = solve_steady_state({**params, "beta": beta})
    return ss["K"] / ss["Y"]


def calibrate_beta(params, KY_target, bracket=(0.90, 0.999), xtol=1e-6):
    """The beta at which the steady state's K/Y hits KY_target, by brentq on the bracket."""
    def ky_gap(beta):
        return k_over_y(params, beta) - KY_target

    return brentq(ky_gap, *bracket, xtol=xtol)


def cohort_shares(data_dir=DATA):
    """mu_j: CSO population by age (PEA11, April 2026), ages 21 to 80, scaled to sum to one."""
    with open(data_dir / "population_by_age.csv", newline="") as f:
        persons = {int(row["age"]): float(row["persons"]) for row in csv.DictReader(f)}
    mu = np.array([persons[age] for age in range(21, 81)])
    return mu / mu.sum()

def params(**overrides):
    """M1's base household plus the M3 keys, calibrated to the Irish data, with any overridden.
    Every Extension 9 key is switched off here, so this is the M3 economy."""
    p = dict(J=60, J_R=45, beta=0.96, sigma=2.0, tau=0.0,
             repl=0.286,                  # State Pension (Contributory) max / CSO AWE, 2025
             a_max=50.0, n_a=80,
             alpha=1 / 3,                 # Gollin (2002, JPE)
             delta=0.0407,                # PWT, 2000-2014 mean
             mu=cohort_shares(),          # CSO PEA11, ages 21-80
             damping=0.5, tol=1e-6,       # Lecture 7 and card 7
             # Extension 9, switched off: no contributions, one household type, no taxes
             theta_steps=(), theta_ss=0.0, top_up_share=1 / 6, j_enrol=0, phi=1.0,
             fee=0.0, tau_L=0.0, tau_K=0.0, financing="labour",
             # the transition: numerical choices (SPEC.md, section 4)
             start_year=2026, t_bar=200,
             node_years=None)             # None: every year a node (SPEC_NODES fail, report 7)
    p.update(overrides)
    return p


def calibrated_params(KY_target=KY_TARGET, **overrides):
    """params() with beta calibrated so that the steady state hits KY_target."""
    beta_star = calibrate_beta(params(**overrides), KY_target, bracket=(0.90, 0.999))
    return params(**{**overrides, "beta": beta_star})


def equilibrium_checks(ss, p):
    """The M3 checks that the steady state ss, solved at p, is a real equilibrium: gap by check."""
    mu, hh = p["mu"], ss["household"]
    K_root = brentq(lambda K: capital_supply(K, p)[0] - K, 0.2 * ss["K"], 3 * ss["K"], xtol=1e-8)
    saving = mu @ hh["assets"][1:]
    return {
        "markets clear: sum mu_j a_j - K": mu @ hh["assets"][:-1] - ss["K"],
        "budget: tau w L - b sum_{j>J_R} mu_j": ss["tau"] * ss["w"] * ss["L"] - ss["b"] * mu[p["J_R"]:].sum(),
        "resources: Y - delta K - C - (saving - K)": ss["Y"] - p["delta"] * ss["K"] - mu @ hh["consumption"] - (saving - ss["K"]),
        "two guesses: K(K0 = K/10) - K(K0 = 5K)": solve_steady_state(p, ss["K"] / 10)["K"] - solve_steady_state(p, 5 * ss["K"])["K"],
        "Gauss-Seidel - brentq on K_new(K) - K": ss["K"] - K_root,
        "grid ceiling: a_max - peak assets (> 0)": p["a_max"] - hh["assets"].max(),
    }