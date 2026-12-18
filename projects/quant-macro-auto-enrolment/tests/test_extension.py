import numpy as np
from scipy.interpolate import PchipInterpolator
from calibration import MY_FUTURE_FUND, TAXES, params
from equilibrium import solve_steady_state, steady_state_residuals, cohort_sizes
from household import solve_household_continuous, efficiency_profile
from transition import cev, fixed_price_path, solve_cohorts

# What solve_steady_state(params(beta=0.9458)) returned with the M3 engine, before any
# extension code was added.
M3_TAG = dict(K=3.855067562016905, Y=1.406854476200052, L=0.8498803111642477,
              r=0.08094546652493337, w=1.1035706696729315, tau=0.055483000911348015,
              b=0.3156212115264584)
BETA = 0.9744        # close to beta calibrated with the taxes on; fixed so the tests run fast


def old_economy():
    """The reform's parameters on a shorter path, the same economy without the reform, and its
    steady state (the old steady state, from which the reform starts)."""
    p = params(beta=BETA, t_bar=80, **TAXES, **MY_FUTURE_FUND)
    p_none = {**p, "theta_steps": (), "theta_ss": 0.0}
    return p, p_none, solve_steady_state(p_none)


def test_switched_off_matches_m3_tag():
    """With every extension key at its default, solve_steady_state returns what it returned at
    the m3 tag, and the extension's own outputs are empty."""
    ss = solve_steady_state(params(beta=0.9458))
    for key, value in M3_TAG.items():
        assert np.isclose(ss[key], value, rtol=0, atol=1e-5), key   # 10 x the Gauss-Seidel tol (1e-6)
    assert ss["household_N"] is None
    assert not ss["F"].any() and ss["payout"] == 0 and ss["T"] == 0 and ss["tau_T"] == 0


def test_two_period_closed_form_with_fund_and_taxes():
    """SPEC 6, extending test_household.py's closed form: J = 2, log utility,
    s = y1 - (y1 + y2 / R) / (1 + beta) with y1 = (1 - tau_L - theta) w, y2 = b + payout and
    R = 1 + (1 - tau_K) r; and s = 0 when a large payout makes the borrowing limit bind."""
    p = dict(J=2, J_R=1, beta=0.96, sigma=1.0, tau=0.0, repl=0.4, a_max=1.0, n_a=401,
             tau_L=0.21, tau_K=0.33)
    spacing = p["a_max"] / (p["n_a"] - 1)
    for payout, binds in ((0.05, False), (2.0, True)):
        prices = {"r": 0.04, "w": 1.0, "theta": 0.12, "payout": payout}
        sol = solve_household_continuous(p, prices)
        R = 1 + (1 - p["tau_K"]) * prices["r"]
        y1, y2 = sol["income"]
        assert np.isclose(y1, (1 - p["tau_L"] - prices["theta"]) * prices["w"], rtol=1e-12)
        assert np.isclose(y2, p["repl"] * prices["w"] + payout, rtol=1e-12)
        s_closed = y1 - (y1 + y2 / R) / (1 + p["beta"])
        assert (s_closed <= 0) == binds
        assert abs(sol["assets"][1] - max(s_closed, 0.0)) < 1e-3 * spacing


def test_identities_hold_with_extension_on():
    """In the steady state with My Future Fund, under either way of paying for the top-up:
    capital is own saving plus the fund, the pension and top-up budgets balance, the fund's
    stock adds up, and output is consumed, spent by the government, paid in fees or saved."""
    for financing in ("labour", "lump"):
        p = params(beta=BETA, **TAXES, **{**MY_FUTURE_FUND, "financing": financing})
        ss = solve_steady_state(p)
        assert ss["F"].max() > 0 and ss["household_N"] is not None
        for name, gap in steady_state_residuals(ss, p).items():
            assert abs(gap) < 1e-6, f"{financing}, {name}: {gap:.1e}"


# --- Two from the plan ---


def test_no_reform_stays_put():
    """SPEC 6, no reform: with theta = 0 in every year the path stays at K_old, and no cohort in
    either group gains or loses. The cohort solver agrees with the steady state's household for
    everyone alive on the path, at their own starting age and assets."""
    p, p_none, ss = old_economy()
    out = solve_cohorts(np.full(p["t_bar"] + 1, ss["K"]), p_none, ss)
    assert np.abs(out["K_supply"] - ss["K"]).max() < 1e-5
    hh = ss["household"]
    V_ss = np.array([PchipInterpolator(hh["a_grid"], hh["V"][j0])(a0)
                     for j0, a0 in zip(out["j0"], out["a0"])])
    lam = cev(out["V0"], V_ss[None, :], p["sigma"])
    assert np.abs(lam).max() < 1e-6


def test_retirees_untouched_by_labour_tax_but_not_lump_sum():
    """SPEC 6, retirees: at fixed prices with the top-up paid by a tax on labour income, every
    cohort already retired in 2026 is exactly as well off as without the reform, in both groups.
    Paid by a lump sum on every adult, every one of them loses."""
    p, p_none, ss = old_economy()
    base = solve_cohorts(np.full(p["t_bar"] + 1, ss["K"]), p_none, ss)
    retired = base["j0"] >= p["J_R"]
    lam_labour = cev(fixed_price_path({**p, "financing": "labour"}, ss)["V0"], base["V0"], p["sigma"])
    lam_lump = cev(fixed_price_path({**p, "financing": "lump"}, ss)["V0"], base["V0"], p["sigma"])
    assert np.abs(lam_labour[:, retired]).max() < 1e-12
    assert (lam_lump[:, retired] < 0).all()

# --- The government budget, added up from the bottom ---


def government_budget_gap(out, p):
    """The tax households actually pay in each year of a path (income tax, the top-up tax or
    lump sum, and the tax on private saving), less the top-up the funds actually receive (read
    off each enrolled cohort's fund growth), minus the G_t = tau_L w_t L + tau_K r_t K_t the
    model uses. Returns the largest gap over all years."""
    J, J_R, phi = p["J"], p["J_R"], p.get("phi", 1.0)
    mu = cohort_sizes(p)
    e = efficiency_profile(J, J_R, p.get("income_type", "baseline"))
    j = np.arange(J)
    work = j[j < J_R]
    contributes = work >= p.get("j_enrol", 0)
    F = out["fund"]
    gaps = []
    for t in range(len(out["G"])):
        rows = t - j + J - 1                       # the cohort aged j in year t
        r, w = out["r"][t], out["w"][t]
        pay = mu @ (w * e)
        held = phi * out["assets"][0, rows, j] + (1 - phi) * out["assets"][1, rows, j]
        paid = ((p.get("tau_L", 0.0) + out["tau_T"][t]) * pay + out["T"][t] * mu.sum()
                + p.get("tau_K", 0.0) * r * (mu @ held))
        growth = (F[rows[work], work + 1] - (1 + r - p.get("fee", 0.0)) * F[rows[work], work]
                  - out["theta"][t] * w * e[work] * contributes)
        top_up = phi * (mu[work] @ growth)
        gaps.append(paid - top_up - out["G"][t])
    return float(np.max(np.abs(gaps)))


def test_government_budget_adds_up_from_the_bottom():
    """What households actually pay, less the top-up the funds actually receive, must equal
    the G_t the model uses in every year and under both financing rules: the fund's tax
    exemption is paid for by the top-up tax, not by lower G. It is an identity, so it holds on
    any path; a small grid, a loose tolerance and a short horizon keep the test quick."""
    p_old = params(**TAXES, beta=0.97, n_a=40, t_bar=60, tol=1e-4)
    ss_old = solve_steady_state(p_old)
    for financing in ("labour", "lump"):
        p = {**p_old, **MY_FUTURE_FUND, "financing": financing}
        assert government_budget_gap(fixed_price_path(p, ss_old), p) < 1e-10