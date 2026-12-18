"""Every figure, table and quoted number in the report, produced from the code in src/.

    uv run python report/make_figures.py             solve everything, save it, then write
    uv run python report/make_figures.py --redraw    write again from report/results.pkl

The full solve calibrates beta five times (the four cases and the M3 check), solves ten
general-equilibrium transitions and runs the tests of the economics, then saves everything to
report/results.pkl; numbers.txt prints how long it took (README). If results.pkl comes from an
older version without some of the checks, --redraw runs those checks once and saves them.

The tables are written exactly as report.tex \\inputs them: report.tex keeps each table's
caption, label and font size, and this file writes the tabular inside it.

Writes
    report/figures/   fig4_welfare_by_cohort, fig5_prices_path, fig7_failure_audit (.pdf, .png)
    report/tables/    table1_calibration, table2_verification, table3_steady_states,
                      table4_headline (.tex)
    report/numbers/   numbers.txt, every number the text quotes (also printed)
"""

import argparse
import csv
import pickle
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from calibration import (DATA, KY_TARGET, MY_FUTURE_FUND, SPEC_NODES, TAXES,  # noqa: E402
                         calibrated_params)
from equilibrium import (cohort_sizes, contribution_rate, fund_profile,  # noqa: E402
                         solve_steady_state, steady_state_residuals)
from household import efficiency_profile, solve_household_continuous  # noqa: E402
from transition import (FIRST_AGE, borrowing_age, cev, cohort_prices,  # noqa: E402
                        fixed_price_path, gauss_seidel_path, path_euler_errors, solve_cohorts,
                        solve_transition)
from twoperiod_benchmark import (BENCH, capital_supply_path_2p, steady_state_2p,  # noqa: E402
                                 two_period_transition_exact)

REPORT = ROOT / "report"
FIGURES, TABLES, NUMBERS = REPORT / "figures", REPORT / "tables", REPORT / "numbers"
RESULTS = REPORT / "results.pkl"
SHOWN = (1946, 2060)                   # birth years in the welfare figure and table (SPEC 3.4)
HFCS_RATIO = 404_200 / 256_900         # CSO HFCS 2023: median net wealth, 65+ / all households
TOP_UP_BUDGET_2026 = 154               # EUR m set aside for the State top-up in Budget 2026
EMPLOYEES_2026 = 2_456_900             # CSO LFS Q2 2026: employees, the denominator of phi
M3_REFERENCE = dict(beta=0.9458, K=3.8567, r=0.0809, w=1.1037, tau=0.0555)  # m3_calibration.ipynb, 4 d.p.
DISPLAY = {"SPEC.md's 14": "14 nodes"}  # what the figure and numbers.txt call a results.pkl key
MIDRULE = None                         # a table row that becomes \midrule

TEXT_WIDTH = 6.3                       # inches: report.tex's \linewidth (A4, 2.5 cm margins)
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],   # Computer Modern, as in the report
                     "mathtext.fontset": "cm",                          # maths in Computer Modern too
                     "axes.formatter.use_mathtext": True,               # tick labels get a real minus
                     "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.bbox": "tight", "savefig.dpi": 200})


# ===========================================================================================
# Solving
# ===========================================================================================

def no_reform(p):
    """The same parameters with no contributions: everyone stays in the old steady state."""
    return {**p, "theta_steps": (), "theta_ss": 0.0}


def run_case(p_old, ss_old, financing="labour", K_path0=None, with_pe=True, **overrides):
    """One experiment: the new steady state, the no-reform baseline on the path, the transition
    at fixed old prices (optional) and in general equilibrium, and welfare by cohort for each."""
    p = {**p_old, **MY_FUTURE_FUND, "financing": financing, **overrides}
    started = time.time()
    ss_new = solve_steady_state(p)
    base = solve_cohorts(np.full(p["t_bar"] + 1, ss_old["K"]), no_reform(p), ss_old)
    ge = solve_transition(p, ss_old, ss_new, K_path0)
    case = dict(p=p, ss_new=ss_new, base=base, ge=ge,
                lam_ge=cev(ge["V0"], base["V0"], p["sigma"]))
    if with_pe:
        case["pe"] = fixed_price_path(p, ss_old)
        case["lam_pe"] = cev(case["pe"]["V0"], base["V0"], p["sigma"])
    case["seconds"] = time.time() - started
    print(f"    {financing}: {ge['evaluations']} path evaluations, largest market gap "
          f"{ge['market_gap']:.1e}, {case['seconds']:.0f} s", flush=True)
    return case


def every_k_years(k, p):
    """Collocation nodes every k years from start_year + 1 (None: every year)."""
    if k == 1:
        return None
    return tuple(range(p["start_year"] + 1, p["start_year"] + p["t_bar"], k))


def solve_all():
    """Solve every case the report uses and return it in one dictionary."""
    started = time.time()
    res = {}

    print("1. Calibration: beta to K/Y with the taxes on ...", flush=True)
    p_old = calibrated_params(**TAXES)
    ss_old = solve_steady_state(p_old)
    res.update(p_old=p_old, ss_old=ss_old)

    print("   runtimes: one household solve, one capital-path evaluation ...", flush=True)
    t = time.time()
    solve_household_continuous({**p_old, "tau": contribution_rate(p_old)},
                               {"r": ss_old["r"], "w": ss_old["w"]})
    res["seconds_household"] = time.time() - t
    t = time.time()
    solve_cohorts(np.full(p_old["t_bar"] + 1, ss_old["K"]), {**p_old, **MY_FUTURE_FUND}, ss_old)
    res["seconds_path_evaluation"] = time.time() - t

    print("2. The experiment, both ways of paying for the top-up ...", flush=True)
    res["labour"] = run_case(p_old, ss_old, "labour")
    K_guess = res["labour"]["ge"]["K_supply"]
    res["lump"] = run_case(p_old, ss_old, "lump", K_guess)

    print("3. tau_K = 0: recalibrated, then the experiment ...", flush=True)
    p_old0 = calibrated_params(**{**TAXES, "tau_K": 0.0})
    ss_old0 = solve_steady_state(p_old0)
    res["tau_K0"] = run_case(p_old0, ss_old0, "labour", K_guess, with_pe=False)
    res["tau_K0"].update(p_old=p_old0, ss_old=ss_old0)

    print("4. Sensitivity to sigma, the least certain parameter: recalibrated each time ...", flush=True)
    for sigma in (1.5, 3.0):
        p_s = calibrated_params(**TAXES, sigma=sigma)
        ss_s = solve_steady_state(p_s)
        res[f"sigma{sigma}"] = run_case(p_s, ss_s, "labour", K_guess, with_pe=False)
        res[f"sigma{sigma}"].update(p_old=p_s, ss_old=ss_s)

    print("5. Failure audit: fewer collocation nodes ...", flush=True)
    p = res["labour"]["p"]
    base = res["labour"]["base"]
    audit = {}
    for label, nodes in (("every 2 years", every_k_years(2, p)),
                         ("every 5 years", every_k_years(5, p)),
                         ("every 10 years", every_k_years(10, p)),
                         ("SPEC.md's 14", SPEC_NODES)):
        p_n = {**p, "node_years": nodes}
        ge = solve_transition(p_n, ss_old, res["labour"]["ss_new"], K_guess)
        audit[label] = dict(n_nodes=len(nodes), ge=ge, lam=cev(ge["V0"], base["V0"], p["sigma"]))
        print(f"    {DISPLAY.get(label, label)}: {len(nodes)} nodes, largest market gap "
              f"{ge['market_gap']:.1e}", flush=True)
    res["audit"] = audit

    print("6. Horizon t_bar = 250 ...", flush=True)
    p250 = {**p, "t_bar": 250}
    K_guess250 = np.append(K_guess, np.full(250 - p["t_bar"], res["labour"]["ss_new"]["K"]))
    base250 = solve_cohorts(np.full(251, ss_old["K"]), no_reform(p250), ss_old)
    ge250 = solve_transition(p250, ss_old, res["labour"]["ss_new"], K_guess250)
    res["t_bar250"] = dict(ge=ge250, lam=cev(ge250["V0"], base250["V0"], p["sigma"]))

    print("7. Verification ...", flush=True)
    res["verification"] = verify(res)

    print("8. Extension off against M3, and the tests of the economics ...", flush=True)
    add_checks(res)
    res["seconds_total"] = time.time() - started
    return res


def verify(res):
    """The checks for Table 2 that need more solving."""
    p, ss_old, case = res["labour"]["p"], res["ss_old"], res["labour"]
    ge, base = case["ge"], case["base"]
    v = {}

    # the two-period test bench: collocation against the exact path
    b = {**BENCH, "node_years": None}
    K_exact = two_period_transition_exact(b)
    K_col, gaps = gauss_seidel_path(lambda K: capital_supply_path_2p(K, b),
                                    np.full(b["t_bar"] - 1, steady_state_2p(b["theta_ss"], b)),
                                    0.5, 1e-12, 5000)
    v["bench_gap"] = np.abs(K_col - K_exact[1:-1]).max()

    # one cohort at a time with the M3 household solver, against the vectorised sweep
    hh_p = {**p, "tau": contribution_rate(p)}
    worst = 0.0
    for year in (1950, 2000, 2050):
        i = int(np.where(ge["birth_year"] == year)[0][0])
        j0, a0 = int(ge["j0"][i]), float(ge["a0"][i])
        for g in (0, 1):
            sol = solve_household_continuous({**hh_p, "j0": j0, "a0": a0}, cohort_prices(ge, i, g == 0))
            worst = max(worst, np.abs(sol["consumption"] - ge["consumption"][g, i, j0:]).max())
    v["loop_gap"] = worst

    # no reform: the baseline path stays at K_old, and agrees with the steady state's V
    hh = ss_old["household"]
    V_ss = np.array([PchipInterpolator(hh["a_grid"], hh["V"][j0])(a0)
                     for j0, a0 in zip(base["j0"], base["a0"])])
    v["no_reform_K_gap"] = np.abs(base["K_supply"] - ss_old["K"]).max()
    v["no_reform_cev"] = np.abs(cev(base["V0"], V_ss[None, :], p["sigma"])).max()

    # Euler errors along every cohort's path, both groups
    logs = path_euler_errors(ge, p)
    v["euler_mean"] = [float(np.mean(x)) for x in logs]
    v["euler_max"] = [float(np.max(x)) for x in logs]
    return v


# ===========================================================================================
# The brief's extension-off test, and the tests of the economics (Table 2)
# ===========================================================================================

def extension_off_check():
    """The brief's first test: with every Extension 9 key switched off, params() is the M3
    economy, so calibrating beta to K/Y and solving the steady state must give M3's numbers
    (M3_REFERENCE, printed to 4 d.p. in m3_calibration.ipynb)."""
    p = calibrated_params()
    ss = solve_steady_state(p)
    return dict(beta=p["beta"], K=ss["K"], r=ss["r"], w=ss["w"], tau=ss["tau"])


def two_period_closed_form():
    """Two ages (J = 2) with log utility and every new input switched on (theta, T, tau_T,
    tau_L, tau_K and a payout): the saving the household solver chooses against the closed form
    s = max(0, y_1 - (y_1 + y_2 / R) / (1 + beta)), once where the household saves and once
    where the borrowing limit binds. Returns the larger gap."""
    p = dict(J=2, J_R=1, beta=0.96, sigma=1.0, tau=0.1, repl=0.3, tau_L=0.2, tau_K=0.3,
             a_max=1.0, n_a=101)
    prices = dict(r=0.04, w=1.0, theta=0.05, T=0.01, tau_T=0.01)
    R = 1 + (1 - p["tau_K"]) * prices["r"]
    y1 = (1 - p["tau"] - p["tau_L"] - prices["tau_T"] - prices["theta"]) * prices["w"] - prices["T"]
    gaps = []
    for payout in (0.1, 1.0):                      # the household saves; the limit binds
        y2 = p["repl"] * prices["w"] + payout - prices["T"]
        s_closed = max(0.0, y1 - (y1 + y2 / R) / (1 + p["beta"]))
        sol = solve_household_continuous(p, {**prices, "payout": payout})
        gaps.append(abs(float(sol["assets"][1]) - s_closed))
    return max(gaps)


def neutrality(p_old, ss_old, theta=0.03, a0=20.0):
    """At the old prices, with no top-up, no lump sum, tau_K = 0 and no fee, the fund earns
    exactly R, what private saving earns. A household that starts rich enough never to reach
    the borrowing limit then just saves less privately: consumption is unchanged, and a_j + F_j
    equals its assets without the fund at every age. Returns the largest gap in either, and
    whether the test is valid: the limit never binds before the last age, and assets stay below
    the top of the grid (raised for this test, at the same spacing as M3's)."""
    p = {**p_old, "tau": contribution_rate(p_old), "tau_K": 0.0, "fee": 0.0, "top_up_share": 0.0,
         "j_enrol": MY_FUTURE_FUND["j_enrol"], "a0": a0, "a_max": 150.0, "n_a": 240}
    r, w = ss_old["r"], ss_old["w"]
    F, payout = fund_profile(r, w, theta, p)
    base = solve_household_continuous(p, {"r": r, "w": w})
    fund = solve_household_continuous(p, {"r": r, "w": w, "theta": theta, "payout": payout})
    gap = max(np.abs(fund["consumption"] - base["consumption"]).max(),
              np.abs(fund["assets"][:-1] + F - base["assets"][:-1]).max())
    valid = bool(fund["assets"][1:-1].min() > 1e-6 and base["assets"].max() < p["a_max"])
    return dict(gap=float(gap), valid=valid)


def jump_at_66(ge, p):
    """Enrolled cohorts that still carry saving forward from 65 (a' above the first grid step,
    so the limit is not close) know the payout is coming and smooth it: consumption grows from
    65 to 66 at the Euler rate (beta R)^(1/sigma), with no jump. Returns the largest relative
    gap from that rate, and how many cohorts it covers."""
    J_R, beta, sigma = p["J_R"], p["beta"], p["sigma"]
    floor = ge["a_grid"][1]
    gaps = []
    for i, j0 in enumerate(ge["j0"]):
        if j0 >= J_R or ge["assets"][0, i, J_R] <= floor:
            continue
        R = 1 + (1 - p.get("tau_K", 0.0)) * ge["r_ext"][i + J_R]      # return on saving into 66
        growth = ge["consumption"][0, i, J_R] / ge["consumption"][0, i, J_R - 1]
        gaps.append(abs(growth / (beta * R) ** (1 / sigma) - 1))
    return (max(gaps) if gaps else float("nan")), len(gaps)


def government_gap(out, p):
    """The government budget added up from the bottom, in every year on the path: the income
    tax, the top-up tax (tau_T on pay, or T from every adult) and the tax on private saving
    that households actually pay, less the top-up the funds actually receive (read off each
    enrolled cohort's fund growth), against the G_t = tau_L w_t L + tau_K r_t K_t the model
    uses. Zero means the fund's tax exemption is paid for by the top-up tax, not by lower G.
    Returns the largest gap over all years."""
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


def add_checks(res):
    """The checks this version adds, computed and stored in res if it lacks them, so --redraw
    on an older results.pkl still works. The M3 check recalibrates beta: a few minutes, once.
    Returns True if anything was added, so the caller can save results.pkl again."""
    added = False
    if "m3_check" not in res:
        print("   extension off: recalibrating the M3 economy ...", flush=True)
        res["m3_check"] = extension_off_check()
        added = True
    if "economics" not in res:
        print("   tests of the economics: two-period closed form, neutrality ...", flush=True)
        res["economics"] = dict(closed_form=two_period_closed_form(),
                                neutrality=neutrality(res["p_old"], res["ss_old"]))
        added = True
    return added


# ===========================================================================================
# Summaries
# ===========================================================================================

def headline(lam, birth_year):
    """The two numbers that answer the question, for each group: the worst-off cohort born
    1946-2060 with its loss, and the break-even birth year, from which every later cohort on the
    path gains (None if even newborns in the new steady state lose)."""
    shown = (birth_year >= SHOWN[0]) & (birth_year <= SHOWN[1])
    out = {}
    for g, name in ((0, "enrolled"), (1, "not enrolled")):
        i = int(np.argmin(np.where(shown, lam[g], np.inf)))
        later = birth_year > birth_year[i]
        losers = np.where(later & (lam[g] <= 0))[0]
        if losers.size == 0:
            even = int(birth_year[i] + 1)
        elif losers[-1] == len(birth_year) - 1:
            even = None
        else:
            even = int(birth_year[losers[-1] + 1])
        out[name] = dict(worst_year=int(birth_year[i]), worst_cev=float(100 * lam[g, i]),
                         break_even=even, last_cohort_cev=float(100 * lam[g, -1]))
    return out


def gaining_band(lam, birth_year, g, keep):
    """The birth years 1946-2060, among the cohorts in keep, in which type g gains
    (lambda > 0), and the largest gain (%) with its birth year."""
    gains = keep & (birth_year >= SHOWN[0]) & (birth_year <= SHOWN[1]) & (lam[g] > 0)
    if not gains.any():
        return dict(years=[], peak_year=None, peak_cev=None)
    i = int(np.argmax(np.where(gains, lam[g], -np.inf)))
    return dict(years=[int(y) for y in birth_year[gains]], peak_year=int(birth_year[i]),
                peak_cev=float(100 * lam[g, i]))


def lam_of(lam, birth_year, year, g):
    """Lambda (%) of the type-g cohort born in a given year."""
    return float(100 * lam[g, int(np.where(birth_year == year)[0][0])])


def newborn_cev(ss_old, ss_new, sigma):
    """Lecture 9's steady-state comparison: lambda for a newborn, from V_1(0), by group, in %."""
    V_old = ss_old["household"]["V"][0, 0]
    return {"enrolled": 100 * cev(ss_new["household"]["V"][0, 0], V_old, sigma),
            "not enrolled": 100 * cev(ss_new["household_N"]["V"][0, 0], V_old, sigma)}


def share_by(series, years, year, old, new):
    """The share of the long-run change from old to new reached by a year."""
    return float((series[years == year][0] - old) / (new - old))


def weighted_median(x, weights):
    """The value below which half the weight lies (as in m3_calibration.ipynb)."""
    order = np.argsort(x)
    share = np.cumsum(weights[order]) / weights.sum()
    return x[order][np.searchsorted(share, 0.5)]


def constrained_phase_in_years(ge, p):
    """For each enrolled cohort, the years 2026-2035 it contributes to the fund while carrying
    no saving of its own forward (a' = 0): forced saving it would rather not do."""
    J_R, j_e = p["J_R"], p["j_enrol"]
    count = np.zeros(len(ge["cohort"]), dtype=int)
    for t in range(10):
        for i, c in enumerate(ge["cohort"]):
            j = t - c
            if j_e <= j < J_R and ge["assets"][0, i, j + 1] <= 1e-6:
                count[i] += 1
    return count


def capital_output(ge, p, L):
    """K_t / Y_t along a path, with Y_t = K_t^alpha L^(1 - alpha)."""
    K = ge["K_path"][:-1]
    return K / (K ** p["alpha"] * L ** (1 - p["alpha"]))


def private_assets(out, g, t, mu, last_age=None):
    """Private assets per member of group g in year t (t = 0 is 2026), sum_j mu_j a^g_{j,t},
    over ages j = 0, ..., last_age (default: every age), read off each cohort's life the way
    solve_cohorts adds up capital."""
    J = len(mu)
    j = np.arange(J if last_age is None else last_age + 1)
    rows = t - j + J - 1                           # the cohort aged j in year t
    return float(mu[j] @ out["assets"][g, rows, j])


def crowding_out(case, year, mu):
    """Mechanism, step 1: at fixed old prices, how far private saving falls as the fund builds
    up, against no reform in the same year. The offset compares enrolled workers' private
    assets with their fund over ages 21-66 only (index J_R, age 66, still holds the fund before
    the payout): after 66 the payout is itself saved privately, and counting those ages would
    mix the paid-out fund into private saving. Also returns the change in non-enrolled private
    assets (%) and in the capital households supply (%), private assets and funds together."""
    pe, base, J_R = case["pe"], case["base"], case["p"]["J_R"]
    t = int(np.where(pe["years"] == year)[0][0])
    j = np.arange(J_R + 1)
    rows = t - j + len(mu) - 1
    fund = float(mu[j] @ pe["fund"][rows, j])
    fall = private_assets(base, 0, t, mu, J_R) - private_assets(pe, 0, t, mu, J_R)
    a_N, a_base = private_assets(pe, 1, t, mu), private_assets(base, 1, t, mu)
    return dict(offset_E=fall / fund, change_N=100 * (a_N / a_base - 1),
                change_K=100 * (pe["K_supply"][t] / base["K_supply"][t] - 1))


def constrained_years(ge, i, p):
    """Years the enrolled cohort i contributes to the fund while carrying no saving of its own
    forward (a' = 0), over its whole working life from 2026: forced saving it would rather not do."""
    j = np.arange(max(p["j_enrol"], int(ge["j0"][i])), p["J_R"])
    return int((ge["assets"][0, i, j + 1] <= 1e-6).sum())


def extremes(case, keep):
    """For each group, the worst-off cohort born 1946-2060 in general equilibrium, and the
    best-off among the cohorts in keep: birth year, age in 2026, lambda (%) in general
    equilibrium and at fixed prices (the gap is the price effect), and for the enrolled the
    years it contributes while constrained."""
    ge, p = case["ge"], case["p"]
    by = ge["birth_year"]
    shown = (by >= SHOWN[0]) & (by <= SHOWN[1])
    out = {}
    for g, name in ((0, "enrolled"), (1, "not enrolled")):
        lam = case["lam_ge"][g]
        for label, i in (("worst-off", int(np.argmin(np.where(shown, lam, np.inf)))),
                         ("best-off", int(np.argmax(np.where(shown & keep, lam, -np.inf))))):
            out[f"{name}, {label}"] = dict(
                born=int(by[i]), age_2026=int(p["start_year"] - by[i]),
                lam_ge=float(100 * lam[i]), lam_pe=float(100 * case["lam_pe"][g, i]),
                constrained=constrained_years(ge, i, p) if g == 0 else None)
    return out


def summarise(res):
    """Every number the tables and the text use, in one dictionary."""
    p_old, ss_old = res["p_old"], res["ss_old"]
    lab, lump = res["labour"], res["lump"]
    p, ge = lab["p"], lab["ge"]
    J_R = p["J_R"]
    n = {"beta": p_old["beta"], "KY_model": ss_old["K"] / ss_old["Y"], "r_old": ss_old["r"],
         "tau_p": ss_old["tau"], "beta_tauK0": res["tau_K0"]["p_old"]["beta"],
         "beta_sigma1.5": res["sigma1.5"]["p_old"]["beta"],
         "beta_sigma3.0": res["sigma3.0"]["p_old"]["beta"],
         "t_bar": p["t_bar"], "start_year": p["start_year"]}

    mu, a = p_old["mu"], ss_old["household"]["assets"][:-1]
    old = FIRST_AGE + np.arange(p_old["J"]) >= 65
    n["wealth_ratio_model"] = weighted_median(a[old], mu[old]) / weighted_median(a, mu)
    n["borrowing_age_old"] = borrowing_age(ss_old["household"])
    n["borrowing_age_new_enrolled"] = borrowing_age(lab["ss_new"]["household"])
    n["borrowing_age_new_not_enrolled"] = borrowing_age(lab["ss_new"]["household_N"])
    counts = constrained_phase_in_years(ge, p)
    n["constrained_years_max"] = int(counts.max())
    n["constrained_years_born"] = [int(b) for b in ge["birth_year"][counts == counts.max()]]

    # the top-up in 2026, in euros and as a share of pay
    with open(DATA / "gdp_gni_star.csv", newline="") as f:
        gni = next(float(row["gni_star_eur_m"]) for row in csv.DictReader(f) if row["year"] == "2025")
    with open(DATA / "pension_parameters.csv", newline="") as f:
        awe = next(float(row["value"]) for row in csv.DictReader(f)
                   if row["parameter"] == "average_weekly_earnings" and row["period"] == "2025")
    n["top_up_cost_2026_share"] = ge["top_up_cost"][0] / ss_old["Y"]
    n["top_up_cost_2026_eur_m"] = n["top_up_cost_2026_share"] * gni
    n["top_up_2026_pay_model"] = float(ge["tau_T"][0])
    n["top_up_2026_pay_data"] = TOP_UP_BUDGET_2026 / (EMPLOYEES_2026 * awe * 52 / 1e6)

    for name, case in (("labour", lab), ("lump", lump)):
        g, new = case["ge"], case["ss_new"]
        KY = capital_output(g, p, new["L"])
        for year in (2035, 2050):
            n[f"{name}_r_share_{year}"] = share_by(g["r"], g["years"], year, ss_old["r"], new["r"])
            n[f"{name}_KY_share_{year}"] = share_by(KY, g["years"], year, ss_old["K"] / ss_old["Y"],
                                                     new["K"] / new["Y"])
        n[f"{name}_r_new"], n[f"{name}_KY_new"] = new["r"], new["K"] / new["Y"]
        n[f"{name}_newborn_cev"] = newborn_cev(ss_old, new, p["sigma"])

    n["headline"] = {"Labour tax, fixed prices": headline(lab["lam_pe"], lab["pe"]["birth_year"]),
                     "Labour tax, GE": headline(lab["lam_ge"], ge["birth_year"]),
                     "Lump sum, fixed prices": headline(lump["lam_pe"], lump["pe"]["birth_year"]),
                     "Lump sum, GE": headline(lump["lam_ge"], lump["ge"]["birth_year"]),
                     "GE, $\\tau_K = 0$": headline(res["tau_K0"]["lam_ge"], res["tau_K0"]["ge"]["birth_year"]),
                     "GE, $\\sigma = 1.5$": headline(res["sigma1.5"]["lam_ge"], res["sigma1.5"]["ge"]["birth_year"]),
                     "GE, $\\sigma = 3$": headline(res["sigma3.0"]["lam_ge"], res["sigma3.0"]["ge"]["birth_year"])}
    n["headline_t_bar250"] = headline(res["t_bar250"]["lam"], res["t_bar250"]["ge"]["birth_year"])

    # who gains: enrolled cohorts not yet retired in 2026, and the retired separately
    not_retired = ge["j0"] < J_R
    n["band_enrolled"] = gaining_band(lab["lam_ge"], ge["birth_year"], 0, not_retired)
    retired_idx = np.where(~not_retired)[0]
    lam_ret = 100 * lab["lam_ge"][0, retired_idx]
    n["labour_retired_range"] = (float(lam_ret.max()), int(ge["birth_year"][retired_idx[lam_ret.argmax()]]),
                                 float(lam_ret.min()), int(ge["birth_year"][retired_idx[lam_ret.argmin()]]))

    # the cells that sit on a 5 at two decimals: print to four, so the rounding is the code's
    hl = n["headline"]
    n["rounding_check"] = {
        "GE, tau_K = 0: long-run enrolled": hl["GE, $\\tau_K = 0$"]["enrolled"]["last_cohort_cev"],
        "Lump sum, GE: long-run enrolled": hl["Lump sum, GE"]["enrolled"]["last_cohort_cev"],
        "Lump sum, fixed prices: worst-off enrolled": hl["Lump sum, fixed prices"]["enrolled"]["worst_cev"],
        "Lump sum, fixed prices: long-run enrolled": hl["Lump sum, fixed prices"]["enrolled"]["last_cohort_cev"],
        "Lump sum: newborn enrolled": n["lump_newborn_cev"]["enrolled"]}

    # more results, for the text if it quotes them (labour tax unless named)
    years, new = ge["years"], lab["ss_new"]
    n["tau_T_path"] = {y: float(ge["tau_T"][years == y][0]) for y in (2026, 2035, 2050)}
    n["dirt_share_new"] = float(p["phi"] * p["tau_K"] * new["r"] * (p_old["mu"] @ new["F"])
                                / new["top_up_cost"])
    k = int(np.argmax(ge["K_path"]))
    n["K_peak"], n["K_peak_year"], n["K_new"] = float(ge["K_path"][k]), p["start_year"] + k, new["K"]
    k = int(np.argmin(ge["r"]))
    n["r_low"], n["r_low_year"] = float(ge["r"][k]), int(years[k])
    c_new = new["household"]["consumption"]
    n["payout_new"], n["F_max_new"] = float(new["payout"]), float(new["F"].max())
    n["c65_new"], n["c66_new"] = float(c_new[J_R - 1]), float(c_new[J_R])
    c_old = ss_old["household"]["consumption"]
    n["c65_old"], n["c66_old"] = float(c_old[J_R - 1]), float(c_old[J_R])
    n["K_change"] = 100 * (new["K"] / ss_old["K"] - 1)
    n["w_change"] = 100 * (new["w"] / ss_old["w"] - 1)
    n["years_of_pay"] = (n["payout_new"] / new["w"], n["F_max_new"] / new["w"])
    n["cohorts"] = {f"enrolled, born {y}": lam_of(lab["lam_ge"], ge["birth_year"], y, 0)
                    for y in (1975, 1985, 1995)}
    n["cohorts"]["not enrolled, born 1985"] = lam_of(lab["lam_ge"], ge["birth_year"], 1985, 1)
    retired_lump = np.where(lump["ge"]["j0"] >= J_R)[0]
    i = retired_lump[np.argmin(lump["lam_ge"][0, retired_lump])]
    n["lump_retired_worst"] = (float(100 * lump["lam_ge"][0, i]), int(lump["ge"]["birth_year"][i]))
    n["crowding_out"] = {year: crowding_out(lab, year, p_old["mu"]) for year in (2050, 2100)}
    n["extremes"] = {name: extremes(case, case["ge"]["j0"] < J_R)
                     for name, case in (("labour tax", lab), ("lump sum", lump))}

    n["audit"] = {"every year": dict(n_nodes=p["t_bar"] - 1, market_gap=ge["market_gap"],
                                     **headline(lab["lam_ge"], ge["birth_year"]))}
    for label, a in res["audit"].items():
        n["audit"][label] = dict(n_nodes=a["n_nodes"], market_gap=a["ge"]["market_gap"],
                                 **headline(a["lam"], a["ge"]["birth_year"]))

    ss_res = [steady_state_residuals(res["ss_old"], res["p_old"]),
              steady_state_residuals(lab["ss_new"], lab["p"]),
              steady_state_residuals(lump["ss_new"], lump["p"])]
    retired = lab["base"]["j0"] >= J_R
    n["ss_largest_gap"] = max(abs(g) for r in ss_res for g in r.values())
    n["market_gap_labour"], n["market_gap_lump"] = ge["market_gap"], lump["ge"]["market_gap"]
    n["resources_gap"] = np.abs(ge["resources"]).max()
    n["government_gap"] = (government_gap(ge, p), government_gap(lump["ge"], lump["p"]))
    n["retired_labour_cev"] = np.abs(lab["lam_pe"][:, retired]).max()
    n["retired_lump_cev"] = 100 * lump["lam_pe"][:, retired].max()
    n.update(res["verification"])

    # the extension-off test and the tests of the economics
    m3, econ = res["m3_check"], res["economics"]
    n["m3_model"] = m3
    n["m3_differ"] = sum(f"{m3[k]:.4f}" != f"{v:.4f}" for k, v in M3_REFERENCE.items())
    n["closed_form_gap"] = econ["closed_form"]
    n["neutrality_gap"], n["neutrality_valid"] = econ["neutrality"]["gap"], econ["neutrality"]["valid"]
    working = lab["pe"]["j0"] < J_R
    n["not_enrolled_pe_max"] = float(100 * lab["lam_pe"][1, working].max())
    KY_old = ss_old["K"] / ss_old["Y"]
    n["prices_move"] = all(bool(c["ss_new"]["K"] / c["ss_new"]["Y"] > KY_old
                                and c["ss_new"]["r"] < ss_old["r"] and c["ss_new"]["w"] > ss_old["w"])
                           for c in (lab, lump))
    n["jump_66"], n["jump_66_cohorts"] = jump_at_66(ge, p)

    n["seconds_household"] = res["seconds_household"]
    n["seconds_path_evaluation"] = res["seconds_path_evaluation"]
    n["path_evaluations_labour"] = int(ge["evaluations"])
    n["seconds_total"] = res["seconds_total"]
    return n


# ===========================================================================================
# Tables (LaTeX, booktabs), exactly as report.tex \inputs them
# ===========================================================================================

def signed(x, digits=1):
    """x to the given decimals, negatives with a true minus in maths mode: -1.5 -> $-1.5$."""
    s = f"{x:.{digits}f}"
    if s.startswith("-"):
        return s[1:] if float(s) == 0 else f"${s}$"
    return s


def sci(x):
    """A small number as $1.2 \\times 10^{-7}$ for the verification table; exactly zero as 0."""
    if not np.isfinite(x):
        return "n/a"
    if x == 0:
        return "0"
    mantissa, exponent = f"{x:.1e}".split("e")
    return f"${mantissa} \\times 10^{{{int(exponent)}}}$"


def write_table(name, columns, header, rows, tabularx=False):
    """A booktabs tabular in report/tables/name.tex, to \\input inside a table environment
    (report.tex keeps the caption, label and font size). tabularx=True spans \\linewidth.
    A MIDRULE row becomes \\midrule."""
    env = "tabularx" if tabularx else "tabular"
    width = r"{\linewidth}" if tabularx else ""
    lines = [rf"\begin{{{env}}}{width}{{{columns}}}", r"\toprule", " & ".join(header) + r" \\",
             r"\midrule"]
    for row in rows:
        lines.append(r"\midrule" if row is MIDRULE else " & ".join(str(cell) for cell in row) + r" \\")
    lines += [r"\bottomrule", rf"\end{{{env}}}"]
    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / f"{name}.tex").write_text("\n".join(lines) + "\n")


def table1(res, n):
    p_old, p = res["p_old"], res["labour"]["p"]
    rows = [
        (r"$J$", "number of ages", "60", "ages 21 to 80, one period a year", "convention"),
        (r"$J_R$", "last working age", "45", "State Pension age 66", "data"),
        (r"$e_j$", "earnings profile", r"$\exp(0.06j - 0.0012j^2)$", "standard hump shape, mean one over working ages", "convention"),
        (r"$\beta$", "discount factor", f"{p_old['beta']:.4f}",
         f"$K/Y = {KY_TARGET}$: CSO capital less intangibles and transport over GNI*, 2025 "
         f"(model {n['KY_model']:.3f})", "model, data target"),
        (r"$\sigma$", "inverse of the IES", f"{p_old['sigma']:g}", "Havranek (2015)", "literature"),
        (r"$\alpha$", "capital share", "1/3", "Gollin (2002)", "literature"),
        (r"$\delta$", "depreciation rate", f"{p_old['delta']}", "PWT 11.0, 2000--2014 mean", "data"),
        (r"repl", "replacement rate", f"{p_old['repl']}", "State Pension (Contributory) over CSO average weekly earnings, 2025", "data"),
        (r"$\tau_p$", "PAYG contribution rate", f"{n['tau_p']:.4f}", r"PAYG budget: repl $\times$ retirees / $L$", "model"),
        (r"$\mu_j$", "cohort sizes", "CSO", "CSO PEA11, April 2026, ages 21--80, scaled to one", "data"),
        MIDRULE,
        (r"$\tau_L$", "tax on labour income", f"{p_old['tau_L']}", "OECD Taxing Wages 2026: income tax and USC, single worker on the average wage, 2025", "data"),
        (r"$\tau_K$", "tax on the return to saving", f"{p_old['tau_K']}", "DIRT on deposit interest", "data"),
        (r"$\theta_t$", "employee and employer contribution", r"3\%, 6\%, 9\%, 12\%",
         "from 2026, 2029, 2032, 2035: Automatic Enrolment Retirement Savings System Act 2024", "law"),
        (r"$s_t$", "State top-up", r"$\theta_t/6$", r"EUR 1 per EUR 3 of employee contribution", "law"),
        (r"$j_e$", "first contributing age", f"{p['j_enrol'] + 1} (age {FIRST_AGE + p['j_enrol']})",
         "the Act: enrolment from 23", "law"),
        (r"$\phi$", "enrolled share", f"{p['phi']}", "835,000 participants (NAERSA) over 2,456,900 employees (CSO LFS Q2 2026)", "data"),
        ("fee", "management charge", f"{p['fee']}", "DSP tender: at most 10 basis points a year", "scheme"),
        MIDRULE,
        (r"$a_{\max}$, $n_a$", "asset grid", f"{p['a_max']:g}, {p['n_a']}", "numerical", "numerical"),
        (r"$\bar t$", "length of the path", f"{p['t_bar']} years", "numerical; every year solved", "numerical"),
    ]
    write_table("table1_calibration", r"@{}l P{3.0cm} l L P{1.8cm}@{}",
                ["Parameter", "Meaning", "Value", "Target or source", "From"], rows, tabularx=True)


def table2(res, n):
    h, h250 = n["headline"]["Labour tax, GE"], n["headline_t_bar250"]
    neutral = sci(n["neutrality_gap"]) if n["neutrality_valid"] else "void: limit or grid top hit"
    rows = [
        (r"Extension off: $\beta$, $K$, $r$, $w$, $\tau_p$ that differ from the baseline model at 4 d.p.",
         f"{n['m3_differ']} of {len(M3_REFERENCE)}"),
        (r"Steady states (old, new $\times$ 2): markets, budgets, fund, resources", sci(n["ss_largest_gap"])),
        (r"Path, labour tax: $\max_t |K^s_t - K_t|$, every year", sci(n["market_gap_labour"])),
        (r"Path, lump sum: $\max_t |K^s_t - K_t|$, every year", sci(n["market_gap_lump"])),
        (r"Path: resources, $r K^s + wL - C - G - \mathrm{fee} - (S - K^s)$", sci(n["resources_gap"])),
        (r"Government budget from the bottom: $\max_t |G^{\text{paid}}_t - G_t|$, labour tax / lump sum",
         f"{sci(n['government_gap'][0])} / {sci(n['government_gap'][1])}"),
        ("Two-period bench: collocation against the exact path", sci(n["bench_gap"])),
        ("Cohorts born 1950, 2000, 2050: sweep against the baseline household solver, consumption",
         sci(n["loop_gap"])),
        MIDRULE,
        (r"No reform: $\max_t |K^s_t - K^{\text{old}}|$", sci(n["no_reform_K_gap"])),
        (r"No reform: $\max |\lambda|$ against the steady state's $V$", sci(n["no_reform_cev"])),
        (r"Two periods, log utility, saving and at the limit: $|s - s^{\text{closed form}}|$",
         sci(n["closed_form_gap"])),
        (r"Neutrality (fund earns $R$, no top-up, $\tau_K = 0$): $c$ and $a + F$ against no fund", neutral),
        (r"Retired in 2026, fixed prices, labour tax: $\max |\lambda|$", sci(n["retired_labour_cev"])),
        (r"Retired in 2026, fixed prices, lump sum: $\max \lambda$", signed(n["retired_lump_cev"]) + r"\%"),
        (r"Not enrolled, fixed prices, labour tax: $\max \lambda$, working in 2026 or later",
         sci(n["not_enrolled_pe_max"]) + r"\%"),
        (r"New steady state, both financing rules: $K/Y$ up, $r$ down, $w$ up",
         "yes" if n["prices_move"] else "no"),
        (r"No jump at 66, enrolled saving at 65: $\max |(c_{66}/c_{65}) / (\beta R)^{1/\sigma} - 1|$",
         sci(n["jump_66"])),
        MIDRULE,
        (r"Euler errors, mean $\log_{10}$, enrolled / not",
         f"{signed(n['euler_mean'][0])} / {signed(n['euler_mean'][1])}"),
        (r"Euler errors, max $\log_{10}$, enrolled / not",
         f"{signed(n['euler_max'][0])} / {signed(n['euler_max'][1])}"),
        (r"$\bar t = 250$: worst-off enrolled cohort (200: "
         + f"{h['enrolled']['worst_year']}, {signed(h['enrolled']['worst_cev'])}" + r"\%)",
         f"{h250['enrolled']['worst_year']}, {signed(h250['enrolled']['worst_cev'])}" + r"\%"),
    ]
    write_table("table2_verification", r"@{}L r@{}", ["Check", "Result"], rows, tabularx=True)


def table3(res, n):
    ss_old, lab, lump = res["ss_old"], res["labour"], res["lump"]

    def column(ss, p, newborn):
        G = p.get("tau_L", 0) * ss["w"] * ss["L"] + p.get("tau_K", 0) * ss["r"] * ss["K"]
        return [f"{ss['K']:.3f}", f"{ss['K'] / ss['Y']:.2f}", f"{100 * ss['r']:.2f}", f"{ss['w']:.3f}",
                f"{100 * ss['tau']:.2f}", f"{100 * ss['tau_T']:.2f}", f"{ss['T']:.3f}",
                f"{100 * ss['top_up_cost'] / ss['Y']:.2f}", f"{100 * G / ss['Y']:.1f}",
                newborn[0], newborn[1]]

    nl, nm = n["labour_newborn_cev"], n["lump_newborn_cev"]
    labels = ["Capital $K$", "$K/Y$", r"Interest rate $r$ (\%)", "Wage $w$", r"PAYG rate $\tau_p$ (\%)",
              r"Top-up tax $\tau^T$ (\% of pay)", "Top-up tax $T$ (per adult)", r"Top-up cost (\% of $Y$)",
              r"Government spending $G$ (\% of $Y$)", r"Newborn $\lambda$, enrolled (\%)",
              r"Newborn $\lambda$, not enrolled (\%)"]
    columns = [column(ss_old, res["p_old"], ("--", "--")),
               column(lab["ss_new"], lab["p"], (signed(nl["enrolled"]), signed(nl["not enrolled"]))),
               column(lump["ss_new"], lump["p"], (signed(nm["enrolled"]), signed(nm["not enrolled"])))]
    rows = [(label, *(c[k] for c in columns)) for k, label in enumerate(labels)]
    rows.insert(9, MIDRULE)                         # before the newborn rows
    write_table("table3_steady_states", r"@{}lrrr@{}",
                ["", r"\makecell{Before\\($K/Y$ from data)}", r"\makecell{Fund,\\labour tax}",
                 r"\makecell{Fund,\\lump sum}"], rows)


def table4(n):
    rows = []
    for case, h in n["headline"].items():
        e, ne = h["enrolled"], h["not enrolled"]
        rows.append((case, f"{e['worst_year']} ({signed(e['worst_cev'])})",
                     f"{ne['worst_year']} ({signed(ne['worst_cev'])})",
                     e["break_even"] or "none", ne["break_even"] or "none",
                     f"{signed(e['last_cohort_cev'])} / {signed(ne['last_cohort_cev'])}"))
    rows.insert(4, MIDRULE)                         # before the sensitivity rows
    write_table("table4_headline", r"@{}P{2.4cm}ccccc@{}",
                ["Case", r"\makecell{Worst-off,\\enrolled}", r"\makecell{Worst-off,\\not enrolled}",
                 r"\makecell{Break-even,\\enrolled}", r"\makecell{Break-even,\\not enrolled}",
                 r"\makecell{Long-run $\lambda$\\(E / N)}"], rows)


# ===========================================================================================
# Figures: Computer Modern at the report's text width, so 9 pt here prints at 9 pt
# ===========================================================================================

def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGURES / f"{name}.{ext}")
    plt.close(fig)


def figure4(res):
    """Welfare change by birth year: enrolled and not, fixed prices and general equilibrium."""
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.7), sharey=True)
    for ax, (key, title) in zip(axes, (("labour", "Top-up paid by a labour-income tax"),
                                       ("lump", "Top-up paid by a lump sum per adult"))):
        case = res[key]
        by = case["ge"]["birth_year"]
        shown = (by >= SHOWN[0]) & (by <= SHOWN[1])
        ax.axhline(0, color="grey", lw=0.8)
        for g, color, name in ((0, "C0", "enrolled"), (1, "C1", "not enrolled")):
            ax.plot(by[shown], 100 * case["lam_ge"][g, shown], color=color, label=f"{name}, general equilibrium")
            ax.plot(by[shown], 100 * case["lam_pe"][g, shown], color=color, ls="--", lw=1.2,
                    label=f"{name}, fixed prices")
        ax.set_title(title)
        ax.set_xlabel("birth year")
    axes[0].set_ylabel("consumption equivalent $\\lambda$ (%)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.15))
    save(fig, "fig4_welfare_by_cohort")


def figure5(res):
    """The interest rate and the capital-output ratio along the path, with both steady states."""
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.5))
    ss_old = res["ss_old"]
    for key, color, name in (("labour", "C0", "labour-income tax"), ("lump", "C1", "lump sum")):
        ge, new, p = res[key]["ge"], res[key]["ss_new"], res[key]["p"]
        keep = ge["years"] <= 2100
        axes[0].plot(ge["years"][keep], 100 * ge["r"][keep], color=color, label=name)
        axes[1].plot(ge["years"][keep], capital_output(ge, p, new["L"])[keep], color=color, label=name)
        axes[0].axhline(100 * new["r"], color=color, ls=":", lw=1)
        axes[1].axhline(new["K"] / new["Y"], color=color, ls=":", lw=1)
    axes[0].axhline(100 * ss_old["r"], color="grey", ls=":", lw=1)
    axes[1].axhline(ss_old["K"] / ss_old["Y"], color="grey", ls=":", lw=1)
    for ax, ylabel, title in ((axes[0], "$r_t$ (% a year)", "Interest rate"),
                              (axes[1], "$K_t / Y_t$", "Capital-output ratio")):
        ax.axvline(2035, color="grey", lw=0.8)
        ax.set_xlabel("year")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
    axes[1].legend(loc="lower right", frameon=False)
    save(fig, "fig5_prices_path")


def figure7(res):
    """The failure audit: market clearing between the nodes as the nodes are cut."""
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.5))
    lab = res["labour"]["ge"]
    series = (("every year", lab, "C0"), ("every 10 years", res["audit"]["every 10 years"]["ge"], "C1"),
              (DISPLAY["SPEC.md's 14"], res["audit"]["SPEC.md's 14"]["ge"], "C2"))
    for label, ge, color in series:
        years = ge["years"][0] + np.arange(len(ge["K_path"]))
        axes[0].plot(years, ge["K_supply"] - ge["K_path"], color=color, label=label)
    axes[0].set_xlabel("year")
    axes[0].set_ylabel("$K^s_t - K_t$ (model units)")
    axes[0].set_title("Market clearing in every year")
    axes[0].legend(loc="upper right", frameon=False)
    pts = [("every year", res["labour"]["p"]["t_bar"] - 1, lab["market_gap"])]
    pts += [(DISPLAY.get(label, label), a["n_nodes"], a["ge"]["market_gap"])
            for label, a in res["audit"].items()]
    axes[1].scatter([x for _, x, _ in pts], [y for _, _, y in pts], color="C0", s=25, zorder=3)
    for label, x, y in pts:
        axes[1].annotate(label, (x, y), textcoords="offset points", xytext=(5, 3), fontsize=8)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    ticks = sorted(x for _, x, _ in pts)
    axes[1].set_xticks(ticks, [str(x) for x in ticks])
    axes[1].minorticks_off()
    axes[1].set_xlim(ticks[0] / 1.5, ticks[-1] * 3)
    axes[1].set_xlabel("number of collocation nodes")
    axes[1].set_ylabel("largest $|K^s_t - K_t|$, any year (model units)")
    axes[1].set_title("Cutting the nodes")
    save(fig, "fig7_failure_audit")


# ===========================================================================================
# Numbers the text quotes
# ===========================================================================================

def write_numbers(n):
    """Every number the text quotes, to report/numbers/numbers.txt and the screen."""
    sections = []

    def section(title):
        sections.append((title, []))

    def row(label, value):
        sections[-1][1].append((label, value))

    section("Calibration")
    row("beta, calibrated with tau_L and tau_K on", f"{n['beta']:.4f}")
    row(f"K/Y: target {KY_TARGET}, model", f"{n['KY_model']:.3f}")
    row("r in the old steady state", f"{100 * n['r_old']:.2f}%")
    row("tau_p", f"{100 * n['tau_p']:.2f}%")
    row("beta at tau_K = 0 / sigma = 1.5 / sigma = 3",
        f"{n['beta_tauK0']:.4f} / {n['beta_sigma1.5']:.4f} / {n['beta_sigma3.0']:.4f}")
    row("median wealth 65+ / all: model, HFCS 2023 (data)", f"{n['wealth_ratio_model']:.2f}, {HFCS_RATIO:.2f}")
    row("path: t_bar, years solved",
        f"{n['t_bar']} years, {n['start_year'] + 1} to {n['start_year'] + n['t_bar'] - 1}")

    section("Extension off against M3 (m3_calibration.ipynb, 4 d.p.): model, M3")
    for key, value in M3_REFERENCE.items():
        row(key, f"{n['m3_model'][key]:.4f}, {value:.4f}")
    row("values that differ at 4 d.p.", f"{n['m3_differ']} of {len(M3_REFERENCE)}")

    section("Results")
    row("borrowing limit binds until age: old / new E / new N",
        f"{n['borrowing_age_old']} / {n['borrowing_age_new_enrolled']} / {n['borrowing_age_new_not_enrolled']}")
    row("most phase-in years saving while constrained",
        f"{n['constrained_years_max']} (born {', '.join(str(b) for b in n['constrained_years_born'])})")
    row(f"top-up cost 2026: share of Y, EUR m (Budget 2026: {TOP_UP_BUDGET_2026})",
        f"{100 * n['top_up_cost_2026_share']:.3f}%, {n['top_up_cost_2026_eur_m']:.0f}")
    row("top-up cost 2026, share of pay: model tau_T, Budget / employee pay",
        f"{100 * n['top_up_2026_pay_model']:.2f}%, {100 * n['top_up_2026_pay_data']:.2f}%")
    for name in ("labour", "lump"):
        nb = n[f"{name}_newborn_cev"]
        row(f"{name}: r new, K/Y new", f"{100 * n[f'{name}_r_new']:.2f}%, {n[f'{name}_KY_new']:.2f}")
        row(f"{name}: share of the change in r by 2035 / 2050",
            f"{100 * n[f'{name}_r_share_2035']:.0f}% / {100 * n[f'{name}_r_share_2050']:.0f}%")
        row(f"{name}: share of the change in K/Y by 2035 / 2050",
            f"{100 * n[f'{name}_KY_share_2035']:.0f}% / {100 * n[f'{name}_KY_share_2050']:.0f}%")
        row(f"{name}: newborn lambda, enrolled / not", f"{nb['enrolled']:.1f}% / {nb['not enrolled']:.1f}%")
    band = n["band_enrolled"]
    if band["years"]:
        ys = band["years"]
        run = all(b - a == 1 for a, b in zip(ys, ys[1:]))
        span = f"{ys[0]} to {ys[-1]}" if run else ", ".join(str(y) for y in ys)
        band_text = f"{span}; largest {band['peak_cev']:.1f}% (born {band['peak_year']})"
    else:
        band_text = "none"
    row("labour tax, GE: enrolled cohorts that gain (not retired in 2026)", band_text)
    hi, hi_born, lo, lo_born = n["labour_retired_range"]
    row("labour tax, GE: retired in 2026, largest gain / loss",
        f"{hi:.2f}% (born {hi_born}) / {lo:.2f}% (born {lo_born})")

    section("Mechanism, step 1: fixed prices, labour tax, against no reform")
    for year, x in n["crowding_out"].items():
        row(f"{year}: enrolled, ages 21-66: private assets fall per unit of fund", f"{x['offset_E']:.2f}")
        row(f"{year}: non-enrolled private assets, change", f"{x['change_N']:.1f}%")
        row(f"{year}: capital households supply, change", f"{x['change_K']:.1f}%")

    section("Worst-off and best-off cohorts, born 1946-2060 (best-off: not retired in 2026)")
    for case, groups in n["extremes"].items():
        for label, x in groups.items():
            extra = "" if x["constrained"] is None else f", constrained years {x['constrained']}"
            row(f"{case}, {label}",
                f"born {x['born']} (age {x['age_2026']} in 2026): GE {x['lam_ge']:.1f}%, "
                f"fixed prices {x['lam_pe']:.1f}%{extra}")

    section("More results, labour tax unless named (quote only what you use)")
    row("tau_T in 2026 / 2035 / 2050, GE",
        " / ".join(f"{100 * n['tau_T_path'][y]:.2f}%" for y in (2026, 2035, 2050)))
    row("new steady state: DIRT not collected, share of top-up cost", f"{100 * n['dirt_share_new']:.0f}%")
    row("GE: peak K, year (new steady state K)",
        f"{n['K_peak']:.2f}, {n['K_peak_year']} ({n['K_new']:.2f})")
    row("GE: lowest r, year", f"{100 * n['r_low']:.2f}%, {n['r_low_year']}")
    row("new steady state, enrolled: payout at 66, largest fund", f"{n['payout_new']:.1f}, {n['F_max_new']:.1f}")
    row("new steady state, enrolled: consumption at 65 / 66", f"{n['c65_new']:.2f} / {n['c66_new']:.2f}")
    row("old steady state (no fund): consumption at 65 / 66", f"{n['c65_old']:.2f} / {n['c66_old']:.2f}")
    row("long run: change in K, change in w", f"{n['K_change']:.0f}%, {n['w_change']:.0f}%")
    row("new steady state, enrolled: payout at 66, largest fund, in years of pay",
        f"{n['years_of_pay'][0]:.1f}, {n['years_of_pay'][1]:.1f}")
    for label, value in n["cohorts"].items():
        row(f"GE: lambda, {label}", f"{value:.1f}%")
    worst, born = n["lump_retired_worst"]
    row("lump sum, GE: largest loss of those retired in 2026", f"{worst:.1f}% (born {born})")

    section("Worst-off cohort (birth year, lambda %), break-even birth year, long-run lambda %")
    for case, h in list(n["headline"].items()) + [("GE, t_bar = 250", n["headline_t_bar250"])]:
        for group in ("enrolled", "not enrolled"):
            x = h[group]
            row(f"{case.replace('$', '').replace(chr(92), '')}, {group}",
                f"{x['worst_year']} ({x['worst_cev']:.1f}), break-even {x['break_even'] or 'none'}, "
                f"long run {x['last_cohort_cev']:.1f}")

    section("Rounding check: cells on a 5 at two decimals, to four (lambda %)")
    for label, value in n["rounding_check"].items():
        row(label, f"{value:.4f}")

    section("Failure audit: nodes, largest market gap, worst-off enrolled, break-even not enrolled")
    for label, a in n["audit"].items():
        row(DISPLAY.get(label, label), f"{a['n_nodes']}, {a['market_gap']:.1e}, {a['enrolled']['worst_year']} "
                                       f"({a['enrolled']['worst_cev']:.2f}), {a['not enrolled']['break_even']}")
    gap_14 = n["audit"]["SPEC.md's 14"]["market_gap"]
    row("14 nodes: largest market gap as a share of new steady-state K", f"{100 * gap_14 / n['K_new']:.1f}%")

    section("Verification")
    row("extension off: values that differ from M3 at 4 d.p.", f"{n['m3_differ']} of {len(M3_REFERENCE)}")
    row("steady-state identities, largest gap", f"{n['ss_largest_gap']:.1e}")
    row("market clearing every year: labour / lump", f"{n['market_gap_labour']:.1e} / {n['market_gap_lump']:.1e}")
    row("resources along the path", f"{n['resources_gap']:.1e}")
    row("government budget from the bottom, every year: labour / lump",
        f"{n['government_gap'][0]:.1e} / {n['government_gap'][1]:.1e}")
    row("two-period bench: collocation against exact", f"{n['bench_gap']:.1e}")
    row("sweep against the M3 solver (consumption)", f"{n['loop_gap']:.1e}")
    row("no reform: K gap, lambda", f"{n['no_reform_K_gap']:.1e}, {n['no_reform_cev']:.1e}")
    row("two periods, log utility: |s - closed form|", f"{n['closed_form_gap']:.1e}")
    row("neutrality: largest gap in c and a + F, valid", f"{n['neutrality_gap']:.1e}, {n['neutrality_valid']}")
    row("retired in 2026, fixed prices: labour |lambda|, lump lambda",
        f"{n['retired_labour_cev']:.1e}, {n['retired_lump_cev']:.1f}%")
    row("not enrolled, fixed prices, labour tax: largest lambda, working", f"{n['not_enrolled_pe_max']:.1e}%")
    row("new steady state: K/Y up, r down, w up, both rules", "yes" if n["prices_move"] else "no")
    row("no jump at 66: largest gap from Euler growth, cohorts", f"{n['jump_66']:.1e}, {n['jump_66_cohorts']}")
    row("Euler errors log10: mean E / N, max E / N",
        f"{n['euler_mean'][0]:.1f} / {n['euler_mean'][1]:.1f}, {n['euler_max'][0]:.1f} / {n['euler_max'][1]:.1f}")

    section("Runtime")
    row("one household solve", f"{n['seconds_household']:.1f} s")
    row("one capital-path evaluation", f"{n['seconds_path_evaluation']:.1f} s")
    row("path evaluations to converge (labour tax)", f"{n['path_evaluations_labour']}")
    row("whole solve", f"{n['seconds_total'] / 60:.1f} min")

    width = max(len(label) for _, rows in sections for label, _ in rows) + 2
    lines = []
    for title, rows in sections:
        lines += ([""] if lines else []) + [title] + [f"  {label:<{width}}{value}" for label, value in rows]
    NUMBERS.mkdir(parents=True, exist_ok=True)
    (NUMBERS / "numbers.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


# ===========================================================================================

def main():
    parser = argparse.ArgumentParser(description="Every figure, table and number in the report.")
    parser.add_argument("--redraw", action="store_true", help="write again from report/results.pkl")
    args = parser.parse_args()
    if args.redraw:
        res = pickle.loads(RESULTS.read_bytes())
        if add_checks(res):                        # an older results.pkl: save the new checks
            RESULTS.write_bytes(pickle.dumps(res))
    else:
        res = solve_all()
        RESULTS.write_bytes(pickle.dumps(res))
    n = summarise(res)
    table1(res, n)
    table2(res, n)
    table3(res, n)
    table4(n)
    figure4(res)
    figure5(res)
    figure7(res)
    write_numbers(n)
    print(f"\nFigures in {FIGURES}, tables in {TABLES}, numbers in {NUMBERS}.")


if __name__ == "__main__":
    main()

