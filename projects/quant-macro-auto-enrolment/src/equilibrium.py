import numpy as np
from household import efficiency_profile, solve_household_continuous

# Extension 9, My Future Fund, is switched off by default: theta_ss = 0 (no contributions),
# phi = 1 (one household type), tau_L = tau_K = 0 and fee = 0. With those defaults
# capital_supply and solve_steady_state return exactly what they returned at the m3 tag.
# Considerable changes here are needed for the extension, but the original code is unchanged when the extension is off.


def cohort_sizes(params):
    """Cohort sizes mu_j, j = 1, ..., J, summing to one. Default: equal sizes."""
    J = params["J"]
    mu = params.get("mu")
    if mu is None:
        return np.full(J, 1.0 / J)
    mu = np.asarray(mu, dtype=float)
    if mu.shape != (J,) or not np.isclose(mu.sum(), 1.0):
        raise ValueError("mu must have length J and sum to one")
    return mu


def labour_supply(params):
    """L = sum_{j <= J_R} mu_j e_j, the efficiency units supplied by the working ages."""
    e = efficiency_profile(params["J"], params["J_R"], params.get("income_type", "baseline"))
    return cohort_sizes(params) @ e                # e_j = 0 when retired, so only j <= J_R count


def prices(K, params):
    """The firm's first-order conditions at K: r = alpha (K/L)^(alpha - 1) - delta, w = (1 - alpha)(K/L)^alpha."""
    alpha, delta = params["alpha"], params["delta"]
    k = K / labour_supply(params)
    return alpha * k ** (alpha - 1) - delta, (1 - alpha) * k ** alpha

def pension_benefit(w, params):
    """b = repl w, paid to each retiree."""
    return params["repl"] * w


def contribution_rate(params):
    """tau from tau w L = b sum_{j > J_R} mu_j. The wage cancels: tau = repl x retirees / L."""
    mu = cohort_sizes(params)
    return params["repl"] * mu[params["J_R"]:].sum() / labour_supply(params)


def enrolled_labour(params):
    """L_E = sum_j mu_j e_j over the ages that contribute (j_enrol <= j < J_R): the pay the
    fund's contributions and the State top-up are charged on, per enrolled worker."""
    e = efficiency_profile(params["J"], params["J_R"], params.get("income_type", "baseline"))
    enrol = np.arange(params["J"]) >= params.get("j_enrol", 0)
    return cohort_sizes(params) @ (e * enrol)


def fund_return(r, params):
    """R^F = 1 + q - delta - fee = 1 + r - fee: the fund's return, untaxed, net of the fee."""
    return 1 + r - params.get("fee", 0.0)


def fund_profile(r, w, theta, params):
    """One enrolled household's fund at constant prices: F_j at the start of each age, built
    by F_{j+1} = R^F F_j + (theta + s) w e_j from j_enrol to retirement (s = top_up_share x
    theta), and the payout R^F F_{J_R} at the first retired age, after which F = 0."""
    J, J_R = params["J"], params["J_R"]
    e = efficiency_profile(J, J_R, params.get("income_type", "baseline"))
    enrol = np.arange(J) >= params.get("j_enrol", 0)
    s = params.get("top_up_share", 1 / 6) * theta
    R_F = fund_return(r, params)
    F = np.zeros(J + 1)
    for j in range(J_R):
        F[j + 1] = R_F * F[j] + (theta + s) * w * e[j] * enrol[j]
    return F[:J], R_F * F[J_R]


def top_up_tax(w, r, F_agg, theta, params):
    """The State top-up's cost, phi (s w L_E + tau_K r F_agg), and the tax that pays for it:
    a rate tau_T on all labour income if financing = "labour", or a lump sum T on every adult
    if "lump". F_agg = sum_j mu_j F_j is the fund per enrolled worker. Returns (T, tau_T, cost)."""
    s = params.get("top_up_share", 1 / 6) * theta
    cost = params.get("phi", 1.0) * (s * w * enrolled_labour(params)
                                     + params.get("tau_K", 0.0) * r * F_agg)
    if params.get("financing", "labour") == "lump":
        return cost / cohort_sizes(params).sum(), 0.0, cost
    return 0.0, cost / (w * labour_supply(params)), cost


def capital_supply(K, params):
    """Prices from the firm at K, households solved at those prices, and their assets added
    up into K_new = sum_j mu_j [phi (a^E_j + F_j) + (1 - phi) a^N_j]. The fund depends only
    on prices, so it and the top-up tax are known before the households solve. Returns K_new
    and the enrolled household's solution, which also carries its fund, the payout, the
    taxes and the non-enrolled household (None with one type: phi = 1 or theta = 0)."""
    r, w = prices(K, params)
    mu, phi = cohort_sizes(params), params.get("phi", 1.0)
    theta = params.get("theta_ss", 0.0)
    F, payout = fund_profile(r, w, theta, params)
    T, tau_T, cost = top_up_tax(w, r, mu @ F, theta, params)
    hh_params = {**params, "tau": contribution_rate(params)}
    household = solve_household_continuous(hh_params, {"r": r, "w": w, "theta": theta, "T": T,
                                                       "tau_T": tau_T, "payout": payout})
    holdings = household["assets"][:-1] + F                              # a_1, ..., a_J
    household_N = None
    if phi < 1 and theta != 0:                     # with no contributions the two types are one
        household_N = solve_household_continuous(hh_params, {"r": r, "w": w, "T": T,
                                                             "tau_T": tau_T})
        holdings = phi * holdings + (1 - phi) * household_N["assets"][:-1]
    household.update(fund=F, payout=payout, T=T, tau_T=tau_T, top_up_cost=cost,
                     household_N=household_N)
    return mu @ holdings, household

def gauss_seidel(params, K0, damping=0.5, tol=1e-6, max_iter=500):
    """Damped Gauss-Seidel (card 7), as in the Lecture 7 notebook. Returns the K households
    supply at convergence, the path of guesses, and the household solution that supplied K."""
    K, path = K0, [K0]
    for n in range(max_iter):
        K_new, household = capital_supply(K, params)
        if not np.isfinite(K_new) or K_new <= 0:
            raise RuntimeError(f"left the domain at step {n}")
        if abs(K_new - K) < tol:
            return K_new, np.array(path), household
        K = damping * K_new + (1 - damping) * K    # the one changed line
        path.append(K)
    raise RuntimeError("did not converge")


def solve_steady_state(params, K0=None):
    """The steady state: K from damped Gauss-Seidel, then the prices, pension and output at it."""
    if params.get("pension", "repl") != "repl":
        raise ValueError("the engine closes a pay-as-you-go pension: use pension = 'repl'")
    alpha, delta = params["alpha"], params["delta"]
    L = labour_supply(params)
    if K0 is None:
        # default guess: the capital stock at which the firm pays M1's r = 0.04
        K0 = L * ((0.04 + delta) / alpha) ** (1 / (alpha - 1))
    if K0 <= 0:
        raise ValueError(f"K0 = {K0}: a guess with no capital leaves prices undefined")

    K, path, household = gauss_seidel(params, K0, params.get("damping", 0.5),
                                      params.get("tol", 1e-6), params.get("max_iter", 500))
    r, w = prices(K, params)
    return {
        "K": K,
        "L": L,
        "Y": K ** alpha * L ** (1 - alpha),
        "r": r,
        "w": w,
        "tau": contribution_rate(params),
        "b": pension_benefit(w, params),
        "iterations": len(path) - 1,
        "household": household,
        # Extension 9: zero, or None, with the extension switched off
        "household_N": household["household_N"],
        "F": household["fund"],
        "payout": household["payout"],
        "T": household["T"],
        "tau_T": household["tau_T"],
        "top_up_cost": household["top_up_cost"],
    }


def steady_state_residuals(ss, params):
    """The identities a steady state must satisfy, with the extension on or off: the gap in
    each, which should be zero to rounding (or to the solver's tolerance for markets)."""
    mu, phi, J_R = cohort_sizes(params), params.get("phi", 1.0), params["J_R"]
    hE, hN = ss["household"], ss["household_N"] if ss["household_N"] is not None else ss["household"]
    F, F_next = ss["F"], np.append(ss["F"][1:], 0.0)
    theta = params.get("theta_ss", 0.0)
    s = params.get("top_up_share", 1 / 6) * theta
    R_F = fund_return(ss["r"], params)
    K, r, w, L = ss["K"], ss["r"], ss["w"], ss["L"]
    held = phi * (hE["assets"][:-1] + F) + (1 - phi) * hN["assets"][:-1]
    carried = phi * (hE["assets"][1:] + F_next) + (1 - phi) * hN["assets"][1:]
    C = mu @ (phi * hE["consumption"] + (1 - phi) * hN["consumption"])
    G = params.get("tau_L", 0.0) * w * L + params.get("tau_K", 0.0) * r * K
    fee = params.get("fee", 0.0) * phi * (mu @ F)
    return {
        "markets: K - sum mu_j [phi (a^E + F) + (1 - phi) a^N]": K - mu @ held,
        "PAYG budget: tau_p w L - b sum_{j > J_R} mu_j": ss["tau"] * w * L - ss["b"] * mu[J_R:].sum(),
        "top-up budget: tau_T w L + T sum mu - phi (s w L_E + tau_K r F)":
            ss["tau_T"] * w * L + ss["T"] * mu.sum() - ss["top_up_cost"],
        "fund: sum mu F' - (R^F sum mu F + (theta + s) w L_E - mu_JR payout)":
            mu @ F_next - (R_F * (mu @ F) + (theta + s) * w * enrolled_labour(params)
                           - mu[J_R] * ss["payout"]),
        "resources: Y - delta K - C - G - fee - (saving - K)":
            ss["Y"] - params["delta"] * K - C - G - fee - (mu @ carried - K),
    }