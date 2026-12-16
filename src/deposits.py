"""Deposit-funding extension for two matched commercial banks (paper Sec. V.E, VI.E, Table 7).

Monetary best response p_i = min{p_bar, [e + z_i - h_i^dep - nu_i (z_bar - z_i)]^+} with
h_i^dep = h_i + C_{i,1}^dep and receipts z_i = (z_bar/p_bar) p_j.
"""

import numpy as np

from src import config
from src.gpd import critical_quantile


def deposit_bill(premium: float, insured_share: float, cohort: float = config.DEP_COHORT,
                 rate: float = config.DEP_RATE) -> dict[str, float]:
    """Interim deposit bill: common interest plus the insured premium on the insured principal of the dated cohort.

    Uses r^I = g_mat (rate + premium) and r^U = rate g_mat; every amount is the accrual on the cohort, g_mat cancels
    against the 10 billion book so the bill equals rate*cohort + premium*insured principal.
    """
    interest = rate * cohort
    insured_principal = insured_share * cohort
    extra = premium * insured_principal
    return {"interest": interest, "insured_principal": insured_principal, "premium_paid": extra,
            "bill": interest + extra}


def reserve_parameters(omega: float = config.DEP_OMEGA, psi: float = config.DEP_PSI,
                       mu: float = config.DEP_MU) -> tuple[float, float, float]:
    """(c, h, nu) for the exponential (xi = 0) funding need: c = ln(mu), h = omega c, nu = psi c."""
    c = float(critical_quantile(mu, 0.0))
    return c, omega * c, psi * c


def monetary_response(p_other: float, bill: float, e: float = config.DEP_E, p_bar: float = config.DEP_P_BAR,
                      z_bar: float = config.DEP_Z_BAR, omega: float = config.DEP_OMEGA,
                      psi: float = config.DEP_PSI, mu: float = config.DEP_MU) -> float:
    """p_i = min{p_bar, [e + z - (h + C) - nu (z_bar - z)]^+} with z = (z_bar/p_bar) p_other."""
    _, h, nu = reserve_parameters(omega, psi, mu)
    z = z_bar / p_bar * p_other
    return float(min(p_bar, max(0.0, e + z - (h + bill) - nu * (z_bar - z))))


def mechanical_response(p_other: float, e: float = config.DEP_E, p_bar: float = config.DEP_P_BAR,
                        z_bar: float = config.DEP_Z_BAR) -> float:
    """Mechanical payment min{p_bar, e + z}."""
    return float(min(p_bar, e + z_bar / p_bar * p_other))


def solve_pair(bills: tuple[float, float], e: float = config.DEP_E, mechanical: bool = False,
               tol: float = 1e-12, max_iter: int = 100000) -> np.ndarray:
    """Fixed point (p_A, p_B) by iteration of the joint map from (0, 0); a contraction in the sup norm."""
    p = np.zeros(2)
    for _ in range(max_iter):
        if mechanical:
            new = np.array([mechanical_response(p[1], e=e), mechanical_response(p[0], e=e)])
        else:
            new = np.array([monetary_response(p[1], bills[0], e=e), monetary_response(p[0], bills[1], e=e)])
        if np.max(np.abs(new - p)) < tol:
            return new
        p = new
    raise RuntimeError("deposit-pair iteration did not converge")


def accounting(p: np.ndarray, bills: tuple[float, float], e: float = config.DEP_E) -> list[dict[str, float]]:
    """Per-bank accounting at profile p: receipts, cash, payment, retained cash, reserve target, slack, feasible payment."""
    _, h, nu = reserve_parameters()
    rows = []
    for i in range(2):
        z = config.DEP_Z_BAR / config.DEP_P_BAR * p[1 - i]
        cash = e + z
        target = h + bills[i] + nu * (config.DEP_Z_BAR - z)
        rows.append({"receipts": z, "cash": cash, "payment": float(p[i]), "retained": cash - p[i], "target": target,
                     "slack": cash - p[i] - target, "feasible": min(config.DEP_P_BAR, cash)})
    return rows


def terminal_unpaid(p: np.ndarray, bills: tuple[float, float], e: float = config.DEP_E,
                    x_cont: float = config.DEP_CONT_CASH) -> np.ndarray:
    """D_i^{1,dep} = [p_bar - a_i^dep - X_i + C_{i,1}^dep]^+ with a_i^dep = e + z_i."""
    a = np.array([e + config.DEP_Z_BAR / config.DEP_P_BAR * p[1 - i] for i in range(2)])
    return np.maximum(0.0, config.DEP_P_BAR - a - x_cont + np.array(bills))


def strict_split(bills: tuple[float, float], e: float) -> bool:
    """True when Bank A pays in full with positive slack while Bank B withholds (Sec. VI.E robustness band)."""
    p = solve_pair(bills, e=e)
    acc = accounting(p, bills, e=e)
    return bool(p[0] >= config.DEP_P_BAR - 1e-9 and p[1] < config.DEP_P_BAR - 1e-9 and acc[0]["slack"] > 1e-9)


def band_lower_edge(bills: tuple[float, float], lo: float = 32.0, hi: float = 32.79, tol: float = 1e-10) -> float:
    """Lowest e of the strict split, by bisection on `strict_split` (true at hi, false at lo)."""
    assert strict_split(bills, hi) and not strict_split(bills, lo)
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if strict_split(bills, mid) else (mid, hi)
    return hi
