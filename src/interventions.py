"""Liquidity interventions: cash injections and at-par claim prefunding (paper Sec. VI.D, Appendix F.B)."""

import math

import numpy as np

from src import config
from src.clearing import Network, least_equilibrium


def inject_cash(net: Network, j: int, q: float) -> Network:
    """Raise bank j's opening cash by q (e_j -> e_j + q)."""
    e = net.e.copy()
    e[j] += q
    return net._replace(e=e)


def prefund_claim(net: Network, j: int, i: int, a: float) -> Network:
    """Prefund amount a of the claim j -> i at par: e_i += a, L[j, i] -= a, z_bar_i -= a, p_bar_j unchanged."""
    assert 0.0 <= a <= net.L[j, i] + 1e-12, "prefunded amount must lie in [0, L_ji]"
    L = net.L.copy()
    L[j, i] -= a
    e = net.e.copy()
    e[i] += a
    zbar = net.zbar.copy()
    zbar[i] -= a
    return net._replace(L=L, e=e, zbar=zbar)


def group_full_in_least(net: Network, group: tuple[int, ...], tol: float = 1e-9) -> bool:
    """True when every bank of `group` pays in full in the least equilibrium (hence in every equilibrium)."""
    s = least_equilibrium(net)
    return bool(np.all(s[list(group)] >= 1.0 - tol))


def _bisect_budget(works, hi: float, tol: float) -> float:
    """Smallest budget in (0, hi] with works(budget) True (works is monotone); math.inf if works(hi) is False."""
    if works(0.0):
        return 0.0
    if not works(hi):
        return math.inf
    lo = 0.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if works(mid) else (mid, hi)
    return hi


def injection_cutoff(net: Network, j: int, group: tuple[int, ...] = (0, 1), tol: float = config.INJECTION_TOL,
                     upper: float = config.INJECTION_INFINITE) -> float:
    """Q_j(C) = inf{q >= 0 : s^-_i(e + q u_j) = 1 for all i in C}; math.inf when no budget up to `upper` works."""
    return _bisect_budget(lambda q: group_full_in_least(inject_cash(net, j, q), group), upper, tol)


def prefunding_cutoff(net: Network, j: int, i: int, group: tuple[int, ...] = (0, 1),
                      tol: float = config.INJECTION_TOL) -> float:
    """Smallest prefunded amount a <= L_ji of the claim j -> i that gives full payment by `group`; math.inf if none."""
    return _bisect_budget(lambda a: group_full_in_least(prefund_claim(net, j, i, a), group), float(net.L[j, i]), tol)


def gross_early_payments(net: Network, s: np.ndarray) -> float:
    """Gross early payments by the original banks: sum_i p_bar_i s_i."""
    return float(net.pbar @ s)


def marginal_gross_effect_of_cash(net: Network, bank: int, step: float = 1e-6) -> float:
    """Right-derivative of gross early payments at the least equilibrium with respect to bank's opening cash (finite difference)."""
    base = least_equilibrium(net)
    bumped = least_equilibrium(inject_cash(net, bank, step))
    return (gross_early_payments(net, bumped) - gross_early_payments(net, base)) / step
