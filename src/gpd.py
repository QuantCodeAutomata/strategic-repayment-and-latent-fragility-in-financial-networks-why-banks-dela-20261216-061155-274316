"""Generalised Pareto (GPD) funding-need law: critical fractile, liquidity value, stop-loss.

The shock Y has survival S_xi(y) = (1 + xi*y)^(-1/xi) (exponential at xi = 0), mean 1/(1 - xi).
The scale family is Lambda = kappa * Y (paper Sec. II.B, Appendix C.A).
"""

import numpy as np
from scipy import stats

_XI_ZERO = 1e-12


def gpd_survival(y: np.ndarray | float, xi: float) -> np.ndarray | float:
    """Survival function S_xi(y) = (1 + xi*y)^(-1/xi); exp(-y) when xi = 0."""
    y = np.asarray(y, dtype=float)
    if abs(xi) < _XI_ZERO:
        return np.exp(-y)
    return (1.0 + xi * y) ** (-1.0 / xi)


def gpd_mean(xi: float) -> float:
    """Mean of the unit-scale GPD, m^Y = 1/(1 - xi) for xi < 1."""
    assert xi < 1.0, "the mean exists only for xi < 1"
    return 1.0 / (1.0 - xi)


def critical_quantile(mu: np.ndarray | float, xi: float) -> np.ndarray | float:
    """Critical quantile c = G_bar^{-1}(1/mu) with mu = chi/delta (paper Eq. 18, Appendix C.A).

    c = (mu^xi - 1)/xi for xi > 0, log(mu) at xi = 0, and c = 0 when mu <= 1 (delta >= chi).
    """
    mu_arr = np.asarray(mu, dtype=float)
    safe = np.maximum(mu_arr, 1.0)
    if abs(xi) < _XI_ZERO:
        c = np.log(safe)
    else:
        c = (safe**xi - 1.0) / xi
    return c if mu_arr.ndim else float(c)


def cost_ratio_from_quantile(c: np.ndarray | float, xi: float) -> np.ndarray | float:
    """Invert the critical quantile: mu = (1 + xi*c)^(1/xi) (exp(c) at xi = 0)."""
    c_arr = np.asarray(c, dtype=float)
    mu = np.exp(c_arr) if abs(xi) < _XI_ZERO else (1.0 + xi * c_arr) ** (1.0 / xi)
    return mu if c_arr.ndim else float(mu)


def critical_quantile_scipy(mu: float, xi: float) -> float:
    """Independent check of c via scipy.stats: survival at c equals delta/chi = 1/mu."""
    if abs(xi) < _XI_ZERO:
        return float(stats.expon.ppf(1.0 - 1.0 / mu))
    return float(stats.genpareto.ppf(1.0 - 1.0 / mu, xi))


def liquidity_value(R: np.ndarray | float, kappa: float, chi: float, xi: float) -> np.ndarray | float:
    """V(R; kappa) = chi * int_0^R S(x/kappa) dx in closed form (paper Eq. C.4), 0 <= xi < 1."""
    R = np.asarray(R, dtype=float)
    assert xi < 1.0
    if abs(xi) < _XI_ZERO:
        return chi * kappa * (1.0 - np.exp(-R / kappa))
    return chi * kappa / (1.0 - xi) * (1.0 - (1.0 + xi * R / kappa) ** (1.0 - 1.0 / xi))


def expected_shortfall(R: np.ndarray | float, kappa: float, xi: float) -> np.ndarray | float:
    """E[(kappa*Y - R)^+] = kappa/(1 - xi) - V(R; kappa)/chi (paper Sec. VI.A); chi cancels."""
    return kappa / (1.0 - xi) - liquidity_value(R, kappa, 1.0, xi)
