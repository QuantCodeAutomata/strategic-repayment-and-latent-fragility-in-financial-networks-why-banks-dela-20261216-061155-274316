"""Coexistence frontier for homogeneous directed networks (paper Prop. 11, Cor. 13, Sec. VI.A)."""

import math

import numpy as np
from scipy.optimize import brentq

from src.gpd import critical_quantile


def coexistence_interval(p_bar: float, z_bar: float, omega: float, mu: float, xi: float,
                         eta_bar: float) -> tuple[float, float]:
    """Interval [p_bar - z_bar + h, h + nu z_bar] of common cash e supporting both full payment and the freeze (Prop. 11).

    h = omega c and nu = psi c with psi = eta_bar (1 - xi); the interval is empty when the endpoints cross.
    """
    c = float(critical_quantile(mu, xi))
    h = omega * c
    nu = eta_bar * (1.0 - xi) * c
    return p_bar - z_bar + h, h + nu * z_bar


def band_width(p_bar: float, z_bar: float, omega: float, mu: float, xi: float, eta_bar: float) -> float:
    """Width [z_bar (1 + eta_bar (1 - xi) c) - p_bar]^+ of the coexistence band (Cor. 13)."""
    lo, hi = coexistence_interval(p_bar, z_bar, omega, mu, xi, eta_bar)
    return max(0.0, hi - lo)


def zeta(p_bar: float, z_bar: float, eta_bar: float) -> float:
    """zeta = (p_bar/z_bar - 1)/eta_bar."""
    return (p_bar / z_bar - 1.0) / eta_bar


def mu_min_closed_form(xi: float, zeta_value: float) -> float:
    """mu_min(xi; zeta) = (1 + zeta xi/(1 - xi))^(1/xi); exp(zeta) at xi = 0 (Cor. 13)."""
    if xi == 0.0:
        return math.exp(zeta_value)
    return (1.0 + zeta_value * xi / (1.0 - xi)) ** (1.0 / xi)


def mu_min_numeric(xi: float, zeta_value: float) -> float:
    """Root in mu > 1 of (1 - xi) c(mu, xi) = zeta (scipy.optimize.brentq), independent of the closed form."""
    f = lambda log_mu: (1.0 - xi) * float(critical_quantile(math.exp(log_mu), xi)) - zeta_value
    return math.exp(brentq(f, 1e-12, 50.0, xtol=1e-14))


def xi_cutoff(mu: float, zeta_value: float) -> float | None:
    """Largest xi with (1 - xi) c(mu, xi) > zeta, or None when the maximum of (1 - xi) c over xi is below zeta.

    (1 - xi) c(mu, xi) is increasing then decreasing in xi on [0, 1); the upper crossing is bracketed to the right of the argmax.
    """
    grid = np.linspace(0.0, 0.999, 9991)
    vals = np.array([(1.0 - x) * float(critical_quantile(mu, x)) for x in grid])
    top = int(np.argmax(vals))
    if vals[top] <= zeta_value:
        return None
    f = lambda x: (1.0 - x) * float(critical_quantile(mu, x)) - zeta_value
    return float(brentq(f, float(grid[top]), 0.999, xtol=1e-14))


def coexists(p_bar: float, z_bar: float, omega: float, mu: float, xi: float, eta_bar: float) -> bool:
    """Frontier test (1 - xi) c(mu, xi) > zeta (Cor. 13)."""
    return (1.0 - xi) * float(critical_quantile(mu, xi)) > zeta(p_bar, z_bar, eta_bar)
