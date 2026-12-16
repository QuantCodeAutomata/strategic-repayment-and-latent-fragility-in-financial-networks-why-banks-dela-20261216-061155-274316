"""Two-dealer reduction of the margin-window network (paper Sec. VI.A, Appendix F.A).

With the correspondent paying in full, dealer best responses are b_i(x) = clip_[0,1](gamma_i + beta_i x)
(Eq. 67).  All functions take (gamma, beta) as length-2 arrays: index 0 is Dealer 1, index 1 is Dealer 2.
"""

import numpy as np
from scipy.optimize import brentq

from src import config
from src.clearing import Network, clip01, enumerate_affine_fixed_points, feedback_matrices
from src.gpd import critical_quantile


def dealer_coefficients(net: Network, dealers: tuple[int, int] = (0, 1),
                        fixed: dict[int, float] | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Intercepts gamma and slopes beta of the dealer system, folding banks in `fixed` at their payment fractions.

    gamma_i = g_i + sum_{f in fixed} M[i, f] * s_f and beta_i = M[i, other dealer].
    """
    fixed = {2: 1.0} if fixed is None else fixed
    _, M, g = feedback_matrices(net)
    a, b = dealers
    gamma = np.array([g[d] + sum(M[d, f] * v for f, v in fixed.items()) for d in (a, b)])
    beta = np.array([M[a, b], M[b, a]])
    return gamma, beta


def dealer_map(gamma: np.ndarray, beta: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Synchronous best response (b_1(s_2), b_2(s_1))."""
    return clip01(gamma + beta * np.array([s[1], s[0]]))


def interior_fixed_point(gamma: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """Interior solution s_1* = (gamma_1 + beta_1 gamma_2)/(1 - beta_1 beta_2), s_2* = gamma_2 + beta_2 s_1* (Appendix F.A)."""
    s1 = (gamma[0] + beta[0] * gamma[1]) / (1.0 - beta[0] * beta[1])
    return np.array([s1, gamma[1] + beta[1] * s1])


def composition_thresholds(gamma: np.ndarray, beta: np.ndarray) -> tuple[float, float]:
    """Thresholds of T = b1 o b2 (Dealer 1) and b2 o b1 (Dealer 2): crossing points of the composition with the diagonal."""
    denom = 1.0 - beta[0] * beta[1]
    return (gamma[0] + beta[0] * gamma[1]) / denom, (gamma[1] + beta[1] * gamma[0]) / denom


def synchronous_path(gamma: np.ndarray, beta: np.ndarray, start: np.ndarray, steps: int) -> np.ndarray:
    """Path of synchronous best-response updates from `start`; row t is the profile after t updates."""
    path = np.empty((steps + 1, 2))
    path[0] = start
    for t in range(steps):
        path[t + 1] = dealer_map(gamma, beta, path[t])
    return path


def composition_limit(gamma: np.ndarray, beta: np.ndarray, x0: float, dealer: int, steps: int) -> float:
    """Limit of Dealer `dealer`'s fraction under its own composition (b1 o b2 for 0, b2 o b1 for 1) from x0."""
    x = x0
    for _ in range(steps):
        if dealer == 0:
            x = float(clip01(gamma[0] + beta[0] * float(clip01(gamma[1] + beta[1] * x))))
        else:
            x = float(clip01(gamma[1] + beta[1] * float(clip01(gamma[0] + beta[0] * x))))
    return x


def dealer_fixed_points(gamma: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """All equilibria of the dealer system s = clip(gamma + [[0, beta_1], [beta_2, 0]] s), by regime enumeration.

    Includes the corners, the both-interior solution and mixed profiles such as (gamma_1, 0) when gamma_1 > 0.
    """
    M = np.array([[0.0, beta[0]], [beta[1], 0.0]])
    return enumerate_affine_fixed_points(np.asarray(gamma, dtype=float), M)


def unique_full_payment(gamma: np.ndarray, beta: np.ndarray) -> bool:
    """Criterion (F.1): full payment is unique iff max{t1 + t2/beta2, t2 + t1/beta1} > 0 with t_i = gamma_i."""
    return bool(max(gamma[0] + gamma[1] / beta[1], gamma[1] + gamma[0] / beta[0]) > 0.0)


def ell(gamma: np.ndarray, beta: np.ndarray) -> float:
    """ell = -gamma_2/beta_2: Dealer 1's intercept above which the low equilibrium disappears."""
    return float(-gamma[1] / beta[1])


def with_cost_ratio(net: Network, idx: int, mu: float, xi: float) -> Network:
    """Copy of `net` where bank `idx` has cost ratio mu (so c, h, nu are recomputed from the GPD fractile)."""
    c = float(critical_quantile(mu, xi))
    return net._replace(mu=np.where(np.arange(len(net.mu)) == idx, mu, net.mu),
                        c=np.where(np.arange(len(net.c)) == idx, c, net.c),
                        h=np.where(np.arange(len(net.h)) == idx, net.omega[idx] * c, net.h),
                        nu=np.where(np.arange(len(net.nu)) == idx, net.psi[idx] * c, net.nu))


def late_charge_network(net: Network, k1: float, k_base: float = config.LATE_RATE_K,
                        chi: float = config.CHI, xi: float = config.GPD_SHAPE_XI) -> Network:
    """Dealer 1 with contractual late charge k1 and private delay cost held fixed (Sec. VI.A).

    delta_1 = d_priv + k1 with d_priv = delta_baseline - k_base = chi/mu_baseline - k_base.
    """
    d_priv = chi / net.mu[0] - k_base
    return with_cost_ratio(net, 0, chi / (d_priv + k1), xi)


def recovery_network(net: Network, phi: float, banks: tuple[int, ...] = (0, 1)) -> Network:
    """Arrears-recovery policy of Proposition 19: replace nu_i by nu_i - phi for the dealers (valid for phi <= nu_i)."""
    mask = np.zeros(len(net.nu), dtype=bool)
    mask[list(banks)] = True
    assert np.all(phi <= net.nu[mask] + 1e-12), "the affine substitution requires phi <= nu_i"
    return net._replace(nu=np.where(mask, net.nu - phi, net.nu))


def late_charge_closed_form(net: Network, target: float, chi: float = config.CHI,
                            k_base: float = config.LATE_RATE_K, xi: float = config.GPD_SHAPE_XI) -> float:
    """k_1 at which Dealer 1's intercept equals `target`: gamma_1 = (32 - c_1 (omega_1 + psi_1 Delta_1))/p_bar_1.

    Solves c_1 = (a_1 - p_bar_1 * target)/(omega_1 + psi_1 * Delta_1) and k_1 = chi (1 + xi c_1)^(-1/xi) - d_priv.
    """
    d_priv = chi / net.mu[0] - k_base
    a1 = net.e[0] + net.L[2, 0]  # opening cash plus the correspondent's certain payment
    delta1 = net.zbar[0] - net.L[2, 0]  # missed receipts when Dealer 2 pays nothing
    c1 = (a1 - net.pbar[0] * target) / (net.omega[0] + net.psi[0] * delta1)
    return float(chi * (1.0 + xi * c1) ** (-1.0 / xi) - d_priv)


def boundary_root(f, lo: float, hi: float) -> float:
    """Root of a continuous monotone function on [lo, hi] (scipy.optimize.brentq)."""
    return float(brentq(f, lo, hi, xtol=1e-14, rtol=1e-14))
