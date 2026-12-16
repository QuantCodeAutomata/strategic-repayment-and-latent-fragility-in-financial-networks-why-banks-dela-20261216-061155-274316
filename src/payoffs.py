"""Payments, withholding, payoffs and amplification measures on a Network (paper Sec. II-VI)."""

import numpy as np

from src import config
from src.clearing import Network, mechanical_response, receipts
from src.gpd import expected_shortfall


def available_cash(net: Network, s: np.ndarray) -> np.ndarray:
    """a_i = max(0, e_i + z_i)."""
    return np.maximum(0.0, net.e + receipts(net, s))


def payments(net: Network, s: np.ndarray) -> np.ndarray:
    """Monetary payments p_i = p_bar_i s_i."""
    return net.pbar * s


def late_interest_thousands(net: Network, s: np.ndarray, k: float = config.LATE_RATE_K) -> float:
    """Late interest k * deferred principal, in thousands of pounds (amounts in millions of pounds)."""
    return float(k * (net.pbar.sum() - payments(net, s).sum()) * 1000.0)


def net_payoff_thousands(net: Network, s: np.ndarray, i: int, chi: float = config.CHI,
                         xi: float = config.GPD_SHAPE_XI) -> float:
    """U_i^net(s) = -chi E[(kappa_i Y_i - R_i)^+] - delta_i p_bar_i (1 - s_i) in thousands of pounds (Sec. VI.A).

    R_i = a_i - p_i is retained cash, kappa_i = omega_i + psi_i (z_bar_i - z_i), delta_i = chi/mu_i.
    """
    z = receipts(net, s)
    kappa = net.omega[i] + net.psi[i] * (net.zbar[i] - z[i])
    R = available_cash(net, s)[i] - net.pbar[i] * s[i]
    delta = chi / net.mu[i]
    return float((-chi * expected_shortfall(R, kappa, xi) - delta * net.pbar[i] * (1.0 - s[i])) * 1000.0)


def desired_reserve(net: Network, s: np.ndarray) -> np.ndarray:
    """H_i = h_i + nu_i (z_bar_i - z_i)."""
    return net.h + net.nu * (net.zbar - receipts(net, s))


def withheld_amounts(net: Network, s: np.ndarray) -> np.ndarray:
    """W_i = min{p_bar_i, a_i} - p_i: payable cash that is retained."""
    return np.minimum(net.pbar, available_cash(net, s)) - payments(net, s)


def feasible_payments(net: Network, s: np.ndarray) -> np.ndarray:
    """Maximal feasible payments at the receipts implied by s: p_bar_i Phi_i(s)."""
    return net.pbar * mechanical_response(net, s)


def repayment_ratio(net: Network, p: np.ndarray) -> float:
    """RR = total early payments / total scheduled obligations."""
    return float(p.sum() / net.pbar.sum())


def terminal_unpaid(net: Network, s: np.ndarray, X: np.ndarray) -> np.ndarray:
    """D_i^1 = [p_bar_i - a_i - X_i]^+: principal still unpaid at date 1."""
    return np.maximum(0.0, net.pbar - available_cash(net, s) - X)


def marginal_cash_multipliers(net: Network, interior: list[int]) -> np.ndarray:
    """Marginal gross early payment per pound of opening cash at each interior bank (Eq. 34).

    Payment-unit amplification A_ij = (1 + nu_i) L[j, i]/p_bar_j on the interior set I; the multipliers are the
    column sums of (I - A_II)^{-1}.
    """
    idx = np.array(interior)
    A = (1.0 + net.nu[idx])[:, None] * net.L.T[np.ix_(idx, idx)] / net.pbar[idx][None, :]
    return np.linalg.inv(np.eye(len(idx)) - A).sum(axis=0)


def strategic_vs_mechanical(net: Network, s_strategic: np.ndarray, s_mech: np.ndarray) -> dict[str, float]:
    """Decompose the early-settlement shortfall ESR = RR(s_EN) - RR(s_G) (percentage points).

    ESR = SWR + capacity loss, where SWR = sum_i W_i / sum_i p_bar_i is direct withholding and the capacity loss is
    RR(s_EN) - RR(Phi(s_G)).
    """
    total = net.pbar.sum()
    rr_mech = repayment_ratio(net, payments(net, s_mech))
    rr_strat = repayment_ratio(net, payments(net, s_strategic))
    rr_feasible = repayment_ratio(net, feasible_payments(net, s_strategic))
    swr = float(withheld_amounts(net, s_strategic).sum() / total)
    return {
        "rr_mechanical": 100 * rr_mech,
        "rr_strategic": 100 * rr_strat,
        "rr_feasible_at_strategic_inflows": 100 * rr_feasible,
        "esr_points": 100 * (rr_mech - rr_strat),
        "direct_withholding_points": 100 * swr,
        "capacity_loss_points": 100 * (rr_mech - rr_feasible),
    }

