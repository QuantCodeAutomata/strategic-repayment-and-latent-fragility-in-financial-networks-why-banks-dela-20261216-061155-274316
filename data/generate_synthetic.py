"""Synthetic networks used by the experiments; every input is fully specified by the paper (no market data)."""

import numpy as np

from src import config
from src.clearing import Network, make_network
from src.gpd import cost_ratio_from_quantile, critical_quantile


def margin_window_network() -> Network:
    """Four-bank margin-window network (Sec. VI.A): Dealer 1, Dealer 2, correspondent, client bank."""
    return make_network(config.MARGIN_L_AA, config.MARGIN_L_OUT, config.MARGIN_E, config.MARGIN_OMEGA,
                        config.MARGIN_PSI, config.MARGIN_MU, config.GPD_SHAPE_XI)


def diversified_wiring() -> np.ndarray:
    """Each of four banks owes DIVERSIFIED_LINK to every other bank (Sec. VI.A, rewiring)."""
    return config.DIVERSIFIED_LINK * (np.ones((4, 4)) - np.eye(4))


def concentrated_wiring() -> np.ndarray:
    """Concentrated wiring with two tightly linked pairs (Table 3 notes)."""
    return config.CONCENTRATED_L_AA.copy()


def homogeneous_network(L_aa: np.ndarray, e: float, omega: float, eta: float, mu: float, xi: float,
                        outside: float) -> Network:
    """Homogeneous banks on the wiring L_aa: common cash e, scale omega, psi = eta*(1 - xi), cost ratio mu."""
    n = L_aa.shape[0]
    psi = eta * (1.0 - xi)
    return make_network(L_aa, np.full(n, outside), np.full(n, e), np.full(n, omega), np.full(n, psi),
                        np.full(n, mu), xi)


def rewiring_network(L_aa: np.ndarray, e: float = config.REWIRE_E) -> Network:
    """Four-bank rewiring network (Table 3 setting): omega = 20, eta = 0.5, xi = 0.25, mu = 1.44."""
    return homogeneous_network(L_aa, e, config.REWIRE_OMEGA, config.REWIRE_ETA, config.REWIRE_MU,
                               config.REWIRE_XI, config.REWIRE_OUT)


def ring_wiring(n: int, amount: float) -> np.ndarray:
    """Ring: bank i owes `amount` to bank i+1 (column and row sums equal `amount`)."""
    L = np.zeros((n, n))
    for i in range(n):
        L[i, (i + 1) % n] = amount
    return L


def random_doubly_stochastic_wiring(n: int, total: float, seed: int, sweeps: int = 5000) -> np.ndarray:
    """Random zero-diagonal wiring with all row and column sums equal to `total` (Sinkhorn scaling)."""
    rng = np.random.default_rng(seed)
    A = rng.uniform(0.2, 1.0, size=(n, n)) * (1.0 - np.eye(n))
    for _ in range(sweeps):
        A /= A.sum(axis=1, keepdims=True)
        A /= A.sum(axis=0, keepdims=True)
    A *= total
    assert np.allclose(A.sum(axis=1), total, atol=1e-8) and np.allclose(A.sum(axis=0), total, atol=1e-8)
    return A


def homogeneous_wirings(n: int = 4) -> dict[str, np.ndarray]:
    """Directed wirings with row and column sums equal to Z_BAR (internal part of p_bar = 100, z_bar = 80)."""
    total = config.HOM_Z_BAR
    wirings = {
        "complete": total / (n - 1) * (np.ones((n, n)) - np.eye(n)),
        "ring": ring_wiring(n, total),
        "concentrated_pairs": np.kron(np.eye(2), total * (np.ones((2, 2)) - np.eye(2))),
    }
    for seed in config.EXP2_WIRING_SEEDS:
        wirings[f"random_seed{seed}"] = random_doubly_stochastic_wiring(n, total, seed)
    return wirings


def six_bank_network() -> Network:
    """Six-bank tiered network (Sec. VI.B); mu_i = (1 + c_i/2)^2 so that delta_i = chi/(1 + c_i/2)^2."""
    mu = cost_ratio_from_quantile(config.TIER_C, config.TIER_XI)
    return make_network(config.TIER_L_AA, config.TIER_L_OUT, config.TIER_E, config.TIER_OMEGA, config.TIER_PSI,
                        mu, config.TIER_XI)


def three_bank_network() -> Network:
    """Three-bank upstream network (Sec. VI.D): Dealer 1, Dealer 2, Bank 3 (owes 5 to Dealer 1, target 16)."""
    xi, mu = config.GPD_SHAPE_XI, config.COST_RATIO_MU
    L = np.zeros((3, 3))
    L[0, 1] = L[1, 0] = config.UP_DEALER_OWE
    L[2, 0] = config.UP_BANK3_OWE
    c = critical_quantile(mu, xi)
    omega = np.array([config.UP_OMEGA_DEALER, config.UP_OMEGA_DEALER, config.UP_BANK3_TARGET / c])
    out = np.array([config.UP_DEALER_OUT, config.UP_DEALER_OUT, 0.0])
    return make_network(L, out, config.UP_E, omega, np.full(3, config.PSI_DEALER), np.full(3, mu), xi)
