"""Strategic repayment clearing: best-response operator, mechanical operator and equilibria.

Notation follows the paper: L[j, i] is the amount debtor j owes creditor i (rows are debtors),
p_bar_i total outgoing obligations, z_bar_i total incoming internal claims, e_i opening cash,
h_i = omega_i*c_i and nu_i = psi_i*c_i (Proposition 4).  Best response (Proposition 4):
    B_i(s) = clip_[0,1]((e_i + z_i - H_i)/p_bar_i),  H_i = h_i + nu_i*(z_bar_i - z_i),  z_i = sum_j L[j, i] s_j.
Mechanical (Eisenberg-Noe-type) operator: Phi_i(s) = clip_[0,1]((e_i + z_i)/p_bar_i).
"""

import itertools
from typing import Callable, NamedTuple

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from src import config
from src.gpd import critical_quantile


class Network(NamedTuple):
    """Active-bank network with behavioural primitives (all arrays have length n)."""

    L: np.ndarray  # n x n internal liabilities, debtors in rows
    pbar: np.ndarray  # total outgoing obligations p_bar_i
    zbar: np.ndarray  # total incoming internal claims z_bar_i
    e: np.ndarray  # unrestricted opening cash e_i
    omega: np.ndarray  # funding-need scale omega_i
    psi: np.ndarray  # scale pass-through psi_i
    mu: np.ndarray  # cost ratio chi_i/delta_i
    c: np.ndarray  # critical quantile c_i
    h: np.ndarray  # reserve intercept h_i = omega_i*c_i
    nu: np.ndarray  # amplification nu_i = psi_i*c_i


def clip01(x: np.ndarray | float) -> np.ndarray | float:
    """clip(x) = min{1, max{0, x}}."""
    return np.minimum(1.0, np.maximum(0.0, x))


def make_network(L: np.ndarray, L_out: np.ndarray, e: np.ndarray, omega: np.ndarray, psi: np.ndarray,
                 mu: np.ndarray, xi: float) -> Network:
    """Build a Network: p_bar = row sum + outside obligations, z_bar = column sum, c from the GPD fractile."""
    L = np.asarray(L, dtype=float)
    n = L.shape[0]
    assert L.shape == (n, n) and np.all(np.diag(L) == 0) and np.all(L >= 0)
    pbar = L.sum(axis=1) + np.asarray(L_out, dtype=float)
    assert np.all(pbar > 0), "every bank in the active set must have positive obligations"
    mu = np.asarray(mu, dtype=float)
    c = np.asarray(critical_quantile(mu, xi), dtype=float)
    omega = np.asarray(omega, dtype=float)
    psi = np.asarray(psi, dtype=float)
    return Network(L, pbar, L.sum(axis=0), np.asarray(e, dtype=float), omega, psi, mu, c, omega * c, psi * c)


def receipts(net: Network, s: np.ndarray) -> np.ndarray:
    """z_i(s_{-i}) = sum_j L[j, i] s_j."""
    return net.L.T @ s


def best_response(net: Network, s: np.ndarray) -> np.ndarray:
    """B(s) of Proposition 4 (clipped-affine best response)."""
    z = receipts(net, s)
    H = net.h + net.nu * (net.zbar - z)
    return clip01((net.e + z - H) / net.pbar)


def mechanical_response(net: Network, s: np.ndarray) -> np.ndarray:
    """Phi(s): pay as much as available cash allows."""
    return clip01((net.e + receipts(net, s)) / net.pbar)


def feedback_matrices(net: Network) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (M0, M, g) with B(s) = clip(g + M s): M0[i,j] = L[j,i]/p_bar_i, M = (1+nu_i) M0, g_i = (e_i-h_i-nu_i z_bar_i)/p_bar_i."""
    M0 = net.L.T / net.pbar[:, None]
    M = (1.0 + net.nu)[:, None] * M0
    g = (net.e - net.h - net.nu * net.zbar) / net.pbar
    return M0, M, g


def spectral_radius(A: np.ndarray) -> float:
    """Largest absolute eigenvalue (0 for an empty matrix)."""
    if A.size == 0:
        return 0.0
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def iterate_operator(op: Callable[[np.ndarray], np.ndarray], s0: np.ndarray, tol: float = config.FIXED_POINT_TOL,
                     max_iter: int = config.ITER_MAX) -> np.ndarray:
    """Monotone iteration s <- op(s); raises if it does not converge within max_iter steps."""
    s = np.asarray(s0, dtype=float).copy()
    for _ in range(max_iter):
        s_new = op(s)
        if np.max(np.abs(s_new - s)) < tol:
            return s_new
        s = s_new
    raise RuntimeError("monotone iteration did not converge")


def extremal_equilibria(net: Network, tol: float = config.FIXED_POINT_TOL) -> tuple[np.ndarray, np.ndarray]:
    """Least and greatest equilibria by monotone iteration of the isotone operator B from 0 and from 1."""
    n = len(net.pbar)
    least = iterate_operator(lambda s: best_response(net, s), np.zeros(n), tol)
    greatest = iterate_operator(lambda s: best_response(net, s), np.ones(n), tol)
    return least, greatest


def fixed_point_residual(net: Network, s: np.ndarray) -> float:
    """||s - B(s)||_inf."""
    return float(np.max(np.abs(s - best_response(net, s))))


def enumerate_affine_fixed_points(g: np.ndarray, M: np.ndarray, tol: float = config.REGIME_TOL,
                                  check_tol: float = 1e-8) -> np.ndarray:
    """All fixed points of s = clip(g + M s) by enumerating zero/interior/full partitions (Z, I, F).

    For each partition solve (I - M_II) s_I = g_I + M_IF 1_F and keep it if s_I in (0, 1), the unclipped value is
    <= 0 on Z and >= 1 on F (box-constrained mixed complementarity conditions).  Partitions with singular
    (I - M_II) are skipped.  Returns an array of shape (n_eq, n), sorted lexicographically.
    """
    n = len(g)
    found: list[np.ndarray] = []
    for regime in itertools.product((0, 1, 2), repeat=n):
        regime = np.array(regime)
        Z, I, F = regime == 0, regime == 1, regime == 2
        s = np.zeros(n)
        s[F] = 1.0
        if I.any():
            A = np.eye(I.sum()) - M[np.ix_(I, I)]
            rhs = g[I] + M[np.ix_(I, F)] @ np.ones(F.sum())
            try:
                s_I = np.linalg.solve(A, rhs)
            except np.linalg.LinAlgError:
                continue
            if np.any(s_I < -tol) or np.any(s_I > 1.0 + tol):
                continue
            s[I] = np.clip(s_I, 0.0, 1.0)
        u = g + M @ s
        if np.any(u[Z] > tol) or np.any(u[F] < 1.0 - tol):
            continue
        if np.max(np.abs(s - np.clip(u, 0.0, 1.0))) > check_tol:
            continue
        if not any(np.max(np.abs(s - t)) < config.DEDUP_TOL for t in found):
            found.append(s)
    if not found:
        return np.empty((0, n))
    arr = np.array(found)
    return arr[np.lexsort(arr.T[::-1])]


def enumerate_equilibria(net: Network) -> np.ndarray:
    """All equilibria of the strategic game on the network (fixed points of B)."""
    _, M, g = feedback_matrices(net)
    return enumerate_affine_fixed_points(g, M)


def least_equilibrium(net: Network) -> np.ndarray:
    """Least equilibrium: componentwise minimum of all equilibria (equals iteration from 0, Tarski)."""
    eq = enumerate_equilibria(net)
    least = eq.min(axis=0)
    assert fixed_point_residual(net, least) < 1e-8, "componentwise minimum of equilibria must itself be an equilibrium"
    return least


def mechanical_fixed_points(net: Network) -> np.ndarray:
    """All fixed points of Phi (Eisenberg-Noe-type clearing) by partition enumeration."""
    M0 = net.L.T / net.pbar[:, None]
    return enumerate_affine_fixed_points(net.e / net.pbar, M0)


def dependency_cycles(net: Network) -> int:
    """Number of strongly connected components with more than one bank (edge j -> i when L[j, i] > 0)."""
    n_comp, labels = connected_components(csr_matrix(net.L > 0), directed=True, connection="strong")
    sizes = np.bincount(labels, minlength=n_comp)
    return int(np.sum(sizes > 1))
